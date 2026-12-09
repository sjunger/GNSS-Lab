"""Stufe 2 – Tracking: Satelliten fortlaufend verfolgen.

Die Acquisition liefert nur grobe Startwerte (Doppler ±50 Hz, Codephase
±0,05 Chips). Das Tracking hält für jeden Satelliten eine lokale Kopie von
Code und Träger synchron zum empfangenen Signal – mit zwei Regelschleifen:

Code-Regelschleife (DLL, Delay Lock Loop)
-----------------------------------------
Drei Korrelatoren: Early (½ Chip früher), Prompt, Late (½ Chip später).
Liegt die Kopie richtig, sind |E| und |L| gleich groß; der normierte
Diskriminator (|E|−|L|)/(|E|+|L|) liefert den Codefehler in Chips.
Die DLL wird vom Träger gestützt ("carrier aiding"): Der Code-Doppler ist
der Träger-Doppler / 1540, die DLL muss nur noch Reste ausregeln und kann
daher sehr schmalbandig (≈1 Hz) und rauscharm sein.

Träger-Regelschleife (FLL-gestützte PLL mit Costas-Diskriminator)
------------------------------------------------------------------
* Einschwingen: zunächst nur eine FLL (Frequenzregelschleife). Ihr
  Diskriminator vergleicht die Phase zweier aufeinanderfolgender Prompt-
  Werte; Fangbereich ±250 Hz bei 1 ms – genug für die Startwerte.
* Danach PLL (Phasenregelschleife) 2. Ordnung mit Costas-Diskriminator
  atan(Q/I). Er ist unempfindlich gegen Navigationsbit-Wechsel (180°-
  Sprünge), hat dafür eine 180°-Mehrdeutigkeit, die erst in Stufe 3 über
  die Präambel aufgelöst wird. Eine schwache FLL-Stützung hält die Schleife
  auch bei schwachen Signalen stabil.

Ist die PLL eingerastet, steckt die gesamte Signalenergie in I_P (Q_P ≈ 0)
und das Vorzeichen von I_P zeigt die Navigationsbits (50 bit/s = 20 ms).

Messgrößen
----------
* C/N0 nach der Momenten-Methode (aus Prompt I/Q, bitunabhängig)
* PLL-Lock-Indikator cos(2Δφ) aus Σ|I| und Σ|Q| über 20 ms (1 = perfekt)
* Für jede Codeperiode das (gebrochene) Sample, an dem Chip 0 eintrifft –
  daraus werden in Stufe 4 die Pseudoentfernungen gebildet.
"""

from __future__ import annotations

import json
import os
import time
from concurrent.futures import ProcessPoolExecutor
from concurrent.futures.process import BrokenProcessPool
from dataclasses import asdict, dataclass, field
from typing import Dict, List, Optional, Sequence

import numpy as np

from .cacode import ca_code
from .iq import anzahl_samples, read_iq
from .konstanten import CODE_LEN, F_CHIP, F_L1

# Felder, die pro Codeperiode (≈1 ms) gespeichert werden
FELDER = ("sample", "ie", "qe", "ip", "qp", "il", "ql", "f_traeger", "f_code",
          "traegerphase", "e_pll", "e_fll", "e_dll", "cn0", "lock", "modus")

# Betriebsarten eines Kanals (Feld "modus")
MODUS_FLL = 0        # Einschwingen / Bitsuche: reine Frequenzregelung, 1 ms
MODUS_PLL = 1        # Phasenregelung, kohärente Integration innerhalb eines Bits
MODUS_TEXT = {MODUS_FLL: "FLL", MODUS_PLL: "PLL"}


@dataclass
class TrackParameter:
    """Einstellungen der Regelschleifen (Standard für schwache Signale ausgelegt)."""
    fs: float = 4e6
    fmt: str = "int8"
    dauer: Optional[float] = None      # verfolgte Dauer [s]; None = bis Dateiende
    korrelatorabstand: float = 1.0     # Abstand Early–Late [Chips]
    einschwingzeit: float = 0.25       # FLL mit großer Bandbreite am Anfang [s]
    bn_fll_start: float = 10.0         # FLL-Bandbreite beim Einschwingen [Hz]
    bn_fll_bitsuche: float = 3.0       # FLL-Bandbreite während der Bitsuche [Hz]
    bitsuche_ms: int = 1000            # Dauer der Bitgrenzen-Statistik [ms]
    koh_ms: int = 10                   # kohärente Integration im PLL-Betrieb [ms] (1, 2, 4, 5, 10, 20)
    bn_pll: float = 8.0                # PLL-Rauschbandbreite [Hz]
    bn_fll: float = 1.0                # FLL-Stützung im PLL-Betrieb [Hz] (0 = aus)
    bn_dll_start: float = 2.0          # DLL-Bandbreite in der FLL-Phase [Hz]
    bn_dll: float = 0.5                # DLL-Bandbreite im PLL-Betrieb [Hz]
    cn0_fenster_ms: int = 200          # Fenster der C/N0-Schätzung
    lock_fenster_ms: int = 100         # Fenster des Lock-Indikators
    verlust_cn0: float = 24.0          # unter diesem C/N0 gilt das Signal als schwach
    verlust_lock: float = 0.3          # Lock-Indikator darunter gilt als schwach (PLL-Betrieb)
    verlust_dauer: float = 2.0         # so lange schwach -> Kanal aufgeben [s]
    bitsuche_max_ms: int = 3000        # ohne Bitgrenze danach: kein Signal
    falschlock_ms: int = 200           # Mittelungsfenster des Falsch-Lock-Detektors
    falschlock_hz: float = 20.0        # ab dieser Frequenzabweichung wird korrigiert
    lock_schwelle: float = 0.6         # Lock-Indikator ab hier "eingerastet"
    block_s: float = 0.25              # Lesepuffer [s]


@dataclass
class KanalStart:
    """Startwerte eines Kanals (aus der Acquisition)."""
    prn: int
    doppler: float                     # gemessener Doppler [Hz]
    code_start_sample: float           # Sample, an dem eine Codeperiode beginnt


@dataclass
class TrackSpur:
    """Ergebnis eines Kanals: Zeitreihen pro Codeperiode plus Zusammenfassung."""
    prn: int
    fs: float
    daten: Dict[str, np.ndarray]
    status: str = ""                   # "verfolgt" oder "verloren nach … s"
    rechenzeit: float = 0.0
    start: Optional[KanalStart] = None
    einschwingzeit: float = 0.25
    lock_schwelle: float = 0.6
    bitgrenze: Optional[int] = None    # Index der ersten Codeperiode eines Bits (mod 20)
    pll_ab_s: Optional[float] = None   # Zeitpunkt des Wechsels in den PLL-Betrieb
    korrekturen: int = 0               # Eingriffe des Falsch-Lock-Detektors

    def __len__(self):
        return len(self.daten["ip"])

    @property
    def t(self) -> np.ndarray:
        """Zeit des Codebeginns relativ zum Dateianfang [s]."""
        return self.daten["sample"] / self.fs

    def prompt(self) -> np.ndarray:
        return self.daten["ip"] + 1j * self.daten["qp"]

    def zusammenfassung(self) -> dict:
        d = self.daten
        n = len(self)
        if n == 0:
            return {"prn": self.prn, "status": self.status, "dauer_s": 0.0}
        t = self.t
        pll = d["modus"] == MODUS_PLL
        cn0 = d["cn0"][pll]
        cn0 = cn0[np.isfinite(cn0)]
        lock = d["lock"][pll]
        lock = lock[np.isfinite(lock)]
        f = d["f_traeger"]
        # Doppler-Rate per linearer Regression über eingerastete Abschnitte
        ok = pll & (np.nan_to_num(d["lock"], nan=0.0) > self.lock_schwelle)
        rate = float(np.polyfit(t[ok], f[ok], 1)[0]) if ok.sum() > 500 else None
        return {
            "prn": self.prn,
            "status": self.status,
            "dauer_s": round(float(t[-1] - t[0]), 3),
            "codeperioden": n,
            "bitgrenze": self.bitgrenze,
            "pll_ab_s": None if self.pll_ab_s is None else round(self.pll_ab_s, 3),
            "falschlock_korrekturen": self.korrekturen,
            "cn0_mittel_dbhz": round(float(np.mean(cn0)), 1) if cn0.size else None,
            "lock_anteil": round(float(np.mean(lock > self.lock_schwelle)), 3) if lock.size else 0.0,
            "doppler_start_hz": round(float(f[0]), 1),
            "doppler_ende_hz": round(float(f[-1]), 1),
            "doppler_rate_hz_s": None if rate is None else round(rate, 3),
            "rechenzeit_s": round(self.rechenzeit, 2),
        }


class _Leser:
    """Gepufferter Zugriff auf beliebige Sample-Abschnitte (DC je Puffer entfernt)."""

    def __init__(self, path: str, fmt: str, block: int):
        self.path, self.fmt, self.block = path, fmt, block
        self.total = anzahl_samples(path, fmt)
        self.start = 0
        self.buf = np.zeros(0, dtype=np.complex64)

    def get(self, pos: int, n: int) -> np.ndarray:
        if pos < self.start or pos + n > self.start + self.buf.size:
            cnt = min(self.total - pos, max(self.block, n))
            self.buf = read_iq(self.path, self.fmt, pos, cnt, remove_dc=True)
            self.start = pos
        a = pos - self.start
        return self.buf[a:a + n]


def _cn0_momente(p: np.ndarray, t_koh: float) -> float:
    """C/N0 [dB-Hz] nach der Momenten-Methode aus komplexen Prompt-Werten."""
    pw = p.real.astype(np.float64) ** 2 + p.imag.astype(np.float64) ** 2
    m2 = pw.mean()
    m4 = (pw * pw).mean()
    pd = np.sqrt(max(2 * m2 * m2 - m4, 0.0))
    pn = m2 - pd
    if pd <= 0 or pn <= 0:
        return float("nan") if pd <= 0 else 60.0
    return float(10 * np.log10(pd / (pn * t_koh)))


def bitgrenze_aus_wechseln(hist: np.ndarray) -> Optional[int]:
    """Bitgrenze aus dem Histogramm der Phasensprünge (20 Positionen).

    Ein Navigationsbit dauert 20 Codeperioden; ein Bitwechsel dreht die
    Phase um 180°. Gezählt wird für jede Position (k mod 20), wie oft
    Re(P_k · conj(P_k−1)) < 0 ist. An der echten Bitgrenze häufen sich die
    Wechsel, sonst verteilen sie sich (Rauschen) gleichmäßig.
    """
    if hist.sum() == 0:
        return None
    rest = np.delete(hist, int(np.argmax(hist)))
    mittel, streu = rest.mean(), rest.std() + 1.0
    if hist.max() < mittel + 4 * streu:
        return None
    return int(np.argmax(hist))


def verfolge(path: str, start: KanalStart, par: TrackParameter) -> TrackSpur:
    """Verfolgt einen Satelliten durch die Aufnahme (ein Kanal).

    Ablauf: FLL (Einschwingen) -> FLL + Bitgrenzensuche -> PLL mit kohärenter
    Integration über koh_ms innerhalb eines Navigationsbits.
    """
    t_rechen = time.time()
    fs = par.fs
    if 20 % par.koh_ms:
        raise ValueError("koh_ms muss 20 teilen (1, 2, 4, 5, 10, 20)")
    leser = _Leser(path, par.fmt, int(par.block_s * fs))
    ende = leser.total
    if par.dauer is not None:
        ende = min(ende, int(start.code_start_sample + par.dauer * fs))

    # Code mit Rand, damit Early/Late über die Periodengrenze greifen können
    rand = 2
    code_ext = ca_code(start.prn)[np.arange(-rand, CODE_LEN + rand) % CODE_LEN]
    halb = par.korrelatorabstand / 2

    n_max = max(0, int((ende - start.code_start_sample) / fs * 1000) + 5)
    out = {k: np.full(n_max, np.nan, dtype=np.float64 if k in ("sample", "traegerphase")
                      else np.float32) for k in FELDER}

    # NCO-Zustand
    f_traeger = start.doppler                     # Träger-NCO [Hz]
    vel = start.doppler                           # Integrator der Trägerschleife [Hz]
    f_code = F_CHIP * (1 + f_traeger / F_L1)      # Code-NCO [Chips/s]
    pos = int(np.ceil(start.code_start_sample))
    rem_code = (pos - start.code_start_sample) * f_code / fs   # Chips seit Chip 0
    rem_traeger = 0.0                             # Trägerphase [Zyklen, mod 1]
    traeger_acc = 0.0                             # aufsummierte ganze Zyklen
    idx_cache = np.arange(int(fs / 1000 * 1.1) + 10, dtype=np.float64)
    a2 = np.sqrt(2.0)
    w0p = par.bn_pll / 0.53

    # Betriebsart
    modus = MODUS_FLL
    hist = np.zeros(20)
    bitgrenze = None
    pll_ab = None
    p_vorher = None                               # letzter 1-ms-Prompt (FLL-Phase)
    acc_e = acc_p = acc_l = 0j                    # Akkumulatoren (PLL-Phase)
    acc_d = 0j                                    # Σ P_k·conj(P_k−1) innerhalb der Blöcke
    fl_ms = 0                                     # ms im Falsch-Lock-Fenster
    acc_vorher = None
    korrekturen = 0
    n_acc = 0
    koh = 1
    t_start = start.code_start_sample / fs
    schwach_ms = 0
    status = "verfolgt"
    k = 0

    while k < n_max:
        step = f_code / fs
        blk = int(np.ceil((CODE_LEN - rem_code) / step))
        if pos + blk > ende:
            break
        x = leser.get(pos, blk)
        idx = idx_cache[:blk]
        # Träger abmischen
        phase = rem_traeger + (f_traeger / fs) * idx
        bb = x * np.exp(-2j * np.pi * phase).astype(np.complex64)
        # Korrelatoren Early / Prompt / Late
        ph = rem_code + step * idx + rand
        e = complex(bb @ code_ext[(ph + halb).astype(np.int64)])
        p = complex(bb @ code_ext[ph.astype(np.int64)])
        l_ = complex(bb @ code_ext[(ph - halb).astype(np.int64)])

        t_ms = out["sample"][k] = pos - rem_code / step
        t_lauf = t_ms / fs - t_start
        out["ie"][k], out["qe"][k] = e.real, e.imag
        out["ip"][k], out["qp"][k] = p.real, p.imag
        out["il"][k], out["ql"][k] = l_.real, l_.imag
        out["f_traeger"][k] = f_traeger
        out["f_code"][k] = f_code
        out["traegerphase"][k] = traeger_acc + rem_traeger
        out["modus"][k] = modus

        # NCOs weiterschalten
        T1 = blk / fs
        dphi = f_traeger * T1
        traeger_acc += np.floor(rem_traeger + dphi)
        rem_traeger = (rem_traeger + dphi) % 1.0
        rem_code = rem_code + blk * step - CODE_LEN
        pos += blk

        if modus == MODUS_FLL:
            # ---- FLL mit 1 ms, parallel Statistik der Bitwechsel ----
            e_fll = 0.0
            if p_vorher is not None:
                kreuz = p_vorher.real * p.imag - p_vorher.imag * p.real
                punkt = p_vorher.real * p.real + p_vorher.imag * p.imag
                if punkt != 0:
                    e_fll = np.arctan(kreuz / punkt) / (2 * np.pi * T1)       # [Hz]
                if t_lauf >= par.einschwingzeit and punkt < 0:
                    hist[k % 20] += 1
            p_vorher = p
            ae, al = abs(e), abs(l_)
            e_dll = (ae - al) / (ae + al) * (2 - par.korrelatorabstand) / 2 if ae + al else 0.0
            bn_fll = par.bn_fll_start if t_lauf < par.einschwingzeit else par.bn_fll_bitsuche
            vel += T1 * (bn_fll / 0.25) * e_fll           # FLL 1. Ordnung: Bn = w0/4
            f_traeger = vel
            f_code = F_CHIP * (1 + vel / F_L1) + 4 * par.bn_dll_start * e_dll
            out["e_fll"][k], out["e_dll"][k] = e_fll, e_dll
            # Bitgrenze bestimmen, sobald genug Statistik vorliegt
            if t_lauf >= par.einschwingzeit + par.bitsuche_ms / 1000:
                bitgrenze = bitgrenze_aus_wechseln(hist)
                if bitgrenze is None and t_lauf >= par.einschwingzeit + par.bitsuche_max_ms / 1000:
                    status = f"verloren nach {t_lauf:.1f} s (keine Bitgrenze – kein Signal?)"
                    k += 1
                    break
                if bitgrenze is not None:
                    koh = par.koh_ms
                    modus = MODUS_PLL
                    pll_ab = t_lauf
                    acc_e = acc_p = acc_l = 0j
                    n_acc = 0
        else:
            # ---- PLL: kohärent über koh ms, Blöcke an der Bitgrenze ausgerichtet ----
            if (k - bitgrenze) % koh == 0:
                acc_e = acc_p = acc_l = 0j
                n_acc = 0
            elif n_acc > 0:
                # Phasenfortschritt von ms zu ms innerhalb desselben Bits (kein Bitwechsel)
                acc_d += p * p_vorher.conjugate()
            p_vorher = p
            acc_e += e
            acc_p += p
            acc_l += l_
            n_acc += 1
            if (k + 1 - bitgrenze) % koh == 0 and n_acc == koh:
                T = koh * T1
                e_pll = np.arctan(acc_p.imag / acc_p.real) / (2 * np.pi) if acc_p.real else 0.0
                # FLL-Stützung aus aufeinanderfolgenden Blöcken (rauscharm, aber bei
                # ±1/(2T) = ±50 Hz mehrdeutig – dagegen hilft der Falsch-Lock-Detektor)
                e_fll = 0.0
                if acc_vorher is not None:
                    kreuz = acc_vorher.real * acc_p.imag - acc_vorher.imag * acc_p.real
                    punkt = acc_vorher.real * acc_p.real + acc_vorher.imag * acc_p.imag
                    if punkt != 0:
                        e_fll = np.arctan(kreuz / punkt) / (2 * np.pi * T)
                acc_vorher = acc_p
                ae, al = abs(acc_e), abs(acc_l)
                e_dll = (ae - al) / (ae + al) * (2 - par.korrelatorabstand) / 2 if ae + al else 0.0
                # PLL 2. Ordnung mit FLL-Stützung, DLL 1. Ordnung trägergestützt
                vel += T * (w0p * w0p * e_pll + (par.bn_fll / 0.25) * e_fll)
                f_traeger = vel + a2 * w0p * e_pll
                f_code = F_CHIP * (1 + vel / F_L1) + 4 * par.bn_dll * e_dll
                # Falsch-Lock-Detektor: Phasenschritte von ms zu ms innerhalb der Bits
                # über ~200 ms mitteln – eindeutig bis ±500 Hz. Rastet die PLL auf einem
                # Nebenmaximum ein (typisch ±50 Hz bei 10 ms), springt die Frequenz zurück.
                fl_ms += koh
                if fl_ms >= par.falschlock_ms:
                    if acc_d != 0:
                        f_fehler = float(np.angle(acc_d)) / (2 * np.pi * T1)
                        if abs(f_fehler) > par.falschlock_hz:
                            vel += f_fehler
                            f_traeger += f_fehler
                            korrekturen += 1
                    acc_d = 0j
                    fl_ms = 0
                sl = slice(k + 1 - koh, k + 1)
                out["e_pll"][sl], out["e_fll"][sl], out["e_dll"][sl] = e_pll, e_fll, e_dll

        # Lock-Indikator (aus kohärenten Summen im PLL-Betrieb) und C/N0
        lf = par.lock_fenster_ms
        if (k + 1) % lf == 0 and modus == MODUS_PLL and out["modus"][k + 1 - lf] == MODUS_PLL:
            kk = koh if (koh > 1) else 1
            seg_i = out["ip"][k + 1 - lf:k + 1].reshape(-1, kk).sum(axis=1)
            seg_q = out["qp"][k + 1 - lf:k + 1].reshape(-1, kk).sum(axis=1)
            a = np.abs(seg_i).sum()
            b = np.abs(seg_q).sum()
            out["lock"][k + 1 - lf:k + 1] = (a * a - b * b) / (a * a + b * b)
        cf = par.cn0_fenster_ms
        if (k + 1) % cf == 0:
            seg = out["ip"][k + 1 - cf:k + 1] + 1j * out["qp"][k + 1 - cf:k + 1]
            cn0 = _cn0_momente(seg, 1e-3)
            out["cn0"][k + 1 - cf:k + 1] = cn0
            lock_jetzt = out["lock"][k]
            schwach = (not np.isfinite(cn0) or cn0 < par.verlust_cn0 or
                       (modus == MODUS_PLL and np.isfinite(lock_jetzt)
                        and lock_jetzt < par.verlust_lock))
            schwach_ms = schwach_ms + cf if schwach else 0
            if schwach_ms >= par.verlust_dauer * 1000 and t_lauf > par.einschwingzeit:
                status = f"verloren nach {t_lauf:.1f} s"
                k += 1
                break
        k += 1

    daten = {key: arr[:k] for key, arr in out.items()}
    return TrackSpur(prn=start.prn, fs=fs, daten=daten, status=status,
                     rechenzeit=time.time() - t_rechen, start=start,
                     einschwingzeit=par.einschwingzeit, lock_schwelle=par.lock_schwelle,
                     bitgrenze=bitgrenze, pll_ab_s=pll_ab, korrekturen=korrekturen)


def _verfolge_args(args):
    return verfolge(*args)


def verfolge_alle(path: str, starts: Sequence[KanalStart], par: TrackParameter,
                  prozesse: int = 0, fortschritt=None) -> List[TrackSpur]:
    """Verfolgt mehrere Kanäle; parallel auf mehreren CPU-Kernen, wenn prozesse != 1."""
    if prozesse == 0:
        prozesse = min(len(starts), os.cpu_count() or 1)
    spuren = []
    if prozesse <= 1 or len(starts) <= 1:
        for s in starts:
            sp = verfolge(path, s, par)
            if fortschritt:
                fortschritt(sp)
            spuren.append(sp)
        return spuren
    try:
        with ProcessPoolExecutor(max_workers=prozesse) as ex:
            for sp in ex.map(_verfolge_args, [(path, s, par) for s in starts]):
                if fortschritt:
                    fortschritt(sp)
                spuren.append(sp)
    except (BrokenProcessPool, OSError):
        # Hilfsprozesse nicht verfügbar (z. B. eingeschränkte Umgebung): seriell weiter
        erledigt = {sp.prn for sp in spuren}
        for s in starts:
            if s.prn in erledigt:
                continue
            sp = verfolge(path, s, par)
            if fortschritt:
                fortschritt(sp)
            spuren.append(sp)
    return spuren


def starts_aus_acq(acq: dict, prns: Optional[Sequence[int]] = None) -> List[KanalStart]:
    """Startwerte aus dem JSON-Ergebnis der Acquisition (nur gefundene Satelliten)."""
    gefunden = set(acq["gefunden"])
    out = []
    for k in acq["kanaele"]:
        if (prns is None and k["prn"] in gefunden) or (prns is not None and k["prn"] in prns):
            out.append(KanalStart(prn=k["prn"], doppler=k["doppler_hz"],
                                  code_start_sample=k["code_start_sample_absolut"]))
    return out


def speichere(path: str, spuren: Sequence[TrackSpur], par: TrackParameter, quelle: str) -> None:
    """Speichert alle Spuren in einer komprimierten .npz-Datei (Übergabe an Stufe 3)."""
    arrays = {}
    for sp in spuren:
        for key, arr in sp.daten.items():
            arrays[f"prn{sp.prn}_{key}"] = arr
    meta = {
        "stufe": "tracking", "quelle": quelle, "fs": par.fs,
        "parameter": asdict(par),
        "kanaele": [dict(sp.zusammenfassung(),
                         start=asdict(sp.start) if sp.start else None) for sp in spuren],
    }
    np.savez_compressed(path, meta=np.array(json.dumps(meta, ensure_ascii=False)), **arrays)


def lade(path: str) -> tuple:
    """Lädt gespeicherte Spuren. Rückgabe (Liste TrackSpur, Metadaten)."""
    z = np.load(path, allow_pickle=False)
    meta = json.loads(str(z["meta"]))
    spuren = []
    par = meta.get("parameter", {})
    for k in meta["kanaele"]:
        prn = k["prn"]
        daten = {f: z[f"prn{prn}_{f}"] for f in FELDER if f"prn{prn}_{f}" in z}
        st = KanalStart(**k["start"]) if k.get("start") else None
        spuren.append(TrackSpur(prn=prn, fs=meta["fs"], daten=daten, status=k["status"],
                                rechenzeit=k.get("rechenzeit_s", 0.0), start=st,
                                einschwingzeit=par.get("einschwingzeit", 0.25),
                                lock_schwelle=par.get("lock_schwelle", 0.6),
                                bitgrenze=k.get("bitgrenze"), pll_ab_s=k.get("pll_ab_s"),
                                korrekturen=k.get("falschlock_korrekturen", 0)))
    return spuren, meta
