"""Kommandozeile: gpslab <befehl> …

  gpslab info   DATEI         Pegel, Übersteuerung, DC, Spektrum einer Aufnahme
  gpslab synth  AUSGABE       synthetische GPS-Aufnahme erzeugen (nur als Datei!)
  gpslab acq    DATEI         Stufe 1: Satellitensuche (Acquisition)
  gpslab track  DATEI         Stufe 2: Satelliten verfolgen (Tracking)
  gpslab trackplot SPUR.npz   gespeicherte Tracking-Ergebnisse anzeigen
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from typing import Optional

import numpy as np

from . import __version__
from .konstanten import F_L1


# --------------------------------------------------------------------------- Hilfen

def _zahl(text: str) -> float:
    """Erlaubt Angaben wie 4e6, 4M, 1575.42M, 40k."""
    t = text.strip().replace(",", ".")
    faktor = {"k": 1e3, "K": 1e3, "M": 1e6, "G": 1e9}.get(t[-1:], None)
    return float(t[:-1]) * faktor if faktor else float(t)


def _gemeinsame_eingabe(ap: argparse.ArgumentParser):
    ap.add_argument("datei", help="IQ-Datei (z. B. von hackrf_transfer -r)")
    ap.add_argument("--fs", type=_zahl, default=4e6, help="Abtastrate [Hz] (Standard 4e6)")
    ap.add_argument("--format", default="int8",
                    help="Sampleformat: int8 (HackRF), uint8 (RTL-SDR), int16, float32 "
                         "(Standard int8)")
    ap.add_argument("--fc", type=_zahl, default=F_L1,
                    help="Mittenfrequenz der Aufnahme [Hz] (Standard 1575.42M)")


def _pruefe_datei(pfad: str):
    if not os.path.isfile(pfad):
        sys.exit(f"Datei nicht gefunden: {pfad}")


def _mittenversatz(args) -> float:
    """Liegt die Aufnahme nicht genau auf L1, erscheint das Signal um F_L1 − fc verschoben."""
    return F_L1 - args.fc


# --------------------------------------------------------------------------- info

def cmd_info(args):
    from . import iq as iqm
    _pruefe_datei(args.datei)
    n_total = iqm.anzahl_samples(args.datei, args.format)
    dauer = n_total / args.fs
    print(f"Datei:        {args.datei}")
    print(f"Format:       {args.format}, {args.fs/1e6:g} MS/s, Mitte {args.fc/1e6:.6f} MHz")
    print(f"Länge:        {n_total} Samples = {dauer:.2f} s")
    if n_total == 0:
        return
    # Pegelverlauf in Abschnitten
    abschnitt = int(args.abschnitt * args.fs)
    zeiten, pegel = [], []
    gesamt = None
    print(f"\n   Zeit [s]   RMS [LSB]   Pegel [dBFS]   Clipping   DC [LSB]")
    for i, pos in enumerate(range(0, n_total, abschnitt)):
        n = min(abschnitt, n_total - pos)
        st = iqm.statistik(iqm.read_iq(args.datei, args.format, pos, n), args.format)
        zeiten.append(pos / args.fs)
        pegel.append(st.dbfs)
        if i < args.zeilen:
            print(f"   {pos/args.fs:8.2f}   {st.rms:9.2f}   {st.dbfs:12.1f}   "
                  f"{100*st.clipping_anteil:7.3f} %   {st.dc.real:+.2f}{st.dc.imag:+.2f}j")
        if gesamt is None:
            gesamt = st
    if len(zeiten) > args.zeilen:
        print(f"   … ({len(zeiten) - args.zeilen} weitere Abschnitte)")
    print(f"\nPegel min/max: {min(pegel):.1f} / {max(pegel):.1f} dBFS")
    print(f"I/Q-Ungleichgewicht (1. Abschnitt): {gesamt.iq_amplitude_db:+.2f} dB, "
          f"{gesamt.iq_phase_grad:+.2f}°")
    bewertung = []
    if max(pegel) > -10:
        bewertung.append("Pegel hoch – Übersteuerung möglich, Verstärkung (-l/-g) senken.")
    if min(pegel) < -40:
        bewertung.append("Pegel sehr niedrig – nur wenige Quantisierungsstufen, "
                         "Verstärkung erhöhen (-l/-g).")
    if gesamt.clipping_anteil > 1e-4:
        bewertung.append("Clipping erkannt – Verstärkung senken.")
    if pegel and len(pegel) > 1 and pegel[0] < np.median(pegel) - 3:
        bewertung.append("Anfang deutlich leiser – Einschwingen; --skip bei acq verwenden.")
    print("Bewertung:    " + ("\n              ".join(bewertung) if bewertung else
                              "Pegel in Ordnung (für GNSS ist −35 … −15 dBFS gut)."))

    if args.plot or args.bild:
        from . import plots
        n = min(n_total, int(args.fs * 0.5))
        freq, psd = iqm.spektrum(iqm.read_iq(args.datei, args.format, 0, n, remove_dc=False),
                                 args.fs)
        plots.info(freq, psd, zeiten, pegel, args.fs, args.bild, args.plot)


# --------------------------------------------------------------------------- synth

def _parse_sat(text: str):
    from .signalgen import SatSignal
    teile = text.split(":")
    if not 1 <= len(teile) <= 4:
        raise argparse.ArgumentTypeError("Format: PRN[:DOPPLER[:CODEPHASE[:CN0]]]")
    werte = [_zahl(t) for t in teile]
    s = SatSignal(prn=int(werte[0]))
    if len(werte) > 1:
        s.doppler = werte[1]
    if len(werte) > 2:
        s.code_phase = werte[2]
    if len(werte) > 3:
        s.cn0 = werte[3]
    return s


def _parse_stoerer(text: str):
    """ART:JS[:FREQ[:START[:ENDE]]] – z. B. cw:25:200k:10 oder rauschen:10::5:20"""
    from .signalgen import Stoerer
    t = text.split(":")
    if len(t) < 2 or t[0] not in ("cw", "rauschen"):
        raise argparse.ArgumentTypeError("ART:JS[:FREQ[:START[:ENDE]]], ART = cw oder rauschen")
    wert = lambda i, d: _zahl(t[i]) if len(t) > i and t[i] else d
    return Stoerer(t[0], float(t[1]), wert(2, 0.0), wert(3, 0.0), wert(4, None))


def _parse_spoofer(text: str):
    """LOCATOR[:START[:CN0[:ZEITVERSATZ]]]"""
    t = text.split(":")
    try:
        from .position import maidenhead_feld
        maidenhead_feld(t[0])
        return {"ort": t[0], "start_s": float(t[1]) if len(t) > 1 and t[1] else 0.0,
                "cn0": float(t[2]) if len(t) > 2 and t[2] else 48.0,
                "zeitversatz_s": float(t[3]) if len(t) > 3 and t[3] else 0.0}
    except (ValueError, KeyError) as e:
        raise argparse.ArgumentTypeError(f"LOCATOR[:START[:CN0[:ZEITVERSATZ]]] ({e})")


def cmd_synth(args):
    from .signalgen import Szenario, erzeuge_datei, zufalls_szenario
    if args.spoofer and not args.ort:
        sys.exit("--spoofer braucht --ort (bahnkonsistentes Szenario)")
    if args.ort:
        from .waechter import beispiel_szenario
        sz, _ = beispiel_szenario(args.ort, args.dauer, fs=args.fs, tow=args.tow,
                                  woche=args.woche, max_sats=args.anzahl,
                                  stoerer=args.stoerer or [], spoofer=args.spoofer,
                                  seed=args.seed or 4, ppm=args.ppm)
        sz.pegel_dbfs = args.pegel
    elif args.sat:
        sz = Szenario(fs=args.fs, ppm=args.ppm, pegel_dbfs=args.pegel, seed=args.seed,
                      sats=args.sat)
    else:
        sz = zufalls_szenario(args.anzahl, fs=args.fs, ppm=args.ppm, seed=args.seed,
                              cn0_bereich=(args.cn0_min, args.cn0_max), pegel_dbfs=args.pegel)
    sz.dc = complex(args.dc, args.dc)
    if not args.ort:
        sz.stoerer = args.stoerer or []
    for sat in sz.sats:
        if args.ort:
            continue                          # Navigationsdaten passen schon zur Bahn
        if args.zufallsbits:
            sat.nav_tow_s = None
        elif sat.nav_bits is None:
            sat.nav_tow_s, sat.nav_woche = args.tow, args.woche
    print("Erzeuge synthetische GPS-Aufnahme (nur zur Auswertung – niemals aussenden!)")
    print(f"  {args.dauer:g} s, {args.fs/1e6:g} MS/s, {args.format}, Pegel {args.pegel:g} dBFS, "
          f"Quarzversatz {args.ppm:+g} ppm = {sz.versatz_hz():+.0f} Hz")
    if args.zufallsbits:
        print("  Navigationsbits: zufällig")
    else:
        from .navigation import gps_zeit_text
        print(f"  Navigationsnachricht ab {gps_zeit_text(args.woche, args.tow)} "
              f"(Woche {args.woche}, TOW {args.tow:g} s, Beispiel-Ephemeriden)")
    print("   PRN   Doppler[Hz]   gemessen[Hz]   Codephase[Chips]   C/N0[dB-Hz]")
    for s in sz.sats:
        print(f"   {s.prn:3d}   {s.doppler:+10.0f}   {sz.gemessener_doppler(s):+11.0f}   "
              f"{s.code_phase:16.2f}   {s.cn0:11.1f}"
              + (f"   ab {s.start_s:g} s (Spoofer)" if s.start_s or args.spoofer and s.cn0 ==
                 args.spoofer["cn0"] else ""))
    for st in sz.stoerer:
        print(f"  Störer {st.art}: J/S {st.js_db:g} dB, {st.frequenz / 1e3:+g} kHz, "
              f"{st.start_s:g} s bis {'Ende' if st.ende_s is None else f'{st.ende_s:g} s'}")
    t0 = time.time()
    n = erzeuge_datei(args.ausgabe, sz, args.dauer, args.format)
    print(f"Geschrieben: {args.ausgabe} ({n} Samples) und {args.ausgabe}.json "
          f"in {time.time()-t0:.1f} s")


# --------------------------------------------------------------------------- acq

def _prn_liste(text: str):
    prns = set()
    for teil in text.split(","):
        if "-" in teil:
            a, b = teil.split("-")
            prns.update(range(int(a), int(b) + 1))
        elif teil.strip():
            prns.add(int(teil))
    if not prns or min(prns) < 1 or max(prns) > 32:
        raise argparse.ArgumentTypeError("PRNs 1–32, z. B. 1-32 oder 3,7,12")
    return sorted(prns)


def cmd_acq(args):
    from .acquisition import AcqParameter, acquire, korrelation, nachsuche, samples_pro_ms
    from .iq import anzahl_samples, read_iq

    _pruefe_datei(args.datei)
    par = AcqParameter(fs=args.fs, ms=args.ms, doppler_max=args.doppler,
                       doppler_step=args.step,
                       doppler_mitte=args.mitte + _mittenversatz(args),
                       schwelle=args.schwelle, z_schwelle=args.signifikanz,
                       max_sat_doppler=args.max_sat_doppler,
                       max_ppm=args.max_ppm, code_doppler=not args.ohne_code_doppler,
                       prns=args.prn)
    n = samples_pro_ms(args.fs)
    ms_lesen = max(args.ms, args.nachsuche or 0)
    start = int(round(args.skip * args.fs / 1000))
    total = anzahl_samples(args.datei, args.format)
    if start + ms_lesen * n > total:
        sys.exit(f"Datei zu kurz: {total/args.fs:.3f} s vorhanden, benötigt "
                 f"{(start + ms_lesen*n)/args.fs:.3f} s (--skip {args.skip:g} ms + {ms_lesen} ms)")
    print(f"Lese {args.datei} ab {args.skip:g} ms …")
    iq = read_iq(args.datei, args.format, start, ms_lesen * n, remove_dc=True)
    rms = float(np.sqrt(np.mean(np.abs(iq[: args.ms * n]) ** 2)))
    from .iq import get_format
    vs = get_format(args.format).vollaussteuerung
    print(f"  {args.ms * n} Samples, RMS {rms:.1f} LSB ({20*np.log10(max(rms,1e-12)/vs):.1f} dBFS)")

    n_dop = len(par.dopplers())
    print(f"Suche PRN {_prn_text(par.prns)}, Doppler {par.doppler_mitte:+.0f} Hz ±"
          f"{par.doppler_max/1000:g} kHz in {par.doppler_step:g}-Hz-Schritten ({n_dop} Bins), "
          f"{par.ms} ms nichtkohärent …")
    erg = acquire(iq, par, start_sample=start)
    print(f"  fertig in {erg.rechenzeit:.1f} s")

    if args.nachsuche:
        if erg.versatz_sicher:
            print(f"Nachsuche: übrige PRNs im Fenster {erg.versatz_hz:+.0f} Hz "
                  f"±{par.max_sat_doppler/1000:g} kHz mit {args.nachsuche} ms …")
            t0 = time.time()
            neu = nachsuche(erg, iq, args.nachsuche)
            print(f"  fertig in {time.time()-t0:.1f} s, neu gefunden: "
                  f"{', '.join(map(str, neu)) if neu else 'keine'}")
        else:
            print("Nachsuche übersprungen: Quarzversatz nicht sicher geschätzt (< 3 Satelliten).")
    print()
    _tabelle(erg)
    _soll_vergleich(args, erg)

    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump(erg.als_dict(), fh, indent=2, ensure_ascii=False)
        print(f"\nErgebnis gespeichert: {args.json}")

    if args.plot or args.bild:
        from . import plots
        prn = args.flaeche or (max(erg.kanaele, key=lambda k: k.signifikanz).prn)
        # Korrelationsfläche nur für den gewünschten Satelliten nachrechnen (spart Speicher)
        k = erg.kanal(prn)
        roh = korrelation(iq, par.fs, par.ms, par.dopplers(), [prn], par.code_doppler, [prn])
        erg.flaechen[prn] = roh["flaechen"][prn]
        erg.doppler_profil[prn] = roh["profil"][0]
        plots.acquisition(erg, prn, args.bild, args.plot)


def _prn_text(prns):
    prns = list(prns)
    if prns == list(range(prns[0], prns[-1] + 1)) and len(prns) > 2:
        return f"{prns[0]}–{prns[-1]}"
    return ",".join(map(str, prns))


def _tabelle(erg):
    print(" PRN  Peak/Neben  Signif.  SNR[dB]  C/N0*[dB-Hz]  Doppler gemessen  Sat-Doppler  "
          "Codephase[Chips]  Status")
    print(" ---  ----------  -------  -------  ------------  ----------------  -----------  "
          "----------------  ------")
    for k in sorted(erg.kanaele, key=lambda k: -k.signifikanz):
        sd = f"{k.sat_doppler:+8.0f} Hz" if k.sat_doppler is not None else "          -"
        cn0 = f"{k.cn0_dbhz:12.1f}" if k.gefunden else "           -"
        st = k.status + (" (Nachsuche)" if k.nachsuche else "")
        if k.hinweis:
            st += f" – {k.hinweis}"
        print(f" {k.prn:3d}  {k.ratio:10.2f}  {k.signifikanz:7.1f}  {k.snr_db:7.1f}  {cn0}  {k.doppler:+13.0f} Hz  "
              f"{sd}  {k.code_phase_chips:16.2f}  {st}")
    print()
    gef = erg.gefunden()
    if gef:
        print(f"Gefunden: {len(gef)} Satelliten: {', '.join(str(k.prn) for k in gef)}")
        if erg.versatz_hz is not None:
            print(f"Gemeinsamer Frequenzversatz (Empfängeroszillator): {erg.versatz_hz:+.0f} Hz "
                  f"≈ {erg.versatz_ppm:+.2f} ppm"
                  + ("" if erg.versatz_sicher else "  (unsicher)"))
        print("  Sat-Doppler = gemessener Doppler minus Versatz; realistisch sind etwa ±5 kHz.")
        print("  Der Versatz ist der Median der Funde – Genauigkeit ca. ±1–2 kHz, "
              "exakt erst mit der Positionslösung.")
        print(f"  Gefunden heißt: Peak/Nebenpeak ≥ {erg.parameter.schwelle:g} oder "
              f"Signifikanz ≥ {erg.parameter.z_schwelle:g} σ.")
        print("  * C/N0 aus der Acquisition: grobe Schätzung (eher 1–2 dB zu niedrig).")
    else:
        print("Keine Satelliten über der Schwelle gefunden.")
        print("Tipps: Antenne mit freier Sicht zum Himmel, Bias-Tee aktiv (-p 1)?, "
              "--ms 100 oder --nachsuche 400 probieren, Verstärkung prüfen (gpslab info), ohne TCXO --doppler 40000.")
    for h in erg.hinweise:
        print(f"Hinweis: {h}")


def _soll_vergleich(args, erg):
    """Bei synthetischen Dateien: Vergleich mit den Sollwerten aus DATEI.json."""
    meta_pfad = args.datei + ".json"
    if args.ohne_soll or not os.path.isfile(meta_pfad):
        return
    try:
        with open(meta_pfad, encoding="utf-8") as fh:
            meta = json.load(fh)
        sats = meta["satelliten"]
    except (OSError, ValueError, KeyError):
        return
    print(f"\nVergleich mit Sollwerten aus {meta_pfad} (synthetische Aufnahme):")
    print(f"  Versatz soll {meta['versatz_hz']:+.0f} Hz, ist "
          + (f"{erg.versatz_hz:+.0f} Hz" if erg.versatz_hz is not None else "–"))
    print("   PRN   C/N0 soll   gefunden   ΔDoppler[Hz]   ΔCodephase[Chips]")
    soll_prns = set()
    for s in sats:
        soll_prns.add(s["prn"])
        if s["prn"] not in [k.prn for k in erg.kanaele]:
            continue
        k = erg.kanal(s["prn"])
        start_chips = erg.start_sample * 1.023e6 / erg.parameter.fs
        # Codephase des Solls zum Startsample des Suchfensters fortschreiben
        cp_soll = (s["code_phase"] - start_chips * (1 + s["gemessener_doppler"] / F_L1)) % 1023
        dcp = (k.code_phase_chips - cp_soll + 511.5) % 1023 - 511.5
        print(f"   {s['prn']:3d}   {s['cn0']:9.1f}   {'ja' if k.ok else 'NEIN':>8}   "
              f"{k.doppler - s['gemessener_doppler']:+12.1f}   {dcp:+17.3f}")
    fehl = [k.prn for k in erg.gefunden() if k.prn not in soll_prns]
    print(f"  Fehlalarme: {', '.join(map(str, fehl)) if fehl else 'keine'}")


# --------------------------------------------------------------------------- track

def _acq_fuer_tracking(args) -> dict:
    """Startwerte: aus --acq JSON oder durch eigene (gestufte) Acquisition."""
    from .acquisition import AcqParameter, suche_gestuft
    if args.acq:
        with open(args.acq, encoding="utf-8") as fh:
            return json.load(fh)
    print("Keine --acq-Datei angegeben: führe zuerst die Acquisition aus …")
    par = AcqParameter(fs=args.fs, ms=args.ms, doppler_max=args.doppler,
                       doppler_mitte=_mittenversatz(args))
    try:
        erg, _iq = suche_gestuft(args.datei, args.format, par, skip_ms=args.skip,
                                 nachsuche_ms=args.nachsuche, lang_ms=args.lang_ms)
    except ValueError as e:
        sys.exit(str(e))
    print(f"  gefunden: {', '.join(str(k.prn) for k in erg.gefunden()) or 'keine'} "
          f"({erg.rechenzeit:.1f} s)")
    return erg.als_dict()


def _track_tabelle(spuren):
    print(" PRN  Dauer[s]  Bitgrenze  PLL ab[s]  C/N0[dB-Hz]  Lock-Anteil  "
          "Doppler Start→Ende [Hz]  Rate[Hz/s]  Status")
    print(" ---  --------  ---------  ---------  -----------  -----------  "
          "-----------------------  ----------  ------")
    for sp in spuren:
        z = sp.zusammenfassung()
        if not z.get("codeperioden"):
            print(f" {sp.prn:3d}  {'–':>8}  {sp.status}")
            continue
        cn0 = f"{z['cn0_mittel_dbhz']:11.1f}" if z["cn0_mittel_dbhz"] is not None else "          –"
        rate = f"{z['doppler_rate_hz_s']:+10.2f}" if z["doppler_rate_hz_s"] is not None else "         –"
        pll = f"{z['pll_ab_s']:9.2f}" if z["pll_ab_s"] is not None else "        –"
        bg = f"{z['bitgrenze']:9d}" if z["bitgrenze"] is not None else "        –"
        print(f" {sp.prn:3d}  {z['dauer_s']:8.2f}  {bg}  {pll}  {cn0}  "
              f"{100*z['lock_anteil']:10.1f} %  {z['doppler_start_hz']:+10.0f} → "
              f"{z['doppler_ende_hz']:+8.0f}  {rate}  {sp.status}")
    print("\n  Lock-Anteil: Zeitanteil im PLL-Betrieb mit Lock-Indikator > Schwelle.")
    print("  Die Doppler-Rate echter Satelliten liegt bei etwa −1 … +1 Hz/s "
          "(plus Drift des Empfängeroszillators).")


def _spuren_berechnen(args):
    from .tracking import TrackParameter, starts_aus_acq, verfolge_alle
    _pruefe_datei(args.datei)
    acq = _acq_fuer_tracking(args)
    starts = starts_aus_acq(acq, args.prn)
    if not starts:
        sys.exit("Keine Satelliten zum Verfolgen (Acquisition ohne Fund).")
    par = TrackParameter(fs=args.fs, fmt=args.format, dauer=args.dauer, koh_ms=args.koh_ms,
                         bn_pll=args.bn_pll, bn_dll=args.bn_dll, bn_fll=args.bn_fll,
                         korrelatorabstand=args.korrelatorabstand)
    print(f"Verfolge PRN {', '.join(str(s.prn) for s in starts)}"
          + (f" über {args.dauer:g} s" if args.dauer else " bis zum Dateiende")
          + f" (PLL {par.bn_pll:g} Hz, {par.koh_ms} ms kohärent, DLL {par.bn_dll:g} Hz) …")
    t0 = time.time()

    def fortschritt(sp):
        print(f"  PRN {sp.prn:2d}: {len(sp)} ms in {sp.rechenzeit:.1f} s – {sp.status}")

    spuren = verfolge_alle(args.datei, starts, par, prozesse=args.prozesse,
                           fortschritt=fortschritt)
    print(f"  gesamt {time.time() - t0:.1f} s\n")
    return spuren, par


def cmd_track(args):
    from .tracking import speichere
    spuren, par = _spuren_berechnen(args)
    _track_tabelle(spuren)
    if args.npz:
        speichere(args.npz, spuren, par, args.datei)
        print(f"\nSpuren gespeichert: {args.npz}")
    _track_grafik(args, spuren)


def _track_grafik(args, spuren):
    if not (args.plot or args.bild):
        return
    from . import plots
    if args.kanal:
        sp = next((s for s in spuren if s.prn == args.kanal), None)
        if sp is None:
            sys.exit(f"PRN {args.kanal} wurde nicht verfolgt.")
        plots.tracking_kanal(sp, args.bild, args.plot)
    else:
        plots.tracking_uebersicht(spuren, args.bild, args.plot)


def cmd_trackplot(args):
    from .tracking import lade
    _pruefe_datei(args.spur)
    spuren, meta = lade(args.spur)
    print(f"Spuren aus {args.spur} (Quelle {meta.get('quelle')}):\n")
    _track_tabelle(spuren)
    if not (args.plot or args.bild):
        args.plot = True
    _track_grafik(args, spuren)


# --------------------------------------------------------------------------- nav

def _nav_tabelle(kanaele):
    from .navigation import gps_zeit_text
    print(" PRN   Bits  Subframes        Wörter ok  Woche  erste Sendezeit (Subframe-Beginn)  Status")
    print(" ---  -----  ---------------  ---------  -----  ---------------------------------  ------")
    for k in kanaele:
        ids = " ".join(str(sf.id) + ("" if sf.ok else "*") for sf in k.subframes) or "–"
        w = f"{k.woerter - k.paritaetsfehler}/{k.woerter}" if k.woerter else "–"
        zm = k.zeitmarke()
        zeit = gps_zeit_text(k.woche, zm["tow_s"]) if zm else "–"
        woche = str(k.woche) if k.woche is not None else "–"
        print(f" {k.prn:3d}  {len(k.strom):5d}  {ids:15s}  {w:>9s}  {woche:>5s}  {zeit:33s}  {k.hinweis}")
    print("\n  * = Subframe unvollständig (Dateiende) oder mit Paritätsfehlern.")


def _nav_details(kanaele):
    from .navigation import FELDER_IONO_UTC, FELDER_SF, uhrkorrektur
    einheiten = {n: t[4] for tab in list(FELDER_SF.values()) + [FELDER_IONO_UTC] for n, t in tab.items()}
    for k in kanaele:
        zm = k.zeitmarke()
        if zm:
            print(f"\nPRN {k.prn}: Bit {zm['bit']} (Sample {zm['sample']:.1f}) wurde zur GPS-Zeit "
                  f"{zm['tow_s']:.0f} s der Woche gesendet.")
        if k.ephemeride:
            e = k.ephemeride
            print(f"  Ephemeride (IODE {e['iode']}, t_oe {e['toe']:.0f} s, Gesundheit {e['gesundheit']}):")
            for name, wert in e.items():
                if name in einheiten:
                    print(f"    {name:12s} {wert: .12g} {einheiten[name]}")
            if zm:
                print(f"  Uhrkorrektur Δt_SV bei der Zeitmarke: {uhrkorrektur(e, zm['tow_s']) * 1e6:+.3f} µs")
        if k.iono_utc:
            print("  Ionosphäre/UTC (Subframe 4, Seite 18): "
                  + ", ".join(f"{n}={v:.4g}" for n, v in k.iono_utc.items()))


def _nav_soll(args, kanaele):
    """Vergleich mit dem Szenario einer synthetischen Datei."""
    pfad = args.datei + ".json"
    if not os.path.exists(pfad):
        return
    from .navigation import beispiel_ephemeride
    with open(pfad, encoding="utf-8") as fh:
        sz = json.load(fh)
    print("\nVergleich mit den Sollwerten der synthetischen Datei:")
    for k in kanaele:
        sat = next((x for x in sz["satelliten"] if x["prn"] == k.prn), None)
        if sat is None or sat.get("nav_tow_s") is None:
            continue
        zeilen = []
        zm = k.zeitmarke()
        if k.woche is not None:
            zeilen.append("Woche " + ("ok" if k.woche == sat["nav_woche"] else f"FALSCH ({k.woche})"))
        if zm:
            # Sendezeit muss innerhalb der Datei liegen (Bit 0 = nav_tow_s)
            t_rel = zm["tow_s"] - sat["nav_tow_s"]
            zeilen.append("Sendezeit " + ("ok" if 0 <= t_rel <= sz["dauer_s"] + 0.1
                                          else f"FALSCH ({t_rel:+.2f} s)"))
        if k.ephemeride:
            soll = beispiel_ephemeride(k.prn, k.ephemeride["toe"], sat["nav_woche"])
            abw = [n for n in ("sqrt_a", "e", "i0", "omega0", "omega", "m0", "af0")
                   if abs(k.ephemeride[n] - soll[n]) > 1e-6 * max(1.0, abs(soll[n]))]
            zeilen.append("Ephemeride ok" if not abw else "Ephemeride abweichend: " + ", ".join(abw))
        print(f"  PRN {k.prn:2d}: " + ("; ".join(zeilen) if zeilen else "nichts dekodiert"))


def cmd_nav(args):
    from .navigation import dekodiere, ergebnis_dict, referenz_aus_datei
    if args.spur:
        from .tracking import lade
        _pruefe_datei(args.spur)
        spuren, meta = lade(args.spur)
        print(f"Spuren aus {args.spur} (Quelle {meta.get('quelle')})")
        quelle = meta.get("quelle") or args.datei
    else:
        spuren, _par = _spuren_berechnen(args)
        quelle = args.datei
    if args.prn:
        spuren = [sp for sp in spuren if sp.prn in args.prn]
    t0 = time.time()
    kanaele = dekodiere(spuren, referenz_aus_datei(quelle))
    print(f"Navigationsnachricht dekodiert ({time.time() - t0:.2f} s):\n")
    _nav_tabelle(kanaele)
    _nav_details(kanaele)
    if not args.ohne_soll:
        _nav_soll(args, kanaele)
    if not any(k.ephemeride for k in kanaele):
        dauer = max((len(k.strom) for k in kanaele), default=0) / 50
        print(f"\nHinweis: Keine vollständige Ephemeride in {dauer:.0f} s Bits. Subframe 1–3 dauern "
              f"18 s am Stück, je nach Startpunkt braucht es bis zu 30 s – Aufnahmen ab etwa "
              f"40 s verwenden.")
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump(ergebnis_dict(kanaele, quelle), fh, indent=2, ensure_ascii=False)
        print(f"\nErgebnis gespeichert: {args.json}")
    if args.plot or args.bild:
        from . import plots
        plots.navigation(kanaele, spuren[0].fs if spuren else args.fs, args.bild, args.plot)


# --------------------------------------------------------------------------- pos

def _nav_und_spuren(args):
    from .navigation import dekodiere, referenz_aus_datei
    if args.spur:
        from .tracking import lade
        _pruefe_datei(args.spur)
        spuren, meta = lade(args.spur)
        print(f"Spuren aus {args.spur} (Quelle {meta.get('quelle')})")
        quelle = meta.get("quelle") or args.datei
    else:
        spuren, _par = _spuren_berechnen(args)
        quelle = args.datei
    if args.prn:
        spuren = [sp for sp in spuren if sp.prn in args.prn]
    return spuren, dekodiere(spuren, referenz_aus_datei(quelle)), quelle


def cmd_pos(args):
    from . import position as po
    spuren, navk, quelle = _nav_und_spuren(args)
    kan, hinweise = po.kanaele_aus(spuren, navk)
    iono = next((k.iono_utc for k in navk if k.iono_utc), None)
    if not args.ohne_iono and iono is None:
        hinweise.append("Keine Ionosphärenparameter empfangen (Subframe 4, Seite 18) – "
                        "Klobuchar mit Standardwerten")
    kor = po.Korrekturen(ionosphaere=not args.ohne_iono, troposphaere=not args.ohne_tropo,
                         iono_parameter=iono)
    print(f"Satelliten mit Zeitmarke und Ephemeride: "
          f"{', '.join(str(k.prn) for k in kan) or 'keine'}")
    for h in hinweise:
        print("  Hinweis: " + h)
    if len(kan) < 4:
        sys.exit("Für eine Position werden mindestens 4 Satelliten mit vollständiger Ephemeride "
                 "gebraucht – längere Aufnahme (≥ 40 s) verwenden.")
    fs = spuren[0].fs
    t0 = time.time()
    ls = po.positionen(kan, fs, args.intervall, kor, args.maske)
    if not ls:
        sys.exit("Keine Lösung gefunden.")
    woche = next((k.woche for k in navk if k.woche is not None), None)
    ls_sek = iono["dt_ls"] if iono else None
    z = po.zusammenfassung(ls, args.referenz, woche, ls_sek, kan)
    print(f"{len(ls)} Epochen im Abstand {args.intervall:g} s gelöst ({time.time() - t0:.2f} s)\n")
    print("   t [s]  Sats  Breite [°]   Länge [°]   Höhe [m]  PDOP  HDOP  RMS [m]  Uhr [km]")
    schritt = max(1, len(ls) // 12)
    for l in ls[::schritt]:
        la, lo, h = l.lla
        print(f"  {(l.sample / fs):6.1f}  {len(l.sats):4d}  {la:10.6f}  {lo:10.6f}  {h:9.1f}  "
              f"{l.dop['pdop']:4.1f}  {l.dop['hdop']:4.1f}  {l.rms:7.1f}  {l.uhr_m / 1000:8.2f}")
    st = z["streuung_m"]
    print(f"""
Position (Mittel über {z['epochen']} Epochen):
  Breite {z['breite']:.6f}°  Länge {z['laenge']:.6f}°  Höhe {z['hoehe']:.1f} m über Ellipsoid
  Locator {z['locator']}
  Streuung Ost {st['ost']:.1f} m, Nord {st['nord']:.1f} m, Höhe {st['oben']:.1f} m
  DOP: GDOP {z['dop']['gdop']:.1f}  PDOP {z['dop']['pdop']:.1f}  HDOP {z['dop']['hdop']:.1f}  \
VDOP {z['dop']['vdop']:.1f}  TDOP {z['dop']['tdop']:.1f}
  Zeit: {z['gps_zeit']} = {z['utc']} (GPS − UTC = {z['schaltsekunden']} s)
  Empfängeruhr: Fehler {z['uhrfehler_ms']:+.3f} ms (willkürlicher Start), Drift {z['uhrdrift_ppm']:+.3f} ppm""")
    sats = ls[len(ls) // 2]
    print("\n  PRN  Azimut  Elevation  Residuum [m]")
    for p in sorted(sats.az_el):
        az, el = sats.az_el[p]
        r = sats.residuen.get(p)
        print(f"  {p:3d}  {az:5.0f}°  {el:8.1f}°  " + (f"{r:+11.1f}" if r is not None else "  verworfen"))
    if z.get("doppler"):
        print("\nDoppler-Kontrolle (Bahn ↔ Träger):")
        for p, w in sorted(z["doppler"]["satelliten"].items()):
            print(f"  PRN {p:2d}: Bahn {w['bahn_hz']:+8.1f} Hz, gemessen {w['gemessen_hz']:+8.1f} Hz, "
                  f"Differenz {w['differenz_hz']:+7.1f} Hz")
    if "pruefung" in z:
        print(f"\nPlausibilität (Referenz {args.referenz}):")
        for p in z["pruefung"]:
            print(f"  {'✓' if p['ok'] else '✗'} {p['text']}")
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump(po.ergebnis_dict(ls, z, quelle, hinweise), fh, indent=2, ensure_ascii=False)
        print(f"\nErgebnis gespeichert: {args.json}")
    if args.plot or args.bild:
        from . import plots
        plots.position(ls, z, fs, args.referenz, args.bild, args.plot)


# --------------------------------------------------------------------------- live

def _live_zeile(z: dict) -> str:
    kan = " ".join(f"{k['prn']}{'*' if k['benutzt'] else ''}"
                   f"({k['cn0']:.0f})" if k["cn0"] is not None else f"{k['prn']}(–)"
                   for k in z["kanaele"])
    teile = [f"{z['laufzeit_s']:6.1f} s"]
    if z["pegel_dbfs"] is not None:
        teile.append(f"{z['pegel_dbfs']:.0f} dBFS")
    if z["auslastung"] is not None:
        teile.append(f"Last {100 * z['auslastung']:.0f} %")
    if z["verworfen_s"]:
        teile.append(f"verworfen {z['verworfen_s']:.1f} s")
    teile.append(f"Kanäle {kan or '–'}")
    l = z["loesung"]
    if l:
        teile.append(f"{l['breite']:.6f}° {l['laenge']:.6f}° {l['hoehe']:.0f} m "
                     f"{l['locator']} PDOP {l['dop']['pdop']:.1f} {l['uhrzeit_utc']} UTC")
        if l["alter_s"] > 5:
            teile.append(f"VERALTET (vor {l['alter_s']:.0f} s) – {z['hinweis']}")
    elif z["hinweis"]:
        teile.append(z["hinweis"])
    w = z.get("waechter")
    if w and w["stufe"]:
        teile.append(f"WÄCHTER: {w['text']}")
    return " | ".join(teile)


def cmd_live(args):
    import threading
    from . import hackrf, live
    from . import position as po
    speicher = None if args.ohne_speicher else (args.speicher or live.standard_speicherpfad())
    if args.datei:
        _pruefe_datei(args.datei)
        quelle = live.DateiQuelle(args.datei, args.fs, args.format, tempo=args.tempo)
        if not args.speicher:
            speicher = None          # Wiedergabe: Kaltstart, Zwischenspeicher unberührt
        print(f"Wiedergabe von {args.datei} "
              f"({'so schnell wie möglich' if args.tempo <= 0 else f'{args.tempo:g}× Echtzeit'})")
    else:
        par = hackrf.AufnahmeParameter(dauer=None, fs=args.fs, fc=args.fc, lna=args.lna,
                                       vga=args.vga, verstaerker=args.verstaerker,
                                       antennenspeisung=not args.ohne_antennenspeisung)
        try:
            quelle = live.HackRFQuelle(par, mitschnitt=args.mitschnitt)
        except (FileNotFoundError, ValueError) as e:
            sys.exit(str(e))
        print("HackRF live (nur Empfang): " + " ".join(quelle.befehl))
        if args.mitschnitt:
            print(f"Rohdaten werden mitgeschnitten: {args.mitschnitt}")
    lp = live.LiveParameter(fs=args.fs, intervall=args.intervall, maske_grad=args.maske,
                            ionosphaere=not args.ohne_iono, troposphaere=not args.ohne_tropo,
                            referenz=args.referenz or None, speicher=speicher,
                            warte_auf_suche=bool(args.datei) and args.tempo <= 0,
                            waechter=not args.ohne_waechter)
    print("Ephemeriden-Zwischenspeicher: " + (speicher or "aus"))
    print("Strg+C beendet.\n")
    emp = live.LiveEmpfaenger(quelle, lp, meldung=lambda t: print("  " + t))
    stopp = threading.Event()
    try:
        z = emp.lauf(stopp, lambda z: None if z.get("beendet") else print(_live_zeile(z)),
                     takt=args.takt, dauer=args.dauer)
    except KeyboardInterrupt:
        stopp.set()
        print("\nAbgebrochen.")
        z = emp.zustand()
    if z.get("fehler"):
        print(f"\nFehler der Quelle: {z['fehler']}")
    print(f"\nLaufzeit {z['laufzeit_s']:.1f} s, Rechenlast "
          f"{100 * emp.rechenzeit / max(z['laufzeit_s'], 1e-9):.0f} % eines Kerns, "
          f"verworfen {z['verworfen_s']:.1f} s")
    zz = z["zusammenfassung"]
    if not zz:
        print("Keine Position bestimmt. " + (z["hinweis"] or ""))
        return
    st = zz["streuung_m"]
    print(f"Erste Position nach {z['erste_position_s']:.1f} s, {len(emp.loesungen)} Lösungen")
    print(f"Position (Mittel der letzten {zz['epochen']} Lösungen): {zz['breite']:.6f}° "
          f"{zz['laenge']:.6f}° Höhe {zz['hoehe']:.1f} m  Locator {zz['locator']}")
    print(f"  Streuung Ost {st['ost']:.1f} m, Nord {st['nord']:.1f} m, Höhe {st['oben']:.1f} m, "
          f"PDOP {zz['dop']['pdop']:.1f}, Zeit {zz['utc']}")
    for p in zz.get("pruefung", []):
        print(f"  {'✓' if p['ok'] else '✗'} {p['text']}")
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump(po.ergebnis_dict(list(emp.loesungen), zz, args.datei or "HackRF live",
                                       list(emp.meldungen)), fh, indent=2, ensure_ascii=False)
        print(f"Ergebnis gespeichert: {args.json}")


# --------------------------------------------------------------------------- waechter

def _startzeit(text: Optional[str]) -> Optional[float]:
    if not text:
        return None
    try:
        return float(text)
    except ValueError:
        pass
    for muster in ("%Y-%m-%d %H:%M:%S", "%Y-%m-%dT%H:%M:%S", "%Y-%m-%d %H:%M"):
        try:
            return time.mktime(time.strptime(text, muster))
        except ValueError:
            continue
    sys.exit(f"Startzeit nicht lesbar: {text!r} (z. B. '2026-12-09 18:25:33')")


def cmd_waechter(args):
    from . import live
    from .waechter import STUFEN
    _pruefe_datei(args.datei)
    quelle = live.DateiQuelle(args.datei, args.fs, args.format, tempo=args.tempo,
                              dauer=args.dauer, referenzzeit=_startzeit(args.startzeit))
    lp = live.LiveParameter(fs=args.fs, referenz=args.referenz or None, speicher=args.speicher,
                            warte_auf_suche=args.tempo <= 0)
    print(f"Wächter prüft {args.datei} – Bezugsort {args.referenz or '–'}, Zeitprüfung "
          + ("mit Startzeit " + time.strftime("%Y-%m-%d %H:%M:%S",
                                               time.localtime(quelle.referenzzeit))
             if quelle.zeit_verlaesslich else "aus (Startzeit unbekannt)"))
    emp = live.LiveEmpfaenger(quelle, lp, meldung=lambda t: print("  " + t)
                              if ("Wächter" in t or "verloren" in t or "Erste" in t) else None)
    try:
        z = emp.lauf()
    except KeyboardInterrupt:
        print("\nAbgebrochen.")
        z = emp.zustand()
    w = emp.waechter
    zw = w.zustand()
    print(f"\nGeprüft: {z['laufzeit_s']:.1f} s Signal, {len(emp.loesungen)} Positionen")
    print(f"{'Prüfung':20s} {'jetzt':12s} {'höchste':12s} Befund")
    for p in zw["pruefungen"]:
        if not p["aktiv"]:
            print(f"{p['name']:20s} {'–':12s} {'–':12s} nicht prüfbar")
            continue
        befund = p["max_text"] if p["max_stufe"] else p["text"]
        if p["folge"]:
            befund += " (Folge der Störung)"
        print(f"{p['name']:20s} {STUFEN[p['stufe']]:12s} {STUFEN[p['max_stufe']]:12s} {befund}")
    hoechste = max(p["max_stufe"] for p in zw["pruefungen"])
    print(f"\nErgebnis: {zw['text']}" + ("" if zw["stufe"] == hoechste else
                                         f" (zwischendurch: {STUFEN[hoechste]})"))
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump(zw, fh, indent=2, ensure_ascii=False, default=float)
        print(f"Befund gespeichert: {args.json}")
    if args.grafik or args.zeigen:
        from .plots import waechter as plot_waechter
        plot_waechter(w, args.grafik, args.zeigen)


# --------------------------------------------------------------------------- aufnahme

def cmd_aufnahme(args):
    from . import hackrf
    if os.path.exists(args.ausgabe) and not args.ueberschreiben:
        sys.exit(f"{args.ausgabe} existiert schon (--ueberschreiben zum Ersetzen).")
    par = hackrf.AufnahmeParameter(dauer=args.dauer, fs=args.fs, fc=args.fc, lna=args.lna,
                                   vga=args.vga, verstaerker=args.verstaerker,
                                   antennenspeisung=not args.ohne_antennenspeisung)
    print(f"HackRF-Aufnahme (nur Empfang): {args.dauer:g} s, {args.fs/1e6:g} MS/s, "
          f"{par.bytes/1e6:.0f} MB → {args.ausgabe}")
    try:
        rc = hackrf.nimm_auf(args.ausgabe, par)
    except (FileNotFoundError, ValueError) as e:
        sys.exit(str(e))
    if rc != 0:
        sys.exit(f"hackrf_transfer endete mit Fehler {rc} (HackRF angeschlossen? PortaPack im "
                 f"HackRF-Modus?)")
    n = os.path.getsize(args.ausgabe) // 2
    print(f"\nFertig: {n} Samples = {n / args.fs:.2f} s. Nächster Schritt: "
          f"gpslab info {args.ausgabe}")


# --------------------------------------------------------------------------- main

def _tracking_optionen(p):
    p.add_argument("--acq", metavar="JSON",
                   help="Startwerte aus 'gpslab acq --json'; sonst wird zuerst gesucht")
    p.add_argument("--prn", type=_prn_liste, default=None,
                   help="nur diese PRNs (Standard: alle gefundenen)")
    p.add_argument("--dauer", type=float, default=None, help="verfolgte Dauer [s] (Standard: alles)")
    p.add_argument("--koh-ms", type=int, default=10, choices=[1, 2, 4, 5, 10, 20],
                   help="kohärente Integration im PLL-Betrieb [ms] (Standard 10)")
    p.add_argument("--bn-pll", type=float, default=8.0, help="PLL-Bandbreite [Hz] (Standard 8)")
    p.add_argument("--bn-fll", type=float, default=1.0,
                   help="FLL-Stützung im PLL-Betrieb [Hz] (Standard 1, 0 = aus)")
    p.add_argument("--bn-dll", type=float, default=0.5, help="DLL-Bandbreite [Hz] (Standard 0,5)")
    p.add_argument("--korrelatorabstand", type=float, default=1.0,
                   help="Abstand Early–Late [Chips] (Standard 1)")
    p.add_argument("--prozesse", type=int, default=0,
                   help="parallele Prozesse (Standard: ein Kern je Kanal)")
    # nur für die eingebaute Acquisition (ohne --acq)
    p.add_argument("--ms", type=int, default=20, help="Acquisition: ms (Standard 20)")
    p.add_argument("--skip", type=float, default=100, help="Acquisition: Anfang überspringen [ms]")
    p.add_argument("--doppler", type=_zahl, default=10000, help="Acquisition: Suchbereich ± [Hz]")
    p.add_argument("--nachsuche", type=int, default=400, metavar="MS",
                   help="Acquisition: Nachsuche mit MS ms (Standard 400, 0 = aus)")
    p.add_argument("--lang-ms", type=int, default=200, metavar="MS",
                   help="Acquisition: bei weniger als 4 Funden erneut mit MS ms (Standard 200, 0 = aus)")


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="gpslab",
        description="GPS-Lab – GPS-L1-Empfänger in Software (HackRF One, nur Empfang)")
    ap.add_argument("--version", action="version", version=f"gpslab {__version__}")
    sub = ap.add_subparsers(dest="befehl", metavar="BEFEHL")

    p = sub.add_parser("info", help="Pegel, Clipping, DC und Spektrum einer Aufnahme")
    _gemeinsame_eingabe(p)
    p.add_argument("--abschnitt", type=float, default=1.0, help="Abschnittslänge [s] (Standard 1)")
    p.add_argument("--zeilen", type=int, default=20, help="max. Tabellenzeilen (Standard 20)")
    p.add_argument("--plot", action="store_true", help="Spektrum/Pegelverlauf anzeigen")
    p.add_argument("--bild", metavar="PNG", help="Grafik als Datei speichern")
    p.set_defaults(func=cmd_info)

    p = sub.add_parser("aufnahme", help="mit dem HackRF aufnehmen (nur Empfang, hackrf_transfer -r)")
    p.add_argument("ausgabe", help="Zieldatei (int8, wie hackrf_transfer)")
    p.add_argument("--dauer", type=float, default=60.0, help="Dauer [s] (Standard 60)")
    p.add_argument("--fs", type=_zahl, default=4e6, help="Abtastrate [Hz] (Standard 4e6)")
    p.add_argument("--fc", type=_zahl, default=F_L1, help="Mittenfrequenz [Hz] (Standard L1)")
    p.add_argument("--lna", type=int, default=32, help="LNA-Verstärkung 0–40 dB, 8-dB-Schritte (Standard 32)")
    p.add_argument("--vga", type=int, default=30, help="VGA-Verstärkung 0–62 dB, 2-dB-Schritte (Standard 30)")
    p.add_argument("--verstaerker", action="store_true", help="HF-Vorverstärker einschalten (+14 dB)")
    p.add_argument("--ohne-antennenspeisung", action="store_true",
                   help="Bias-Tee (3,3 V für aktive Antenne) ausschalten")
    p.add_argument("--ueberschreiben", action="store_true", help="vorhandene Datei ersetzen")
    p.set_defaults(func=cmd_aufnahme)

    p = sub.add_parser("live", help="Stufe 5: Live-Betrieb mit dem HackRF (oder Wiedergabe)")
    p.add_argument("--datei", help="statt HackRF eine Aufnahme wiedergeben")
    p.add_argument("--tempo", type=float, default=1.0,
                   help="Wiedergabe: 1 = Echtzeit, 0 = so schnell wie möglich (Standard 1)")
    p.add_argument("--format", default="int8", help="Sampleformat der Datei (Standard int8)")
    p.add_argument("--fs", type=_zahl, default=4e6, help="Abtastrate [Hz] (Standard 4e6)")
    p.add_argument("--fc", type=_zahl, default=F_L1, help="Mittenfrequenz [Hz] (Standard L1)")
    p.add_argument("--lna", type=int, default=32, help="LNA-Verstärkung (Standard 32)")
    p.add_argument("--vga", type=int, default=30, help="VGA-Verstärkung (Standard 30)")
    p.add_argument("--verstaerker", action="store_true", help="HF-Vorverstärker einschalten")
    p.add_argument("--ohne-antennenspeisung", action="store_true", help="Bias-Tee ausschalten")
    p.add_argument("--mitschnitt", metavar="BIN", help="Rohdaten nebenbei in eine Datei schreiben")
    p.add_argument("--dauer", type=float, default=None, help="nach so vielen Sekunden beenden")
    p.add_argument("--intervall", type=float, default=1.0, help="Position alle … s (Standard 1)")
    p.add_argument("--maske", type=float, default=5.0, help="Elevationsmaske [°] (Standard 5)")
    p.add_argument("--ohne-iono", action="store_true", help="ohne Ionosphärenkorrektur")
    p.add_argument("--ohne-tropo", action="store_true", help="ohne Troposphärenkorrektur")
    p.add_argument("--referenz", default="JO31jf", help="Locator für die Prüfung ('' = keine)")
    p.add_argument("--speicher", metavar="JSON",
                   help="Ephemeriden-Zwischenspeicher (Standard: Cache-Ordner; bei Wiedergabe aus)")
    p.add_argument("--ohne-speicher", action="store_true", help="Zwischenspeicher nicht verwenden")
    p.add_argument("--takt", type=float, default=1.0, help="Statuszeile alle … s (Standard 1)")
    p.add_argument("--json", metavar="DATEI", help="Lösungen am Ende als JSON speichern")
    p.add_argument("--ohne-waechter", action="store_true",
                   help="Störungs- und Spoofing-Wächter ausschalten")
    p.set_defaults(func=cmd_live)

    p = sub.add_parser("waechter", help="Stufe 6: Aufnahme auf Störung und Spoofing prüfen")
    p.add_argument("datei", help="IQ-Datei")
    p.add_argument("--fs", type=_zahl, default=4e6, help="Abtastrate [Hz] (Standard 4e6)")
    p.add_argument("--format", default="int8", help="Sampleformat (Standard int8)")
    p.add_argument("--tempo", type=float, default=0.0,
                   help="0 = so schnell wie möglich (Standard), 1 = Echtzeit")
    p.add_argument("--dauer", type=float, default=None, help="nur die ersten … s")
    p.add_argument("--referenz", default="JO31jf",
                   help="Bezugsort als Locator ('' = Abstand nicht prüfen)")
    p.add_argument("--startzeit", metavar="ZEIT",
                   help="Rechneruhr beim ersten Sample: 'JJJJ-MM-TT HH:MM:SS' (Ortszeit) oder "
                        "Unix-Sekunden; sonst aus dem Dateinamen (gps_live_…), sonst keine "
                        "Zeitprüfung")
    p.add_argument("--speicher", metavar="JSON",
                   help="Ephemeriden-Zwischenspeicher zum Vergleich (Standard: keiner)")
    p.add_argument("--grafik", metavar="PNG", help="Verlauf als Bild speichern")
    p.add_argument("--zeigen", action="store_true", help="Verlauf im Fenster anzeigen")
    p.add_argument("--json", metavar="DATEI", help="Befund als JSON speichern")
    p.set_defaults(func=cmd_waechter)

    p = sub.add_parser("synth", help="synthetische GPS-Aufnahme erzeugen (nur als Datei)")
    p.add_argument("ausgabe", help="Ausgabedatei (dazu wird AUSGABE.json mit Sollwerten geschrieben)")
    p.add_argument("--dauer", type=float, default=1.0, help="Dauer [s] (Standard 1)")
    p.add_argument("--fs", type=_zahl, default=4e6, help="Abtastrate [Hz] (Standard 4e6)")
    p.add_argument("--format", default="int8", help="Sampleformat (Standard int8)")
    p.add_argument("--ppm", type=float, default=0.5,
                   help="Quarzversatz des Empfängers [ppm] (Standard 0,5 wie TCXO)")
    p.add_argument("--pegel", type=float, default=-31.5, help="Pegel [dBFS] (Standard −31,5)")
    p.add_argument("--dc", type=float, default=0.0, help="DC-Offset [LSB] (Standard 0)")
    p.add_argument("--seed", type=int, default=None, help="Zufallsstartwert (reproduzierbar)")
    p.add_argument("--sat", type=_parse_sat, action="append",
                   help="Satellit PRN[:DOPPLER[:CODEPHASE[:CN0]]], mehrfach möglich; "
                        "ohne Angabe zufällige Konstellation")
    p.add_argument("--anzahl", type=int, default=8, help="Anzahl zufälliger Satelliten (Standard 8)")
    p.add_argument("--cn0-min", type=float, default=38.0, help="min. C/N0 zufällig [dB-Hz]")
    p.add_argument("--cn0-max", type=float, default=50.0, help="max. C/N0 zufällig [dB-Hz]")
    p.add_argument("--tow", type=float, default=300628.0,
                   help="Sendezeit am Dateianfang [s der GPS-Woche] (Standard 300628: "
                        "Subframe 1 beginnt nach 2 s)")
    p.add_argument("--woche", type=int, default=2448, help="GPS-Woche (Standard 2448)")
    p.add_argument("--zufallsbits", action="store_true",
                   help="Zufallsbits statt Navigationsnachricht")
    p.add_argument("--ort", metavar="LOCATOR",
                   help="bahnkonsistentes Signal für einen Empfänger an diesem Locator "
                        "(Beispiel-Ephemeriden; --anzahl = höchstens so viele Satelliten)")
    p.add_argument("--stoerer", type=_parse_stoerer, action="append", metavar="ART:JS[:F[:A[:E]]]",
                   help="Störer: cw oder rauschen, J/S [dB], Frequenz, Beginn, Ende [s]; "
                        "z. B. cw:25:200k:10 – mehrfach möglich")
    p.add_argument("--spoofer", type=_parse_spoofer, metavar="LOC[:START[:CN0[:DT]]]",
                   help="Spoofer, der Position LOC (und Zeitversatz DT s) vortäuscht; "
                        "nur mit --ort. Nur als Datei – niemals aussenden!")
    p.set_defaults(func=cmd_synth)

    p = sub.add_parser("acq", help="Stufe 1: Satellitensuche (Acquisition)")
    _gemeinsame_eingabe(p)
    p.add_argument("--ms", type=int, default=20,
                   help="Anzahl 1-ms-Blöcke, nichtkohärent summiert (Standard 20)")
    p.add_argument("--skip", type=float, default=100,
                   help="Am Anfang überspringen [ms] – Einschwingen (Standard 100)")
    p.add_argument("--doppler", type=_zahl, default=10000,
                   help="Doppler-Suchbereich ± [Hz] (Standard 10k für TCXO; ohne TCXO 40k)")
    p.add_argument("--step", type=_zahl, default=250, help="Doppler-Schrittweite [Hz] (Standard 250)")
    p.add_argument("--mitte", type=_zahl, default=0.0, help="Mitte des Suchbereichs [Hz] (Standard 0)")
    p.add_argument("--schwelle", type=float, default=2.0,
                   help="Mindestverhältnis Peak/Nebenpeak (Standard 2,0)")
    p.add_argument("--signifikanz", type=float, default=10.0,
                   help="Mindest-Signifikanz (Peak über Rauschen in σ), alternativ zur Schwelle "
                        "(Standard 10)")
    p.add_argument("--max-sat-doppler", type=_zahl, default=6000,
                   help="Plausibilitätsgrenze Sat-Doppler ± [Hz] (Standard 6000)")
    p.add_argument("--max-ppm", type=float, default=5.0,
                   help="Plausibilitätsgrenze Quarzversatz [ppm] (Standard 5 für TCXO)")
    p.add_argument("--prn", type=_prn_liste, default=list(range(1, 33)),
                   help="PRN-Auswahl, z. B. 1-32 oder 3,7,12 (Standard alle)")
    p.add_argument("--nachsuche", type=int, metavar="MS", default=0,
                   help="zweiter Durchgang für nicht gefundene PRNs mit MS ms im schmalen "
                        "Fenster um den Versatz (z. B. 80)")
    p.add_argument("--ohne-code-doppler", action="store_true",
                   help="Code-Doppler-Korrektur abschalten (zum Vergleich)")
    p.add_argument("--json", metavar="DATEI", help="Ergebnis als JSON speichern (Übergabe ans Tracking)")
    p.add_argument("--plot", action="store_true", help="Grafiken anzeigen")
    p.add_argument("--bild", metavar="PNG", help="Grafik als Datei speichern")
    p.add_argument("--flaeche", type=int, metavar="PRN",
                   help="PRN für die Korrelationsfläche (Standard: stärkster)")
    p.add_argument("--ohne-soll", action="store_true",
                   help="keinen Sollwert-Vergleich mit DATEI.json ausgeben")
    p.set_defaults(func=cmd_acq)

    p = sub.add_parser("track", help="Stufe 2: Satelliten verfolgen (Tracking)")
    _gemeinsame_eingabe(p)
    _tracking_optionen(p)
    p.add_argument("--npz", metavar="DATEI", help="Spuren speichern (Übergabe an Stufe 3)")
    p.add_argument("--plot", action="store_true", help="Grafiken anzeigen")
    p.add_argument("--bild", metavar="PNG", help="Grafik als Datei speichern")
    p.add_argument("--kanal", type=int, metavar="PRN", help="Detailansicht eines Kanals")
    p.set_defaults(func=cmd_track)

    p = sub.add_parser("trackplot", help="gespeicherte Tracking-Spuren anzeigen")
    p.add_argument("spur", help=".npz-Datei von 'gpslab track --npz'")
    p.add_argument("--kanal", type=int, metavar="PRN", help="Detailansicht eines Kanals")
    p.add_argument("--plot", action="store_true", help="Grafiken anzeigen (Standard ohne --bild)")
    p.add_argument("--bild", metavar="PNG", help="Grafik als Datei speichern")
    p.set_defaults(func=cmd_trackplot)

    p = sub.add_parser("nav", help="Stufe 3: Navigationsnachricht dekodieren")
    _gemeinsame_eingabe(p)
    p.add_argument("--spur", metavar="NPZ",
                   help="gespeicherte Spuren aus 'gpslab track --npz' (sonst wird verfolgt)")
    _tracking_optionen(p)
    p.add_argument("--json", metavar="DATEI", help="Ergebnis als JSON speichern (Übergabe an Stufe 4)")
    p.add_argument("--plot", action="store_true", help="Bitstrom anzeigen")
    p.add_argument("--bild", metavar="PNG", help="Grafik als Datei speichern")
    p.add_argument("--ohne-soll", action="store_true",
                   help="keinen Vergleich mit DATEI.json (synthetische Sollwerte)")
    p.set_defaults(func=cmd_nav)

    p = sub.add_parser("pos", help="Stufe 4: Position bestimmen")
    _gemeinsame_eingabe(p)
    p.add_argument("--spur", metavar="NPZ",
                   help="gespeicherte Spuren aus 'gpslab track --npz' (sonst wird verfolgt)")
    _tracking_optionen(p)
    p.add_argument("--intervall", type=float, default=1.0, help="Abstand der Epochen [s] (Standard 1)")
    p.add_argument("--maske", type=float, default=5.0, help="Elevationsmaske [°] (Standard 5)")
    p.add_argument("--ohne-iono", action="store_true", help="ohne Ionosphärenkorrektur")
    p.add_argument("--ohne-tropo", action="store_true", help="ohne Troposphärenkorrektur")
    p.add_argument("--referenz", default="JO31jf",
                   help="Locator für die Plausibilitätsprüfung (Standard JO31jf, '' = keine)")
    p.add_argument("--json", metavar="DATEI", help="Ergebnis als JSON speichern")
    p.add_argument("--plot", action="store_true", help="Grafiken anzeigen")
    p.add_argument("--bild", metavar="PNG", help="Grafik als Datei speichern")
    p.set_defaults(func=cmd_pos)
    return ap


def main(argv=None):
    ap = build_parser()
    args = ap.parse_args(argv)
    if not getattr(args, "befehl", None):
        ap.print_help()
        return 1
    args.func(args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
