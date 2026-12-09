"""Tests der Stufe 6A: Störungs- und Spoofing-Wächter.

Alle Stör- und Spoofing-Signale entstehen nur als Datei bzw. im Speicher –
sie werden niemals ausgesendet.
"""

import copy
import math

import numpy as np
import pytest

from gpslab import live
from gpslab import navigation as nv
from gpslab import position as po
from gpslab import waechter as wa
from gpslab.signalgen import SatSignal, Stoerer, Szenario, erzeuge, erzeuge_datei

T_START = 300626.0
WOCHE = 2448


def _gps_unix(tow):
    return nv.GPS_EPOCHE.timestamp() + WOCHE * nv.WOCHE_S + tow - po.SCHALTSEKUNDEN_STANDARD


# ---------------------------------------------------------------- Generator
def test_stoerer_im_generator():
    sz = Szenario(fs=2e6, seed=1, sats=[SatSignal(prn=3, cn0=45, start_s=0.5)],
                  stoerer=[Stoerer("cw", 30.0, 1e5, 0.2, 0.4), Stoerer("rauschen", 10.0, 0, 0.6)])
    x = erzeuge(sz, int(0.8 * sz.fs))
    p = [10 * np.log10(np.mean(np.abs(x[i:i + 200000]) ** 2)) for i in range(0, x.size, 200000)]
    ruhe = p[0]
    assert p[2] - ruhe == pytest.approx(30.0, abs=0.3)      # 0,2–0,4 s: Dauerträger
    assert p[4] - ruhe == pytest.approx(0.0, abs=0.3)       # dazwischen ruhig
    assert p[7] - ruhe == pytest.approx(10.4, abs=0.4)      # ab 0,6 s: Rauschen (+1 Teil Grundrauschen)
    # Spektrum: Linie genau bei 100 kHz
    seg = x[int(0.25 * sz.fs):int(0.25 * sz.fs) + 8192]
    f = np.fft.fftfreq(seg.size, 1 / sz.fs)
    assert f[np.argmax(np.abs(np.fft.fft(seg)))] == pytest.approx(1e5, abs=300)
    with pytest.raises(ValueError):
        erzeuge(Szenario(fs=2e6, stoerer=[Stoerer("puls", 10.0)]), 1000)


# ---------------------------------------------------------------- Einzelprüfungen
def _rauschen(rng, n, sigma=3.4):
    return ((rng.standard_normal(n) + 1j * rng.standard_normal(n)) * sigma / math.sqrt(2)) \
        .astype(np.complex64)


def test_pegel_spektrum_und_halten():
    fs = 2e6
    w = wa.Waechter(fs)
    rng = np.random.default_rng(2)
    n = 4096 * 32
    for t in range(1, 13):
        w.spektrum(float(t), _rauschen(rng, n))
    assert w.pegel_bezug == pytest.approx(10 * math.log10(3.4 ** 2 / 128 ** 2), abs=0.2)
    assert w.p["pegel"].stufe == 0 and w.p["spektrum"].stufe == 0
    # schwacher Dauerträger: Pegel kaum verändert, aber neue Linie
    tt = np.arange(n) / fs
    for t in range(13, 16):
        w.spektrum(float(t), _rauschen(rng, n) + (1.5 * np.exp(2j * np.pi * 250e3 * tt))
                   .astype(np.complex64))
    assert w.p["pegel"].stufe == 0
    assert w.p["spektrum"].stufe == 2 and "+250.0 kHz" in w.p["spektrum"].text
    assert w.ampel()["stoerung"] == 2 and w.ampel()["spoofing"] == 0
    # Rauschstörer +7 dB
    w.spektrum(16.0, _rauschen(rng, n, 3.4 * 10 ** (7 / 20)))
    assert w.p["pegel"].stufe == 2
    # Halten: Stufe sinkt erst nach halte_s ohne Befund
    for t in range(17, 25):
        w.spektrum(float(t), _rauschen(rng, n))
    assert w.p["pegel"].stufe == 2
    for t in range(25, 30):
        w.spektrum(float(t), _rauschen(rng, n))
    assert w.p["pegel"].stufe == 0 and w.p["pegel"].max_stufe == 2
    assert any("wieder unauffällig" in e for e in w.ereignisse)


def test_cn0_pruefungen_und_folgen():
    w = wa.Waechter(2e6)
    werte = {3: 33.0, 8: 36.0, 14: 41.0, 22: 30.0}
    for t in range(0, 40):
        w.kanaele(float(t), werte)
    assert w.p["cn0_abfall"].stufe == 0 and w.p["cn0_muster"].stufe == 0
    # alle gleichzeitig 9 dB schwächer
    for t in range(40, 45):
        w.kanaele(float(t), {p: c - 9.0 for p, c in werte.items()})
    assert w.p["cn0_abfall"].stufe == 2 and "Abschattung" in w.p["cn0_abfall"].text
    # drei Verluste in kurzer Zeit
    for i, prn in enumerate((3, 8, 14)):
        w.verlust(45.0 + i, prn)
    assert w.p["verluste"].stufe == 1
    # Folge: Positionssprung nach Beginn der Störung zählt nicht als Spoofing
    w._setze(50.0, "sprung", 2, "Position um 900 m versprungen")
    a = w.ampel()
    assert a["spoofing"] == 0 and a["folgen"] == ["sprung"] and "verfälscht" in a["text"]
    # Spoofing-Muster: alle stark und gleich
    w2 = wa.Waechter(2e6)
    for t in range(0, 5):
        w2.kanaele(float(t), {p: 47.0 + 0.1 * (p % 3) for p in (1, 4, 9, 17, 23)})
    assert w2.p["cn0_muster"].stufe == 1 and "fast gleich" in w2.p["cn0_muster"].text
    assert w2.ampel()["text"].startswith("Täuschung")
    w3 = wa.Waechter(2e6)
    w3.kanaele(0.0, {1: 58.0, 4: 40.0, 9: 35.0, 17: 44.0})
    assert "unnatürlich stark" in w3.p["cn0_muster"].text


class _L:
    """Minimale Lösung für die Positions-, Uhr- und Zeitprüfung."""

    def __init__(self, ecef, uhr_m, t_gps):
        self.ecef, self.uhr_m, self.t_gps = np.asarray(ecef, float), uhr_m, t_gps


def test_position_uhr_zeit():
    f = po.maidenhead_feld("JO31jf")
    bezug = po.lla_zu_ecef(f["lat"], f["lon"], 0.0)
    w = wa.Waechter(2e6, bezug_ecef=bezug)
    hier = po.lla_zu_ecef(f["lat"] + 0.005, f["lon"], 80.0)
    rng = np.random.default_rng(1)
    for t in range(30):
        w.loesung(float(t), _L(hier + rng.normal(0, 15, 3), 1000.0 + 105.0 * t, T_START + t),
                  gps_erwartet=T_START + t + 0.4)
    for k in ("position", "sprung", "uhr", "zeit"):
        assert w.p[k].stufe == 0, (k, w.p[k].text)
    assert w.p["position"].text.startswith("0.6 km")
    # Spoofer übernimmt: Position 2 km weiter, Uhr springt um 20 µs, Zeit +40 s
    weg = po.lla_zu_ecef(f["lat"] + 0.02, f["lon"] + 0.01, 80.0)
    for t in range(30, 34):
        w.loesung(float(t), _L(weg, 1000.0 + 105.0 * t + 6000.0, T_START + t + 40.0),
                  gps_erwartet=T_START + t)
    assert w.p["sprung"].stufe == 2 and "versprungen" in w.p["sprung"].text
    assert w.p["uhr"].stufe == 1 and "20.0 µs" in w.p["uhr"].text
    assert w.p["zeit"].stufe == 2 and "+40.0 s" in w.p["zeit"].text
    assert w.p["position"].stufe == 0                      # 2 km: noch im Bezugsgebiet
    w._setze(40.0, "position", 0, "")
    w.loesung(40.0, _L(po.lla_zu_ecef(52.52, 13.40, 40.0), 0.0, T_START + 40))
    assert w.p["position"].stufe == 2                      # Berlin statt Düsseldorf
    # Wochenwechsel im Zeitvergleich
    w2 = wa.Waechter(2e6)
    w2.loesung(0.0, _L(hier, 0.0, 1.0), gps_erwartet=604799.0)
    assert w2.p["zeit"].stufe == 0 and "+2.0 s" in w2.p["zeit"].text


def test_bahndaten():
    w = wa.Waechter(2e6)
    eph = nv.beispiel_ephemeride(7, nv.toe_fuer(T_START), WOCHE)
    w.ephemeride(1.0, 7, eph, copy.deepcopy(eph))
    assert w.p["bahndaten"].stufe == 0 and "passt" in w.p["bahndaten"].text
    falsch = copy.deepcopy(eph)
    falsch["m0"] += 1e-4                                   # ≈ 2,7 km entlang der Bahn
    w.ephemeride(2.0, 7, falsch, eph)
    assert w.p["bahndaten"].stufe == 1 and "weicht" in w.p["bahndaten"].text
    unmoeglich = copy.deepcopy(eph)
    unmoeglich["sqrt_a"] *= 1.05
    w.ephemeride(3.0, 7, unmoeglich)
    assert w.p["bahndaten"].stufe == 2 and "unmöglich" in w.p["bahndaten"].text


def test_spitzenauftrag():
    fs = 2e6
    echt = SatSignal(prn=12, doppler=1500.0, code_phase=200.0, cn0=42.0)
    falsch = SatSignal(prn=12, doppler=1500.0, code_phase=650.0, cn0=46.0)
    andere = SatSignal(prn=5, doppler=-800.0, code_phase=900.0, cn0=44.0)
    n = int(0.05 * fs)
    for sats, erwartet in (([echt, andere], False), ([echt, andere, falsch], True)):
        iq = erzeuge(Szenario(fs=fs, seed=3, sats=sats), n)
        kan = [(12, 1500.0, 200.0 * fs / 1.023e6), (5, -800.0, 900.0 * fs / 1.023e6)]
        erg = {e["prn"]: e for e in wa.spitzenauftrag(iq, 0, fs, kan, 40)["ergebnis"]}
        assert erg[5]["z2"] < 7.0
        if not erwartet:
            assert erg[12]["z2"] < 7.0 and erg[12]["verfolgt_staerkste"]
        else:
            e = erg[12]
            assert e["z2"] > 20 and not e["verfolgt_staerkste"]   # verfolgt wird das schwächere
            assert abs(abs(e["versatz_chips"]) - 450.0) < 2.0
            assert 2.0 < e["abstand_db"] < 6.0


def test_zeit_aus_dateiname():
    import time
    t = wa.zeit_aus_dateiname("/x/gps_live_20261209_182533.bin")
    assert time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(t)) == "2026-12-09 18:25:33"
    assert wa.zeit_aus_dateiname("/x/aufnahme.bin") is None


# ---------------------------------------------------------------- Live mit Szenarien
def _speicher(pfad, sz):
    sp = live.Ephemeridenspeicher(pfad)
    for s in sz.sats:
        e = nv.beispiel_ephemeride(s.prn, nv.toe_fuer(T_START), WOCHE)
        e["woche"] = WOCHE
        sp.merke(s.prn, e)
    return pfad


def _lauf(pfad, sz, eph, verlauf=None):
    q = live.DateiQuelle(pfad, sz.fs, tempo=0, referenzzeit=_gps_unix(T_START))
    meld = []
    e = live.LiveEmpfaenger(q, live.LiveParameter(fs=sz.fs, speicher=eph, warte_auf_suche=True),
                            meldung=meld.append)
    rm = None
    if verlauf is not None:
        rm = lambda z: verlauf.append((z["laufzeit_s"], z["waechter"]["stufe"]))
    z = e.lauf(rueckmeldung=rm, takt=0.0)
    return e, z["waechter"], "\n".join(meld)


@pytest.fixture(scope="module")
def ordner(tmp_path_factory):
    return tmp_path_factory.mktemp("waechter")


def test_live_dauertraeger(ordner):
    """Erst 12 s ungestört (kein Fehlalarm), dann Dauerträger: Störung, kein Spoofing-Verdacht."""
    sz, _ = wa.beispiel_szenario("JO31jf", 18.0, max_sats=5,
                                 stoerer=[Stoerer("cw", 25.0, 213e3, 12.0)])
    pfad = str(ordner / "cw.bin")
    erzeuge_datei(pfad, sz, 18.0)
    verlauf = []
    e, w, text = _lauf(pfad, sz, _speicher(str(ordner / "cw.json"), sz), verlauf)
    vorher = [s for t, s in verlauf if t < 12.0]
    assert vorher and max(vorher) == 0, text
    p = {x["schluessel"]: x for x in w["pruefungen"]}
    assert p["pegel"]["max_stufe"] == 2 and p["spektrum"]["max_stufe"] == 2, text
    assert "+212.9 kHz" in p["spektrum"]["max_text"]
    assert p["zeit"]["stufe"] == 0
    assert w["stoerung"] == 2 and w["spoofing"] == 0 and w["text"].startswith("Störung"), w
    assert "Wächter Alarm: Spektrum" in text


def test_live_spoofer_von_anfang(ordner):
    """Spoofer (stärker, 60 km entfernt, Zeit +60 s) wird gefunden statt der echten Signale."""
    sz, _ = wa.beispiel_szenario("JO31jf", 16.0, max_sats=5,
                                 spoofer={"ort": "JO31nr", "cn0": 48.0, "zeitversatz_s": 60.0})
    pfad = str(ordner / "spoof.bin")
    erzeuge_datei(pfad, sz, 16.0)
    e, w, text = _lauf(pfad, sz, _speicher(str(ordner / "spoof.json"), sz))
    p = {x["schluessel"]: x for x in w["pruefungen"]}
    assert e.erste_position_s is not None and e.erste_position_s < 9.0, text
    assert p["position"]["stufe"] == 2 and "km vom Bezugsort" in p["position"]["text"]
    assert p["zeit"]["stufe"] == 2 and "+60.0 s" in p["zeit"]["text"]
    assert p["cn0_muster"]["max_stufe"] == 1
    assert p["spitzen"]["stufe"] >= 1 and p["spitzen"]["aktiv"], text
    assert p["pegel"]["stufe"] == 0
    assert w["spoofing"] == 2 and w["stoerung"] == 0 and w["text"].startswith("Täuschung")


def test_live_spoofer_spaeter(ordner):
    """Spoofer erscheint nach 8 s neben den verfolgten echten Signalen: doppelte Spitzen."""
    sz, _ = wa.beispiel_szenario("JO31jf", 16.0, max_sats=5,
                                 spoofer={"ort": "JO31nr", "cn0": 48.0, "start_s": 8.0})
    pfad = str(ordner / "spaet.bin")
    erzeuge_datei(pfad, sz, 16.0)
    e, w, text = _lauf(pfad, sz, _speicher(str(ordner / "spaet.json"), sz))
    p = {x["schluessel"]: x for x in w["pruefungen"]}
    assert p["spitzen"]["stufe"] == 2, text
    assert "verfolgt wird die schwächere" in p["spitzen"]["text"]
    assert p["position"]["stufe"] == 0                     # echte Signale werden noch verfolgt
    assert w["spoofing"] == 2 and w["stoerung"] == 0
