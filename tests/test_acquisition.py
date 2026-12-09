"""Tests der Acquisition (Stufe 1) mit synthetischen Signalen."""

import numpy as np
import pytest

from gpslab.acquisition import AcqParameter, acquire, nachsuche
from gpslab.konstanten import CODE_LEN, F_L1
from gpslab.signalgen import SatSignal, Szenario, erzeuge, quantisiere_int8, zufalls_szenario

FS = 4e6
N = 4000


def _signal(sz, ms):
    x = quantisiere_int8(erzeuge(sz, N * ms))
    return x - x.mean()


def _dcp(a, b):
    """Kleinste Differenz zweier Codephasen (zyklisch)."""
    return (a - b + CODE_LEN / 2) % CODE_LEN - CODE_LEN / 2


@pytest.mark.parametrize("ppm", [0.0, 1.5, -2.0])
def test_findet_alle_satelliten_mit_tcxo(ppm):
    sz = zufalls_szenario(8, ppm=ppm, seed=11, cn0_bereich=(40, 50))
    erg = acquire(_signal(sz, 20), AcqParameter())
    gef = {k.prn for k in erg.gefunden()}
    soll = {s.prn for s in sz.sats}
    assert gef == soll
    for s in sz.sats:
        k = erg.kanal(s.prn)
        assert abs(k.doppler - sz.gemessener_doppler(s)) < 125      # halbe Schrittweite
        assert abs(_dcp(k.code_phase_chips, s.code_phase)) < 0.25
    assert erg.versatz_sicher
    # Median der Satelliten-Doppler: Versatz auf ±2,5 kHz genau
    assert abs(erg.versatz_hz - sz.versatz_hz()) < 2500


def test_breiter_suchbereich_ohne_tcxo():
    """Ohne TCXO (±20 ppm ≈ ±31,5 kHz) mit ±40 kHz Suchbereich."""
    sz = zufalls_szenario(6, ppm=-18.0, seed=4, cn0_bereich=(42, 48))
    erg = acquire(_signal(sz, 20), AcqParameter(doppler_max=40000, max_ppm=25))
    assert {k.prn for k in erg.gefunden()} == {s.prn for s in sz.sats}
    assert erg.versatz_ppm == pytest.approx(-18.0, abs=1.5)
    assert not erg.hinweise


def test_nur_rauschen_keine_fehlalarme():
    sz = Szenario(fs=FS, seed=3, sats=[])
    for seed in range(3):
        sz.seed = seed
        erg = acquire(_signal(sz, 20), AcqParameter())
        assert erg.gefunden() == []
        assert erg.versatz_hz is None


def test_cn0_schaetzung():
    sz = Szenario(fs=FS, seed=8, sats=[SatSignal(prn=12, doppler=2000, code_phase=100.3, cn0=45)])
    erg = acquire(_signal(sz, 20), AcqParameter(prns=[12]))
    assert erg.kanal(12).cn0_dbhz == pytest.approx(45, abs=2.5)


def test_code_doppler_korrektur_bei_langer_integration():
    """Großer Versatz + 100 ms: ohne Korrektur verschmiert der Peak um ~2 Samples."""
    sz = Szenario(fs=FS, ppm=-20, seed=1, sats=[SatSignal(prn=5, doppler=3000,
                                                          code_phase=300.4, cn0=36)])
    x = _signal(sz, 100)
    mit = acquire(x, AcqParameter(ms=100, doppler_max=40000, prns=[5])).kanal(5)
    ohne = acquire(x, AcqParameter(ms=100, doppler_max=40000, prns=[5],
                                   code_doppler=False)).kanal(5)
    assert mit.ratio > 1.3 * ohne.ratio
    assert abs(_dcp(mit.code_phase_chips, 300.4)) < 0.2


def test_schwaches_signal_nur_mit_nachsuche():
    sats = [SatSignal(prn=p, doppler=d, code_phase=cp, cn0=46)
            for p, d, cp in [(2, -3000, 100), (9, 1200, 400), (17, 3500, 800), (23, -500, 50)]]
    sats.append(SatSignal(prn=30, doppler=2500, code_phase=600.0, cn0=30))
    sz = Szenario(fs=FS, ppm=0.5, seed=21, sats=sats)
    x = _signal(sz, 400)
    erg = acquire(x, AcqParameter())
    assert not erg.kanal(30).ok
    neu = nachsuche(erg, x, 400)
    assert neu == [30]
    k = erg.kanal(30)
    assert k.ok and k.nachsuche
    assert abs(_dcp(k.code_phase_chips, 600.0)) < 0.25
    assert {k.prn for k in erg.gefunden()} == {2, 9, 17, 23, 30}


def test_plausibilitaet_unplausibler_doppler():
    """Ein 'Satellit' weit neben dem gemeinsamen Versatz wird als unplausibel markiert."""
    sats = [SatSignal(prn=p, doppler=d, code_phase=cp, cn0=46)
            for p, d, cp in [(1, -2000, 10), (4, 1000, 200), (8, 2500, 500), (15, -500, 700)]]
    sats.append(SatSignal(prn=20, doppler=9000, code_phase=900, cn0=46))  # unrealistisch
    sz = Szenario(fs=FS, ppm=0, seed=5, sats=sats)
    erg = acquire(_signal(sz, 20), AcqParameter())
    assert erg.kanal(20).gefunden and not erg.kanal(20).plausibel
    assert {k.prn for k in erg.gefunden()} == {1, 4, 8, 15}


def test_hinweis_bei_zu_grossem_ppm():
    sz = zufalls_szenario(5, ppm=-12.0, seed=9, cn0_bereich=(44, 48))
    erg = acquire(_signal(sz, 20), AcqParameter(doppler_max=30000))
    assert any("ppm" in h for h in erg.hinweise)


def test_andere_abtastrate():
    fs = 2.5e6
    sz = Szenario(fs=fs, ppm=1, seed=2, sats=[SatSignal(prn=7, doppler=-1800, code_phase=512.7,
                                                        cn0=46)])
    x = quantisiere_int8(erzeuge(sz, 2500 * 20))
    erg = acquire(x - x.mean(), AcqParameter(fs=fs, prns=[6, 7, 8]))
    k = erg.kanal(7)
    assert k.ok and abs(_dcp(k.code_phase_chips, 512.7)) < 0.4
    assert abs(k.doppler - sz.gemessener_doppler(sz.sats[0])) < 125


def test_json_export():
    sz = zufalls_szenario(4, seed=1, cn0_bereich=(45, 48))
    erg = acquire(_signal(sz, 10), AcqParameter(ms=10))
    d = erg.als_dict()
    assert sorted(d["gefunden"]) == sorted(s.prn for s in sz.sats)
    assert len(d["kanaele"]) == 32
    import json
    json.dumps(d)   # muss serialisierbar sein


@pytest.mark.parametrize("ms,doppler_max", [(20, 40000), (100, 10000)])
def test_signifikanz_keine_fehlalarme_bei_rauschen(ms, doppler_max):
    for seed in (10, 11):
        sz = Szenario(fs=FS, seed=seed, sats=[])
        erg = acquire(_signal(sz, ms), AcqParameter(ms=ms, doppler_max=doppler_max))
        assert erg.gefunden() == []
        assert max(k.signifikanz for k in erg.kanaele) < 9.5


def test_schwacher_satellit_ueber_signifikanz():
    """31 dB-Hz: Peak/Nebenpeak bleibt < 2, aber die Signifikanz reicht bei 400 ms."""
    sz = Szenario(fs=FS, ppm=1, seed=6, sats=[SatSignal(prn=13, doppler=1500, code_phase=940.0,
                                                        cn0=31)])
    erg = acquire(_signal(sz, 400), AcqParameter(ms=400, doppler_max=6000, prns=[13, 14]))
    k = erg.kanal(13)
    assert k.ratio < 2.5 and k.signifikanz > 12 and k.ok
    assert abs(_dcp(k.code_phase_chips, 940.0)) < 0.25
    assert not erg.kanal(14).gefunden


def test_suche_gestuft(tmp_path):
    """Schwache Satelliten: 20 ms reichen nicht, die gestufte Suche nimmt 200 ms."""
    from gpslab.acquisition import AcqParameter, acquire, suche_gestuft
    from gpslab.iq import read_iq
    from gpslab.signalgen import SatSignal, Szenario, erzeuge_datei
    pfad = str(tmp_path / "schwach.bin")
    sz = Szenario(fs=4e6, ppm=0.6, seed=12, sats=[
        SatSignal(prn=p, doppler=d, code_phase=c, cn0=31.0)
        for p, d, c in ((3, 1500, 100), (9, -2200, 400), (17, 800, 900), (25, -300, 222))])
    erzeuge_datei(pfad, sz, 0.55)
    par = AcqParameter(fs=4e6)
    kurz = acquire(read_iq(pfad, "int8", 400000, 80000, remove_dc=True), par)
    assert len(kurz.gefunden()) < 4
    meldungen = []
    erg, _ = suche_gestuft(pfad, "int8", par, nachsuche_ms=0, meldung=meldungen.append)
    assert sorted(k.prn for k in erg.gefunden()) == [3, 9, 17, 25]
    assert erg.parameter.ms == 200 and meldungen
