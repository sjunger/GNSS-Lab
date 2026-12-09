"""Tests des Trackings (Stufe 2) mit synthetischen Signalen."""

import numpy as np
import pytest

from gpslab.signalgen import Generator, SatSignal, Szenario, erzeuge_datei
from gpslab.tracking import (MODUS_PLL, KanalStart, TrackParameter, bitgrenze_aus_wechseln,
                             lade, speichere, verfolge, verfolge_alle)

FS = 4e6


def _datei(tmp_path, sats, dauer=4.0, ppm=1.5, seed=4):
    sz = Szenario(fs=FS, ppm=ppm, seed=seed, sats=sats)
    pfad = str(tmp_path / "t.bin")
    n = erzeuge_datei(pfad, sz, dauer, meta=False)
    return pfad, Generator(sz, n)


def _start(g, i, df=0.0, dchips=0.0):
    """Startwerte wie aus der Acquisition, mit absichtlichem Fehler."""
    s = g.sz.sats[i]
    return KanalStart(prn=s.prn, doppler=float(g.soll_doppler(i, 0)) + df,
                      code_start_sample=(s.code_phase + dchips) * FS / 1.023e6)


def _bits_aus_spur(sp, ab_s):
    """20-ms-Summen ab der Bitgrenze -> Bitfolge (±1) und Startindizes."""
    ip = sp.daten["ip"]
    k = np.arange(len(ip))
    i0 = np.nonzero((sp.t >= ab_s) & ((k - sp.bitgrenze) % 20 == 0))[0][0]
    nb = (len(ip) - i0) // 20
    bits = np.sign(ip[i0:i0 + nb * 20].reshape(nb, 20).sum(axis=1))
    return bits, i0 + 20 * np.arange(nb)


@pytest.mark.parametrize("cn0", [45, 35, 31])
def test_verfolgt_code_traeger_bits(tmp_path, cn0):
    pfad, g = _datei(tmp_path, [SatSignal(prn=7, doppler=2100, doppler_rate=0.8, code_phase=300.0,
                                          cn0=cn0, bit_offset_ms=7)])
    sp = verfolge(pfad, _start(g, 0, df=60, dchips=0.2), TrackParameter())
    d = sp.daten
    assert sp.status == "verfolgt"
    assert sp.bitgrenze == 13                       # 20 − 7 ms
    m = sp.t > 2.5
    # Codephase: Chip 0 trifft am gemeldeten Sample ein
    chips = g.soll_chips(0, d["sample"][m])
    fehler = (chips + 511.5) % 1023 - 511.5
    assert abs(fehler.mean()) < 0.03 and fehler.std() < 0.03
    # Trägerfrequenz folgt Doppler inkl. Doppler-Rate
    df = d["f_traeger"][m] - g.soll_doppler(0, d["sample"][m])
    assert abs(df.mean()) < 0.5 and df.std() < 3
    # Navigationsbits fehlerfrei (bis auf das 180°-Vorzeichen des Costas-Loops)
    bits, idx = _bits_aus_spur(sp, 2.5)
    soll = g.soll_bit(0, d["sample"][idx] + 2000)
    treffer = np.mean(bits == soll)
    assert max(treffer, 1 - treffer) == 1.0
    z = sp.zusammenfassung()
    assert z["cn0_mittel_dbhz"] == pytest.approx(cn0, abs=1.5)
    assert z["lock_anteil"] > (0.9 if cn0 >= 35 else 0.7)
    assert z["doppler_rate_hz_s"] == pytest.approx(0.8, abs=1.0 if cn0 < 40 else 0.2)


def test_ohne_signal_verloren(tmp_path):
    pfad, g = _datei(tmp_path, [SatSignal(prn=7, doppler=0, code_phase=100, cn0=45)], dauer=4.0)
    # Falscher Satellit: PRN 8 ist nicht im Signal
    sp = verfolge(pfad, KanalStart(prn=8, doppler=g.soll_doppler(0, 0), code_start_sample=391.0),
                  TrackParameter())
    assert sp.status.startswith("verloren")


def test_bitgrenze_histogramm():
    h = np.full(20, 3.0)
    h[11] = 40
    assert bitgrenze_aus_wechseln(h) == 11
    assert bitgrenze_aus_wechseln(np.full(20, 5.0)) is None


def test_ungueltige_kohaerenzzeit(tmp_path):
    pfad, g = _datei(tmp_path, [SatSignal(prn=1, cn0=45)], dauer=0.1)
    with pytest.raises(ValueError):
        verfolge(pfad, _start(g, 0), TrackParameter(koh_ms=3))


def test_mehrere_kanaele_parallel_und_speichern(tmp_path):
    sats = [SatSignal(prn=3, doppler=-1500, code_phase=50.5, cn0=42, bit_offset_ms=0),
            SatSignal(prn=19, doppler=3200, code_phase=800.25, cn0=38, bit_offset_ms=11)]
    pfad, g = _datei(tmp_path, sats, dauer=2.5)
    starts = [_start(g, 0, df=-40), _start(g, 1, dchips=-0.15)]
    spuren = verfolge_alle(pfad, starts, TrackParameter(), prozesse=2)
    assert [sp.prn for sp in spuren] == [3, 19]
    assert spuren[0].bitgrenze == 0 and spuren[1].bitgrenze == 9
    for sp in spuren:
        assert np.mean(sp.daten["modus"] == MODUS_PLL) > 0.4
    npz = str(tmp_path / "s.npz")
    speichere(npz, spuren, TrackParameter(), pfad)
    geladen, meta = lade(npz)
    assert meta["stufe"] == "tracking"
    assert [sp.prn for sp in geladen] == [3, 19]
    np.testing.assert_array_equal(geladen[1].daten["ip"], spuren[1].daten["ip"])
    assert geladen[1].bitgrenze == 9
