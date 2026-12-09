"""Tests der Stufe 3: Parität, Felder, Subframe-Suche, Ephemeride, Uhr."""

import math

import numpy as np
import pytest

from gpslab import navigation as nv

# Echter Subframe 5 von PRN 23 aus einer Aufnahme (09.12.2026), davor die
# letzten 2 Bits des vorigen Subframes. Prüft die Paritätstabelle unabhängig
# vom eigenen Kodierer.
ECHT_SF5 = (
    "00100010110000011001000000000001100111100010001101001010000000010101010000100101"
    "00100101011001100011000011110011010100111011111101001111000000000000111101011110"
    "11110010111110101101101101101111111001101110000010001111001010110010111000110010"
    "01101110001100000010100000101100001001001111111110011100100100")


def _bits(text):
    return np.array([int(c) for c in text], dtype=np.uint8)


def _strom(bits, prn=1):
    """Bitstrom aus harten Bits (1 -> positiv)."""
    w = np.where(np.asarray(bits) > 0, 1.0, -1.0) * 1000
    n = len(w)
    return nv.Bitstrom(prn, w, np.arange(n) * 80000.0, np.arange(n) * 20, np.ones(n, bool))


def test_echter_subframe_paritaet():
    x = _bits(ECHT_SF5)
    assert len(x) == 302
    d29, d30 = int(x[0]), int(x[1])
    for w in range(10):
        wort = x[2 + 30 * w:2 + 30 * (w + 1)]
        ok, d = nv.pruefe_wort(wort, d29, d30)
        assert ok, f"Wort {w + 1}"
        d29, d30 = int(wort[28]), int(wort[29])
    sfs = nv.finde_subframes(_strom(x))
    assert len(sfs) == 1 and sfs[0].ok
    assert sfs[0].id == 5 and sfs[0].tow_s == 300624.0
    assert sfs[0].felder["sv_id"] == 21
    # Invertiert (Costas-Mehrdeutigkeit) muss dasselbe herauskommen
    sfi = nv.finde_subframes(_strom(1 - x))
    assert sfi[0].invertiert and sfi[0].tow_s == 300624.0 and sfi[0].ok


def test_wort_kodieren_und_bitfehler():
    rng = np.random.default_rng(1)
    for _ in range(50):
        d = rng.integers(0, 2, 24)
        d29, d30 = (int(v) for v in rng.integers(0, 2, 2))
        w = nv.kodiere_wort(d, d29, d30)
        ok, dd = nv.pruefe_wort(w, d29, d30)
        assert ok and np.array_equal(dd, d)
        # ganzes Wort samt Vorgängerbits invertiert: Parität ok, Daten gleich
        ok, dd = nv.pruefe_wort(1 - w, 1 - d29, 1 - d30)
        assert ok and np.array_equal(dd, d)
        # jeder Einzelbitfehler wird erkannt
        for i in range(30):
            f = w.copy()
            f[i] ^= 1
            assert not nv.pruefe_wort(f, d29, d30)[0]
    # t-Bits: D29 = D30 = 0
    w = nv.kodiere_wort(rng.integers(0, 2, 24), 1, 1, loese_t=True)
    assert w[28] == 0 and w[29] == 0


def test_felder_rundreise():
    eph = nv.beispiel_ephemeride(12, 302400.0, 2448)
    for sf_id, tab in nv.FELDER_SF.items():
        bits = nv.kodiere_subframe(sf_id, 1234, eph)
        sf = nv.finde_subframes(_strom(bits))[0]
        assert sf.ok and sf.id == sf_id and sf.tow_zaehler == 1234
        for name, (abschnitte, vz, skala, halbkreis, _) in tab.items():
            toleranz = skala * (math.pi if halbkreis else 1) * 0.51
            assert sf.felder[name] == pytest.approx(eph[name], abs=toleranz), name
    iono = dict(nv.BEISPIEL_IONO_UTC, sv_id=nv.SV_ID_IONO, data_id=1)
    sf = nv.finde_subframes(_strom(nv.kodiere_subframe(4, 7, iono)))[0]
    for name in nv.FELDER_IONO_UTC:
        assert sf.felder[name] == pytest.approx(iono[name], rel=1e-6, abs=1e-12), name


def test_wert_zu_gross():
    with pytest.raises(ValueError):
        nv.kodiere_subframe(1, 1, dict(nv.beispiel_ephemeride(1, 0.0, 2448), af0=1.0))


class _Spur:
    """Minimaler Ersatz für eine Tracking-Spur."""

    def __init__(self, prn, bits, bitgrenze=7, fs=4e6):
        from gpslab.tracking import MODUS_PLL
        n = len(bits) * 20 + bitgrenze
        ip = np.full(n, 0.0)
        ip[bitgrenze:] = np.repeat(np.where(bits > 0, 1.0, -1.0), 20)
        self.prn, self.fs, self.bitgrenze = prn, fs, bitgrenze
        self.daten = {"ip": ip, "modus": np.full(n, MODUS_PLL),
                      "sample": np.arange(n) * 4000.0 + 123.25}


def test_nachricht_ephemeride_und_bitfehler():
    woche = 2448
    tow0 = 300615.0                          # 3 s vor einem Subframe-Beginn (Bit 150)
    bits = nv.kodiere_nachricht(9, tow0, 50 * 40, woche)
    # Störungen: Polarität invertiert, Bitfehler in der Präambel des zweiten
    # Subframes und in Wort 5 des sechsten Subframes
    rx = 1 - bits
    rx[450 + 3] ^= 1
    rx[1650 + 4 * 30 + 7] ^= 1
    k = nv.dekodiere_kanal(_Spur(9, rx), referenz=1.8e9)
    assert [sf.id for sf in k.subframes] == [4, 5, 1, 2, 3, 4]
    assert [sf.tow_s for sf in k.subframes] == [300618.0 + 6 * i for i in range(6)]
    assert all(sf.invertiert for sf in k.subframes)
    assert k.subframes[1].paritaet[0] is False      # gestörte Präambel, über Raster gefunden
    assert k.paritaetsfehler == 2
    assert k.woche == woche
    soll = nv.beispiel_ephemeride(9, k.ephemeride["toe"], woche)
    for name in ("sqrt_a", "e", "i0", "omega0", "omega", "m0", "af0", "toe", "iode"):
        assert k.ephemeride[name] == pytest.approx(soll[name], rel=1e-7, abs=1e-9), name
    assert k.iono_utc["dt_ls"] == 18
    zm = k.zeitmarke()
    assert zm["bit"] == 150 and zm["tow_s"] == 300618.0
    assert zm["sample"] == pytest.approx(123.25 + (7 + 20 * 150) * 4000.0)


def test_keine_falschen_subframes_in_zufallsbits():
    rng = np.random.default_rng(4)
    k = nv.dekodiere_kanal(_Spur(3, rng.integers(0, 2, 3000)))
    assert k.subframes == [] and "keine Präambel" in k.hinweis


def test_wochenueberlauf():
    ref = nv.GPS_EPOCHE.timestamp() + 2448.3 * nv.WOCHE_S
    assert nv.volle_woche(2448 % 1024, ref) == 2448
    assert nv.volle_woche(1023, ref) == 2047         # knapp vor dem Überlauf 2019
    assert nv.volle_woche(0, ref) == 2048
    assert nv.gps_zeit_text(2448, 300624.0) == "2026-12-09 11:30:24 GPS"


def test_uhrkorrektur():
    eph = nv.beispiel_ephemeride(5, 302400.0, 2448)
    t = 302400.0 + 1000.0
    e = nv.exzentrische_anomalie(eph, t)
    n = math.sqrt(nv.MU / eph["sqrt_a"] ** 6) + eph["delta_n"]
    m = eph["m0"] + n * 1000.0
    assert e - eph["e"] * math.sin(e) == pytest.approx(m, abs=1e-12)
    rel = nv.F_REL * eph["e"] * eph["sqrt_a"] * math.sin(e)
    assert abs(rel) < 50e-9
    soll = eph["af0"] + eph["af1"] * 1000 + eph["af2"] * 1e6 + rel - eph["tgd"]
    assert nv.uhrkorrektur(eph, t) == pytest.approx(soll, abs=1e-15)
    # Wochenwechsel: t kurz nach Wochenbeginn, t_oc am Wochenende
    eph2 = dict(eph, toc=604000.0)
    assert nv._zeitdiff(100.0, 604000.0) == pytest.approx(900.0)
    assert abs(nv.uhrkorrektur(eph2, 100.0) - eph["af0"]) < 1e-6


@pytest.fixture(scope="module")
def e2e_datei(tmp_path_factory):
    """Synthetische Aufnahme mit echter Navigationsnachricht (Subframe 1 ab 4 s)."""
    from gpslab.signalgen import SatSignal, Szenario, erzeuge_datei
    pfad = str(tmp_path_factory.mktemp("nav") / "nav.bin")
    sz = Szenario(fs=2e6, ppm=0.8, seed=5, sats=[
        SatSignal(prn=7, doppler=1500, doppler_rate=-0.4, code_phase=321.3, cn0=40,
                  bit_offset_ms=7, nav_tow_s=300626.0),
        SatSignal(prn=19, doppler=-2200, code_phase=55.0, cn0=36,
                  bit_offset_ms=13, nav_tow_s=300626.0)])
    erzeuge_datei(pfad, sz, 22.6)
    return pfad, sz


def test_ende_zu_ende(e2e_datei):
    from gpslab.signalgen import Generator
    from gpslab.tracking import KanalStart, TrackParameter, verfolge
    pfad, sz = e2e_datei
    gen = Generator(sz, 10)
    for i, s in enumerate(sz.sats):
        st = KanalStart(prn=s.prn, doppler=sz.gemessener_doppler(s),
                        code_start_sample=s.code_phase * sz.fs / 1.023e6)
        spur = verfolge(pfad, st, TrackParameter(fs=sz.fs))
        k = nv.dekodiere_kanal(spur)
        assert k.paritaetsfehler == 0
        assert [sf.id for sf in k.subframes if sf.ok][:3] == [1, 2, 3]
        assert k.ephemeride is not None and k.woche == 2448
        soll = nv.beispiel_ephemeride(s.prn, k.ephemeride["toe"], 2448)
        assert k.ephemeride["sqrt_a"] == pytest.approx(soll["sqrt_a"], abs=1e-5)
        # Zeitmarke: Am Sample der Marke beginnt beim Generator genau das Bit,
        # das zur Sendezeit tow_s gesendet wurde.
        zm = k.zeitmarke()
        j = round((zm["tow_s"] - s.nav_tow_s) / 0.02)
        chips = gen.soll_chips(i, zm["sample"])
        assert chips == pytest.approx((20 * j - s.bit_offset_ms) * 1023, abs=0.05)
