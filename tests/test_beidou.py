"""Stage 7: BeiDou B1C – codes, acquisition, tracking, B-CNAV1, position."""

import numpy as np
import pytest

from gnsslab import bcnav1, beidou as bds
from gnsslab.signalgen import SatSignal, Scenario, generate

# encoding examples of the ICD annex (input: first half; output: whole code word)
LDPC_EXAMPLE_200 = (
    "2b24e12a6429b2f7053ba2748bf15c1bd031d371594336fa2d0248de58c9da75a06443c72cf683e7c7df5795c7c583"
    "d9188f3d9033d6d0008aa6ea5c8d2bccacb5e8c45ef17db713820d32980d9cf69aa707d725fac800e54b72a04f30ac"
    "58f71e85336c0d8e27f21471768f66390f46581bb72a0c5783adedadf76ea65b8ebc697e2417afd0d69f81e533bef7"
    "7d27a075bdbcf0d22f")
LDPC_EXAMPLE_88 = (
    "2b24e12a6429b2f7053ba2748bf15c1bd031d371594336fa2d0248de58c9da75a0a68adde2004fdd59cc0a92260e8d"
    "7654851efa9041ba0a75c5f24349bb17841185")


def _bits(hexstr: str, n: int) -> np.ndarray:
    v = int(hexstr, 16)
    return np.array([(v >> (n - 1 - i)) & 1 for i in range(n)], dtype=np.int8)


# --------------------------------------------------------------------------- step 1: codes

def test_all_codes_match_the_icd_tables():
    """Weil codes from (w, p): first and last 24 chips of all 189 codes as printed
    in ICD tables 5-2 to 5-4."""
    for comp in ("data", "pilot", "secondary"):
        for prn in range(1, 64):
            _, _, first, last = bds.code_table()[(comp, prn)]
            assert bds.octal_chips(prn, comp) == first, (comp, prn)
            assert bds.octal_chips(prn, comp, last=True) == last, (comp, prn)
    assert bds.octal_chips(1, "data") == "53773116"       # example in ICD 5.2.1
    assert bds.b1c_code(30, "data").size == 10230 and bds.b1c_code(30, "secondary").size == 1800


def test_legendre_and_cross_correlation():
    leg = bds.legendre(bds.WEIL_LEN)
    assert leg[0] == 0 and leg[1] == 1 and leg.sum() == (bds.WEIL_LEN - 1) // 2
    codes = np.stack([bds.b1c_code(p, c) for p in (19, 22, 30, 36) for c in ("data", "pilot")])
    f = np.fft.fft(codes, axis=1)
    worst = max(np.abs(np.fft.ifft(f[i] * f[j].conj())).max()
                for i in range(len(codes)) for j in range(i + 1, len(codes)))
    assert worst / bds.CODE_LEN < 0.05


def _b1c_scenario(cn0=42.0, nav_tow_s=None, duration_bits=None, seed=3):
    s = SatSignal(prn=30, system="beidou", doppler=-2130.0, doppler_rate=-0.4,
                  code_phase=4321.25, cn0=cn0, carrier_phase=0.7, nav_tow_s=nav_tow_s,
                  nav_bits=duration_bits)
    return Scenario(fs=4e6, ppm=0.4, seed=seed, sats=[s]), s


def test_b1c_acquisition():
    sz, s = _b1c_scenario()
    iq = generate(sz, int(0.08 * sz.fs))
    res = bds_acquire(iq, sz)
    k = res.channel(30)
    assert k.ok
    assert k.doppler == pytest.approx(sz.measured_doppler(s), abs=30)
    cp = k.code_phase_chips % bds.CODE_LEN
    assert min(abs(cp - s.code_phase), bds.CODE_LEN - abs(cp - s.code_phase)) < 0.3


def bds_acquire(iq, sz):
    from gnsslab.acquisition import acquire
    par = bds.acq_params(sz.fs, ms=80, doppler_max=4000, prns=[22, 30, 36])
    return acquire(iq, par)


# --------------------------------------------------------------------------- step 2: tracking

def test_differential_alignment_finds_the_frame_start():
    from gnsslab.bdstracking import differential_alignment
    code = bds.b1c_code(30, "secondary")
    rng = np.random.default_rng(2)
    k0, true_a = 123, 1517
    k = k0 + np.arange(200)
    p = code[(k - true_a) % 1800] * np.exp(1j * (0.4 + 2 * np.pi * 4.0 * k * 0.01))
    p = p + 0.5 * (rng.standard_normal(200) + 1j * rng.standard_normal(200))
    score = differential_alignment(p, k0, code)
    assert int(np.argmax(score)) == true_a
    assert score[true_a] > 2 * np.sort(score)[-2]


@pytest.fixture(scope="module")
def b1c_track(tmp_path_factory):
    """A synthetic B1C satellite with B-CNAV1 at 38 dB-Hz, 37 s (frame 2 complete), tracked."""
    from gnsslab.signalgen import generate_file
    from gnsslab.tracking import ChannelStart, TrackParams, track_channel
    # frame start at BDT 483696 s = GPS 483710 s (week 2448)
    sz, s = _b1c_scenario(cn0=38.0, nav_tow_s=483710.0)
    path = str(tmp_path_factory.mktemp("bds") / "b1c.bin")
    generate_file(path, sz, 37.0)
    start = ChannelStart(30, sz.measured_doppler(s) + 15, (s.code_phase + 0.05) * sz.fs / 1.023e6,
                         system="beidou")
    return track_channel(path, start, TrackParams(fs=sz.fs)), sz, s


def test_b1c_tracking(b1c_track):
    from gnsslab.signalgen import Generator
    from gnsslab.tracking import MODE_PLL
    tr, sz, s = b1c_track
    assert tr.status == "tracking" and tr.system == "beidou" and tr.name == "C30"
    assert tr.pll_from_s is not None and tr.pll_from_s < 3.0
    d = tr.data
    pll = d["mode"] == MODE_PLL
    g = Generator(sz, 1)
    f_err = (d["f_carrier"] - g.expected_doppler(0, d["sample"]))[pll]
    assert abs(f_err.mean()) < 0.5 and f_err.std() < 4.0
    chips = g.expected_chips(0, d["sample"])
    code_err = (chips - np.round(chips / bds.CODE_LEN) * bds.CODE_LEN)[pll]
    assert np.abs(code_err).max() < 0.05
    assert np.nanmedian(d["cn0"][pll]) == pytest.approx(38.0, abs=1.5)
    # the secondary code alignment is the frame start: code period 0 of the signal
    period0 = int(np.round(chips[0] / bds.CODE_LEN))
    assert (0 - period0 - tr.bit_boundary) % 1800 == 0


# --------------------------------------------------------------------------- step 3: B-CNAV1

def test_ldpc_examples_of_the_icd():
    for hexstr, n in ((LDPC_EXAMPLE_200, 200), (LDPC_EXAMPLE_88, 88)):
        word = _bits(hexstr, 6 * n)
        assert not bcnav1.syndrome(bcnav1.bits_to_gf(word), n).any()
        assert (bcnav1.ldpc_encode(word[:3 * n]) == word).all()
        bad = word.copy()
        bad[17] ^= 1
        assert bcnav1.syndrome(bcnav1.bits_to_gf(bad), n).any()


def test_ldpc_repair_of_weak_bits():
    word = _bits(LDPC_EXAMPLE_88, 528)
    soft = (1.0 - 2.0 * word) * 3.0
    soft[[5, 200]] *= -0.1                    # two wrong, but unreliable symbols
    assert (bcnav1._repair(soft, 88) == word).all()


def test_interleaver_and_bch():
    rng = np.random.default_rng(1)
    a, b = rng.integers(0, 2, 1200), rng.integers(0, 2, 528)
    a2, b2 = bcnav1.deinterleave(bcnav1.interleave(a, b))
    assert (a2 == a).all() and (b2 == b).all()
    sf1 = 1.0 - 2.0 * bcnav1.encode_sf1(30, 1314)
    sf1[[0, 9, 30, 40, 60]] *= -1             # 5 symbol errors
    prn, soh, margin = bcnav1.decode_sf1(sf1)
    assert (prn, soh) == (30, 1314) and margin > 0


def test_subframe_round_trip():
    e = bcnav1.example_ephemeris(30, 482400.0, 1092)
    f = bcnav1.parse_sf2(bcnav1.encode_sf2(dict(e, how=134)))
    assert f["how"] == 134 and f["wn"] == 1092 and f["toe"] == 482400
    for key in ("delta_a", "m0", "e", "omega", "omega0", "i0", "crc", "af0", "tgd_b1cp"):
        assert f[key] == pytest.approx(e[key], rel=1e-6, abs=1e-9)
    p = bcnav1.parse_sf3(bcnav1.encode_sf3(3, bgto={"gnss": 1, "wn0": 1092, "t0": 480000,
                                                    "a0": -4.6e-9, "a1": 1.3e-13}))
    assert p["page"] == 3 and p["bgto"]["gnss"] == 1
    assert p["bgto"]["a0"] == pytest.approx(-4.6e-9, abs=2 ** -35)


def test_bcnav1_end_to_end(b1c_track):
    tr, sz, s = b1c_track
    ch = bcnav1.decode_channel(tr)
    assert len(ch.frames) == 1 and ch.crc_errors == 0
    assert ch.frames[0].prn == 30 and ch.frames[0].soh == (483696 + 18) % 3600
    assert ch.week == 2448 - 1356
    tm = ch.time_mark()
    assert tm["tow_s"] == pytest.approx((483710.0 + 0.01 * tm["period"]) % 604800, abs=1e-9)
    ref = bcnav1.example_ephemeris(30, 489600.0, 1092)
    e = ch.ephemeris
    assert e is not None and e["system"] == "beidou"
    for key in ("delta_a", "e", "m0", "omega0", "i0", "af0"):
        assert e[key] == pytest.approx(ref[key], rel=1e-6, abs=1e-9)


# --------------------------------------------------------------------------- step 4: position

def test_orbit_is_a_meo_orbit():
    e = bcnav1.example_ephemeris(30, 482400.0, 1092)
    r = [np.linalg.norm(bcnav1.satellite_position(e, 482400.0 + dt)) for dt in (0, 3600, 7200)]
    assert all(27.8e6 < x < 28.0e6 for x in r)
    # 1 s apart: about 3.8 km/s in the inertial frame, less in the rotating Earth frame
    v = np.linalg.norm(bcnav1.satellite_position(e, 482401.0) - bcnav1.satellite_position(e, 482400.0))
    assert 2000 < v < 4200


def test_time_scales_and_labels():
    from gnsslab import navigation as nav, position as po
    e = bcnav1.example_ephemeris(30, 482400.0, 1092)
    e.update(system="beidou")
    # GPS time t corresponds to BDT t − 14 s
    assert np.allclose(po.satellite_position(e, 482414.0), bcnav1.satellite_position(e, 482400.0))
    assert nav.clock_correction(e, 482414.0) == pytest.approx(
        bcnav1.clock_correction(e, 482400.0))
    i = po.sat_id("beidou", 30)
    assert po.sat_label(i) == "C30" and po.is_beidou(i) and not po.is_sbas(i)
    assert po.system_of(i) == "beidou" and po.sat_label(po.sat_id("sbas", 136)) == "S136"
    assert po.bgto_s({"a0": 1e-9, "a1": 0.0, "a2": 0.0, "t0": 0.0}, 100.0) == 1e-9


def test_cli_synth_acq_track_beidou(tmp_path, capsys):
    """synth --beidou, acq and track --system beidou. The default start time
    (GPS 300628 s = BDT 300614 s) lies 14 s into a frame: the tracking must
    find the frame start 1400 code periods before the first sample of the file."""
    from gnsslab.cli import main
    from gnsslab.tracking import load
    path = str(tmp_path / "bds.bin")
    npz = str(tmp_path / "tracks.npz")
    acq = str(tmp_path / "acq.json")
    assert main(["synth", path, "--duration", "3", "--count", "3", "--beidou", "2",
                 "--seed", "9"]) == 0
    assert main(["acq", path, "--system", "beidou", "--ms", "80", "--doppler", "5000",
                 "--json", acq]) == 0
    out = capsys.readouterr().out
    assert "BeiDou B1C" in out and "Found: 2 satellites: C" in out
    assert main(["track", path, "--system", "beidou", "--acq", acq, "--processes", "1",
                 "--npz", npz]) == 0
    out = capsys.readouterr().out
    assert "Tracking BeiDou C" in out and out.count("tracking\n") >= 2
    tracks, _ = load(npz)
    assert {t.system for t in tracks} == {"beidou"}
    for t in tracks:
        # period k of the track carries secondary chip (k − a); the track starts
        # after the skipped 100 ms, i.e. at code period p0 of the file
        p0 = int(round(t.data["sample"][0] / 4e6 / 0.01))
        a = (-1400 - p0) % 1800
        assert min((t.bit_boundary - a) % 1800, (a - t.bit_boundary) % 1800) <= 1


# --------------------------------------------------------------------------- step 5: live, GUI

def test_live_receiver_beidou(tmp_path, monkeypatch):
    """Live replay of a synthetic B1C satellite: search, tracking, frame start,
    time mark and ephemeris from the first complete frame."""
    from gnsslab import live
    from gnsslab.signalgen import generate_file
    # a frame starts 3 s into the file (BDT 483696 s = GPS 483710 s), it is complete at 21 s
    s = SatSignal(prn=30, system="beidou", doppler=-2130.0, code_phase=4321.25, cn0=42.0,
                  carrier_phase=0.7, nav_tow_s=483707.0, nav_week=2448)
    sz = Scenario(fs=4e6, ppm=0.4, seed=3, sats=[s])
    path = str(tmp_path / "b1c_live.bin")
    generate_file(path, sz, 23.0)
    # search only a few PRNs: the full search of 40 PRNs takes 20 s
    info = live.SYSTEM_INFO["beidou"]
    monkeypatch.setitem(live.SYSTEM_INFO, "beidou", info[:2] + ([22, 30, 36],) + info[3:])
    msgs = []
    q = live.FileSource(path, sz.fs, speed=0)
    r = live.LiveReceiver(q, live.LiveParams(fs=sz.fs, systems=("beidou",), wait_for_search=True,
                                             first_search_ms=(80,), min_sats=1, guard=False),
                          message=msgs.append)
    z = r.run()
    text = "\n".join(msgs)
    assert "new C30" in text and "C30: time mark from subframe 1 (BDT 483696 s)" in text, text
    assert "C30: ephemeris received (IODE 22)" in text
    k = next(c for c in z["channels"] if c["name"] == "C30")
    assert k["system"] == "beidou" and k["state"] == "ready" and k["subframes"] == 1
    from gnsslab import position as po
    lc = r.channels[po.sat_id("beidou", 30)]
    assert lc.time_mark[1] == pytest.approx(483710.0)
    assert lc.eph["system"] == "beidou" and lc.week == 2448


def test_gui_steps_beidou(tmp_path):
    """Step tabs with BeiDou alone: search, tracking and the names in the tables."""
    import os
    pytest.importorskip("PySide6")
    pytest.importorskip("pyqtgraph")
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    import time
    from PySide6 import QtCore, QtWidgets
    from gnsslab.gui import MainWindow
    from gnsslab.signalgen import generate_file
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    sz, s = _b1c_scenario(cn0=44.0)
    path = str(tmp_path / "b1c.bin")
    generate_file(path, sz, 3.0)
    settings = QtCore.QSettings(str(tmp_path / "test.ini"), QtCore.QSettings.IniFormat)
    w = MainWindow(settings)
    w.file.setText(path)
    w.file_changed()
    w.acq_tab.system.setCurrentIndex(3)                  # BeiDou
    w.acq_tab.refine.setValue(0)
    w.acq_tab.doppler.setValue(4)                        # ±4 kHz: a faster search

    def wait():
        t = time.time()
        while w.workers and time.time() - t < 300:
            app.processEvents()
            time.sleep(0.01)
        for _ in range(10):
            app.processEvents()
        assert not w.workers
    w.acq_tab.start()
    wait()
    assert [(r.params.system, k.prn) for r in w.acq_tab.results for k in r.found()] == \
        [("beidou", 30)]
    w.track_tab.start()
    wait()
    assert w.acq_tab.tab.rowCount() == 40 and w.acq_tab.tab.item(0, 0).text() == "C30"
    tr = w.track_tab.tracks
    assert [(t.name, t.status) for t in tr] == [("C30", "tracking")]
    w.track_tab.tab.selectRow(0)
    app.processEvents()
    assert "B1C_p" in w.track_tab.p_iq.plotItem.titleLabel.text
    w.close()


# --------------------------------------------------------------------------- subframe 3, BDGIM

def test_subframe3_all_pages_round_trip():
    e = bcnav1.example_ephemeris(30, 482400.0, 1092)
    ex = bcnav1.example_sf3(e, 30)
    eop = {"t_eop": 480000, "pm_x": 0.12, "pm_x_dot": 1e-4, "pm_y": 0.35, "pm_y_dot": -2e-4,
           "dut1": -0.0123, "dut1_dot": 3e-5}
    p1 = bcnav1.parse_sf3(bcnav1.encode_sf3(1, **ex[1]))
    assert p1["iono"] == pytest.approx(bcnav1.EXAMPLE_BDGIM)
    assert p1["utc"]["dt_ls"] == 4 and p1["utc"]["a0_utc"] == pytest.approx(-5e-9, abs=2 ** -35)
    p2 = bcnav1.parse_sf3(bcnav1.encode_sf3(2, **ex[2]))
    assert p2["wn_a"] == 1092 and len(p2["reduced"]) == 4 and p2["reduced"][0]["prn"] == 30
    assert [r["prn"] for r in p2["reduced"][1:]] == [0, 0, 0]          # empty slots
    p3 = bcnav1.parse_sf3(bcnav1.encode_sf3(3, eop=eop, bgto={"gnss": 1, "a0": 1e-9}))
    assert p3["eop"] == pytest.approx(eop, abs=1e-6) and p3["bgto"]["gnss"] == 1
    p4 = bcnav1.parse_sf3(bcnav1.encode_sf3(4, **ex[4]))
    assert p4["midi"]["prn"] == 30 and p4["midi"]["sqrt_a"] == pytest.approx(
        ex[4]["midi"]["sqrt_a"], abs=2 ** -4)


def test_beidou_almanacs_match_the_orbit():
    from gnsslab import almanac as al
    e = bcnav1.example_ephemeris(30, 482400.0, 1092)
    ex = bcnav1.example_sf3(e, 30)
    p2 = bcnav1.parse_sf3(bcnav1.encode_sf3(2, **ex[2]))
    midi = bcnav1.almanac_from_midi(bcnav1.parse_sf3(bcnav1.encode_sf3(4, **ex[4]))["midi"])
    red = bcnav1.almanac_from_reduced(p2["reduced"][0], p2["wn_a"], p2["toa"])
    for dt, tol_midi in ((0, 2e3), (86400, 15e3)):
        t_bdt = 482400.0 + dt
        ref = bcnav1.satellite_position(e, t_bdt % 604800)
        t_gps = (1092 + 1356) * 604800 + t_bdt + 14
        assert np.linalg.norm(al.position(midi, t_gps) - ref) < tol_midi
        assert np.linalg.norm(al.position(red, t_gps) - ref) < 1500e3     # 7-bit angles


def test_gps_almanac_matches_the_orbit():
    from gnsslab import almanac as al, navigation as nav, position as po
    week, toe = 2448, 345600.0
    a = nav.example_almanac(7, toe, week)
    data = np.zeros((10, 24), dtype=np.uint8)
    nav.write_fields(data, a, nav.FIELDS_ALMANAC)
    alm = al.resolve_week(al.from_gps(7, nav.read_fields(data, nav.FIELDS_ALMANAC)),
                          week * 604800 + toe + 3000)
    assert alm["week"] == week
    e = nav.example_ephemeris(7, toe, week)
    for dt in (0, 3600, 86400):
        d = al.position(alm, week * 604800 + toe + dt) - \
            po.satellite_position(e, (toe + dt) % 604800)
        assert np.linalg.norm(d) < 20e3


def test_galileo_almanac_words():
    from gnsslab import almanac as al
    base = {"ioda": 3, "wna": 1, "toa": 344400}
    el = {"dsqrt_a": 12.0, "e": 0.0003, "omega": 0.5, "delta_i": 0.002, "omega0": -1.0,
          "omega_dot": -5e-9, "m0": 0.7}
    w7 = dict(base, svid1=11, **el)
    w8 = {"ioda": 3, "af0": 1e-4, "af1": 0.0, "e5b_hs": 0, "e1b_hs": 0, "svid2": 12,
          **{k + "_2": v for k, v in el.items() if k != "m0"}}
    w9 = dict(base, m0_2=1.1, af0_2=0.0, af1_2=0.0, e5b_hs_2=0, e1b_hs_2=0, svid3=19,
              **{k + "_3": v for k, v in el.items() if k not in ("m0", "omega0", "omega_dot")})
    w10 = {"ioda": 3, "omega0_3": 2.0, "omega_dot_3": -5e-9, "m0_3": -0.3, "af0_3": 0.0,
           "af1_3": 0.0, "e5b_hs_3": 0, "e1b_hs_3": 1}
    alms = al.from_galileo([(7, w7), (8, w8), (9, w9), (10, w10)])
    assert [a["prn"] for a in alms] == [11, 12, 19]
    assert alms[0]["sqrt_a"] == pytest.approx(al.GAL_SQRT_A_REF + 12.0)
    assert alms[1]["m0"] == 1.1 and alms[2]["omega0"] == 2.0 and alms[2]["health"] == 1
    a = al.resolve_week(alms[0], 2448 * 604800.0 + 344000)    # WNa = 1 (2 bits)
    assert a["week"] % 4 == 1 and abs(a["week"] - 2448) <= 2
    # another IODa in between breaks the set
    assert al.from_galileo([(7, w7), (8, dict(w8, ioda=4))]) == []


def test_bdgim_model():
    import math
    from gnsslab import bdgim
    # normalised Legendre functions: P̃10 = √3 x, P̃11 = √3 √(1 − x²), P̃20 = √5 (3x² − 1)/2
    x = 0.3
    assert bdgim._norm(1, 0) * bdgim._legendre(1, 0, x) == pytest.approx(math.sqrt(3) * x)
    assert bdgim._norm(1, 1) * bdgim._legendre(1, 1, x) == pytest.approx(
        math.sqrt(6) * math.sqrt(1 - x * x) / math.sqrt(2) * math.sqrt(1))
    assert bdgim._legendre(2, 0, x) == pytest.approx((3 * x * x - 1) / 2)
    assert bdgim._legendre(3, 1, x) == pytest.approx(1.5 * (5 * x * x - 1) * math.sqrt(1 - x * x))
    # pierce point: straight up it is the receiver itself
    lat, lon = bdgim.pierce_point(math.radians(50), math.radians(7), 0.0, math.pi / 2)
    assert (math.degrees(lat), math.degrees(lon)) == pytest.approx((50, 7))
    lat, _ = bdgim.pierce_point(math.radians(50), math.radians(7), 0.0, math.radians(30))
    assert 50 < math.degrees(lat) < 60                          # northwards
    mjd = bdgim.mjd_from_gps(2448, 483700.0)
    assert mjd == pytest.approx(61385.6, abs=0.1)               # 11 December 2026
    a = bcnav1.EXAMPLE_BDGIM
    zen = bdgim.delay(a, 50.8, 7.5, 0.0, 90.0, mjd)
    low = bdgim.delay(a, 50.8, 7.5, 180.0, 10.0, mjd)
    assert 0.3 < zen < 10 and 1.5 < low / zen < 4               # slant factor
    # 1/f²: on B2a (1176.45 MHz) the delay is (1575.42/1176.45)² larger
    assert bdgim.delay(a, 50.8, 7.5, 0.0, 90.0, mjd, 1176.45e6) == pytest.approx(
        zen * (1575.42 / 1176.45) ** 2)
    assert bdgim.delay(None, 50.8, 7.5, 0.0, 90.0, mjd) == 0.0


# --------------------------------------------------------------------------- GPS–BeiDou bias

def _three_system_measurements(isb_gal, isb_bds, t_rx=345700.0, clock_m=12345.0):
    from gnsslab import inav, navigation as nav, position as po
    rx = po.lla_to_ecef(51.2277, 6.7927, 100.0)
    ephs, meas = {}, []
    cands = [(p, nav.example_ephemeris(p, 345600.0, 2448)) for p in range(1, 33)] + \
            [(po.GAL_ID + p, inav.example_ephemeris(p, 345600.0, 1424)) for p in range(1, 37)]
    for p in range(19, 47):
        e = bcnav1.example_ephemeris(p, 345600.0, 1092)
        e.update(system="beidou", week=2448, mu=bcnav1.MU_BDS, tgd=e["tgd_b1cp"])
        cands.append((po.sat_id("beidou", p), e))
    for sid, eph in cands:
        tsv, _az, el = po.signal_time(eph, rx, t_rx)
        if el < 10:
            continue
        tsv -= (isb_gal if po.is_galileo(sid) else isb_bds if po.is_beidou(sid) else 0) / po.C
        ephs[sid] = eph
        meas.append((sid, tsv - clock_m / po.C))
    return rx, ephs, meas, t_rx


def test_solution_estimates_beidou_bias():
    from gnsslab import position as po
    rx, ephs, meas, t_rx = _three_system_measurements(25.0, -40.0)
    n_bds = sum(po.is_beidou(p) for p, _ in meas)
    assert n_bds >= 2
    sol = po.solve(meas, ephs, t_rx, po.Corrections())     # the same model as signal_time
    assert sol.isb_m == pytest.approx(25.0, abs=0.05)
    assert sol.isb_bds_m == pytest.approx(-40.0, abs=0.05)
    assert np.linalg.norm(sol.ecef - rx) < 0.1
    # too few measurements for both: the BeiDou bias is given up first
    # (order of the flags: po.ISB_SYSTEMS = Galileo, BeiDou B1C, B1I, GLONASS)
    gps = [m for m in meas if po.system_of(m[0]) == "gps"][:3]
    gal = [m for m in meas if po.is_galileo(m[0])][:2]
    bds = [m for m in meas if po.is_beidou(m[0])][:2]
    assert po._estimate_isb(gps + gal + bds, po.Corrections()) == (True, True, False, False, False, False)
    assert po._estimate_isb(gps[:2] + gal + bds, po.Corrections()) == (True, False, False, False, False, False)
    assert po._estimate_isb(gps + bds + gal[:1], po.Corrections()) == (False, True, False, False, False, False)


# --------------------------------------------------------------------------- search prediction

def test_search_prediction_skips_satellites_below_the_horizon():
    from types import SimpleNamespace
    from gnsslab import almanac as al, live, navigation as nav, position as po
    rx = live.LiveReceiver.__new__(live.LiveReceiver)
    rx.par = live.LiveParams(reference="JO31jf")
    rx.solutions = []
    rx.week = 2448
    rx.channels = {}
    rx.fs = 4e6
    rx.ring = SimpleNamespace(end=0)
    t0 = 2448 * 604800 + 345600.0
    rx.source = SimpleNamespace(time_reliable=True,
                                reference_time=t0 + nav.GPS_EPOCH.timestamp()
                                - po.DEFAULT_LEAP_SECONDS)
    rx.cache = live.EphemerisCache(None)
    rx.almanac = al.AlmanacStore()
    for sv in range(1, 33):
        a = al.from_gps(sv, nav.example_almanac(sv, 345600.0, 2448))
        rx.almanac.add(sv, a, t0)
    keep, below, why = rx._predict("gps", list(range(1, 33)))
    obs = po.lla_to_ecef(*[po.maidenhead_square("JO31jf")[k] for k in ("lat", "lon")], 0.0)
    for sv in range(1, 33):
        e = nav.example_ephemeris(sv, 345600.0, 2448)
        el = po.azimuth_elevation(obs, po.satellite_position(e, 345600.0))[1]
        if el > 0:
            assert sv in keep                       # never skip a visible satellite
        if el < -10:
            assert sv in below
    assert below and "almanac, locator JO31jf" == why
    # no almanac for a system: everything is searched
    assert rx._predict("beidou", [19, 20]) == ([19, 20], [], "")
    # GPS L5 flies on the GPS satellites: the L1 almanacs decide (live 18 Dec 2026:
    # all 32 L5 PRNs were searched, 154 s before the first E5a/B2a search)
    assert rx._predict("l5", list(range(1, 33))) == (keep, below, why)
    assert rx._predict("b2a", [19, 20]) == ([19, 20], [], "")


# --------------------------------------------------------------------------- B1I (stage 7 step 7)

def test_solution_estimates_b1i_bias():
    from gnsslab import d1nav, position as po
    rx, ephs, meas, t_rx = _three_system_measurements(25.0, -40.0)
    for p in (6, 14, 21, 24, 26, 30, 33, 34):
        e = d1nav.position_ephemeris(d1nav.example_ephemeris(p, 345600.0, 1092), p)
        tsv, _az, el = po.signal_time(e, rx, t_rx)
        if el < 10:
            continue
        sid = po.sat_id("b1i", p)
        ephs[sid] = e
        meas.append((sid, tsv - (12345.0 + 7.5) / po.C))
    assert sum(po.is_b1i(p) for p, _ in meas) >= 2
    assert po.sat_label(po.sat_id("b1i", 30)) == "C30i" and not po.is_beidou(po.sat_id("b1i", 30))
    sol = po.solve(meas, ephs, t_rx, po.Corrections(iono_params=None))
    assert sol.isb_m == pytest.approx(25.0, abs=0.05)
    assert sol.isb_bds_m == pytest.approx(-40.0, abs=0.05)
    assert np.linalg.norm(sol.ecef - rx) < 0.1
    assert sol.isb_b1i_m == pytest.approx(7.5, abs=0.05)


def test_ldpc_belief_propagation_at_2_db():
    """FFT-BP over GF(64) corrects noisy code words of all three lengths (B1C
    subframes 2/3, B2a) at Eb/N0 = 2 dB, where the hard decision has dozens of
    wrong bits and the flip search of the 12 weakest bits cannot help."""
    rng = np.random.default_rng(5)
    sigma = np.sqrt(1.0 / (2 * 0.5 * 10 ** 0.2))          # rate 1/2, Eb/N0 2 dB
    for n in (200, 88, 96):
        ok = 0
        for _ in range(10):
            word = bcnav1.ldpc_encode(rng.integers(0, 2, 3 * n))
            soft = 7.3 * ((1.0 - 2.0 * word) + rng.normal(0, sigma, word.size))   # any scale
            assert ((soft < 0) != word).sum() > 20
            bits = bcnav1.ldpc_decode(soft, n)
            ok += bits is not None and (bits == word).all()
        assert ok >= 9, (n, ok)
