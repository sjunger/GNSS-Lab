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
