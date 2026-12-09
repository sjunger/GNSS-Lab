"""Tests für IQ-Ein-/Ausgabe und den synthetischen Signalgenerator."""

import json

import numpy as np
import pytest

from gpslab import iq as iqm
from gpslab.cacode import sampled_code
from gpslab.konstanten import F_L1
from gpslab.signalgen import (SatSignal, Szenario, erzeuge, erzeuge_datei, quantisiere_int8,
                              zufalls_szenario)


@pytest.mark.parametrize("fmt", ["int8", "uint8", "int16", "float32"])
def test_iq_rundlauf(tmp_path, fmt):
    rng = np.random.default_rng(0)
    f = iqm.get_format(fmt)
    x = ((rng.standard_normal(1000) + 1j * rng.standard_normal(1000)) * 0.1 * f.vollaussteuerung
         ).astype(np.complex64)
    if f.dtype.kind in "iu":
        x = (np.round(x.real) + 1j * np.round(x.imag)).astype(np.complex64)
        if fmt == "uint8":   # uint8 hat halbzahligen Offset
            x = x + (0.5 + 0.5j)
    p = tmp_path / f"x.{fmt}"
    iqm.write_iq(str(p), x, fmt)
    assert iqm.anzahl_samples(str(p), fmt) == 1000
    y = iqm.read_iq(str(p), fmt, 100, 50)
    np.testing.assert_allclose(y, x[100:150], atol=1e-6 * f.vollaussteuerung)


def test_hackrf_interleaving(tmp_path):
    p = tmp_path / "h.bin"
    np.array([1, -2, 3, -4, 127, -128], dtype=np.int8).tofile(p)
    y = iqm.read_iq(str(p), "int8")
    np.testing.assert_array_equal(y, np.array([1 - 2j, 3 - 4j, 127 - 128j], dtype=np.complex64))


def test_datei_zu_kurz(tmp_path):
    p = tmp_path / "k.bin"
    np.zeros(20, dtype=np.int8).tofile(p)
    with pytest.raises(ValueError):
        iqm.read_iq(str(p), "int8", 0, 11)


def test_statistik_pegel_und_clipping():
    rng = np.random.default_rng(1)
    x = (rng.standard_normal(100000) + 1j * rng.standard_normal(100000)) / np.sqrt(2) * 12.8
    st = iqm.statistik(quantisiere_int8(x.astype(np.complex64)))
    assert st.dbfs == pytest.approx(-20.0, abs=0.2)
    assert st.clipping_anteil == 0
    st2 = iqm.statistik(quantisiere_int8((x * 20).astype(np.complex64)))
    assert st2.clipping_anteil > 0.01


def test_generator_pegel_dbfs():
    sz = zufalls_szenario(6, seed=2, pegel_dbfs=-31.5)
    x = quantisiere_int8(erzeuge(sz, 200000))
    assert iqm.statistik(x).dbfs == pytest.approx(-31.5, abs=0.3)


def test_generator_cn0_und_doppler():
    """Ohne Rauschen nachprüfbar: Entspreizen mit dem Code liefert einen reinen Träger."""
    fs, cn0, ppm = 4e6, 60.0, 2.0
    sz = Szenario(fs=fs, ppm=ppm, seed=0,
                  sats=[SatSignal(prn=3, doppler=1500, code_phase=0, cn0=cn0,
                                  nav_bits=[1] * 10)])
    n = 4000
    x = erzeuge(sz, n).astype(np.complex128)
    # Erwartete Amplitude relativ zum Rauschen: A² = 10^(cn0/10)/fs (Rauschleistung 1)
    skala = 128 * 10 ** (-31.5 / 20) / np.sqrt(1 + 10 ** (cn0 / 10) / fs)
    code = sampled_code(3, fs, n, chip_rate=1.023e6 * (1 + sz.gemessener_doppler(sz.sats[0]) / F_L1))
    f_bb = sz.gemessener_doppler(sz.sats[0])
    t = np.arange(n) / fs
    z = np.sum(x * code * np.exp(-2j * np.pi * f_bb * t)) / n / skala
    assert abs(z) ** 2 == pytest.approx(10 ** (cn0 / 10) / fs, rel=0.05)


def test_navigationsbits_im_takt():
    """Bitwechsel nur an Codeperioden-Grenzen, 20 Perioden je Bit."""
    fs = 4e6
    bits = [1, -1, 1, 1, -1]
    sz = Szenario(fs=fs, ppm=0, pegel_dbfs=-20, seed=0,
                  sats=[SatSignal(prn=1, doppler=0, code_phase=0, cn0=90, nav_bits=bits)])
    n = 4000
    x = erzeuge(sz, n * 100)
    code = sampled_code(1, fs, n)
    vz = np.sign(np.real((x.reshape(100, n) * code).sum(axis=1)))
    erwartet = np.repeat(bits, 20)[:100]
    np.testing.assert_array_equal(vz, erwartet)


def test_datei_und_metadaten(tmp_path):
    p = tmp_path / "s.bin"
    sz = zufalls_szenario(4, seed=5, ppm=1.0)
    n = erzeuge_datei(str(p), sz, 0.05, block=50000)
    assert n == 200000 and p.stat().st_size == 2 * n
    meta = json.loads((tmp_path / "s.bin.json").read_text())
    assert meta["versatz_hz"] == pytest.approx(-F_L1 * 1e-6, rel=1e-5)
    assert len(meta["satelliten"]) == 4
    # Blockweise erzeugt == am Stück erzeugt (stetige Phase über Blockgrenzen)
    a = iqm.read_iq(str(p), "int8", 0, n)
    b = quantisiere_int8(erzeuge(sz, n))
    assert np.mean(a == b) > 0.999
