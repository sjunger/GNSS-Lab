"""Command line: gnsslab <command> …

  gnsslab info      FILE        level, clipping, DC, spectrum of a recording
  gnsslab record    OUTPUT      record with the HackRF (receive only)
  gnsslab synth     OUTPUT      generate a synthetic GPS recording (file only!)
  gnsslab acq       FILE        stage 1: satellite search (acquisition)
  gnsslab track     FILE        stage 2: follow satellites (tracking)
  gnsslab trackplot TRACKS.npz  show saved tracking results
  gnsslab nav       FILE        stage 3: decode the navigation message
  gnsslab pos       FILE        stage 4: determine the position
  gnsslab live                  stage 5: live operation with the HackRF (or replay)
  gnsslab guard     FILE        stage 6: check a recording for jamming and spoofing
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
from .bands import B3_BAND, E5B_BAND, FAST_CODES, G2_BAND, L2_BAND, L5_BAND, OWN_BANDS
from .constants import F_L1


# --------------------------------------------------------------------------- helpers

def _number(text: str) -> float:
    """Accepts values like 4e6, 4M, 1575.42M, 40k."""
    t = text.strip().replace(",", ".")
    factor = {"k": 1e3, "K": 1e3, "M": 1e6, "G": 1e9}.get(t[-1:], None)
    return float(t[:-1]) * factor if factor else float(t)


def _common_input(ap: argparse.ArgumentParser):
    ap.add_argument("file", help="IQ file (e.g. from hackrf_transfer -r)")
    ap.add_argument("--fs", type=_number, default=4e6, help="sample rate [Hz] (default 4e6)")
    ap.add_argument("--format", default="int8",
                    help="sample format: int8 (HackRF), uint8 (RTL-SDR), int16, float32 "
                         "(default int8)")
    ap.add_argument("--fc", type=_number, default=F_L1,
                    help="centre frequency of the recording [Hz] (default 1575.42M)")


def _check_file(path: str):
    if not os.path.isfile(path):
        sys.exit(f"file not found: {path}")
    from .iq import check_readable
    try:
        check_readable(path)
    except ValueError as err:
        sys.exit(str(err))


def _centre_offset(args) -> float:
    """If the recording is not exactly on the carrier, the signal appears shifted by
    carrier − fc. B1I: a band file of 'gnsslab split' lies on 1561.098 MHz; the
    default --fc (L1) is taken to mean exactly that."""
    if getattr(args, "system", "gps") == "b1i":
        from .b1i import F_CARRIER
        return 0.0 if args.fc == F_L1 else F_CARRIER - args.fc
    if getattr(args, "system", "gps") == "glonass":   # band recording at 1601.71875 MHz
        from .glonass import F_CENTER
        return 0.0 if args.fc == F_L1 else F_CENTER - args.fc
    if _l5_band(getattr(args, "system", "gps")):     # L5 band 1176.45 MHz, E5b band 1207.14 MHz
        f = _band_carrier(args.system)
        return 0.0 if args.fc == F_L1 else f - args.fc
    return F_L1 - args.fc


L5_COMBOS = ("l5+e5a", "l5+b2a", "e5a+b2a", "l5+e5a+b2a")
E5B_COMBOS = ("e5b+b2b", "e5b+b2i", "b2b+b2i", "e5b+b2b+b2i")


def _l5_band(system: str) -> tuple:
    """Systems of an L5 band choice ('l5', 'e5a', 'b2a' or combinations with '+')
    or E5b band choice ('e5b', 'b2b', 'b2i' or combinations) or 'l2c', 'b3i', 'g2', empty for the other bands."""
    parts = tuple(system.split("+"))
    return parts if any(all(x in band for x in parts) for band in (L5_BAND, E5B_BAND, L2_BAND, B3_BAND,
                                                                          G2_BAND)) else ()


def _band_carrier(system: str) -> float:
    """Centre of the band of an L5, E5b or L2 band choice [Hz]."""
    from .e5b import F_E5B
    from .l2c import F_L2
    from .l5 import F_L5
    if system in L2_BAND:
        return F_L2
    if system in B3_BAND:
        from .b3i import F_B3I
        return F_B3I
    if system in G2_BAND:                        # stage 21: the centre between channels −1 and 0
        from .g2 import F_CENTER
        return F_CENTER
    return F_E5B if system.split("+")[0] in E5B_BAND else F_L5


def _glonass_file_defaults(args) -> None:
    """GLONASS, L5 and E5b band files run at 10/20 MS/s: without --fs take the sample
    rate from NAME.rec.json ('gnsslab record') or NAME.json ('gnsslab synth')."""
    if (getattr(args, "system", "gps") != "glonass"
            and not _l5_band(getattr(args, "system", "gps"))) or args.fs != 4e6:
        return
    fs = _rec_meta(args.file).get("fs")
    if fs is None:
        try:
            with open(args.file + ".json", encoding="utf-8") as fh:
                fs = json.load(fh).get("fs")
        except (OSError, ValueError):
            fs = None
    if fs and fs != args.fs:
        args.fs = float(fs)
        print(f"  sample rate {args.fs / 1e6:g} MS/s taken from the file's description")


# --------------------------------------------------------------------------- info

def cmd_info(args):
    from . import iq as iqm
    _check_file(args.file)
    meta = _rec_meta(args.file)
    if args.fs == 4e6 and args.fc == F_L1 and meta.get("fs") and meta.get("fc"):
        args.fs, args.fc = float(meta["fs"]), float(meta["fc"])     # from NAME.rec.json
    n_total = iqm.sample_count(args.file, args.format)
    duration = n_total / args.fs
    from . import bands
    band = bands.for_frequency(args.fc)
    print(f"File:         {args.file}")
    if band is not None:
        print(f"Band:         {band.name} – {band.title}")
    print(f"Format:       {args.format}, {args.fs/1e6:g} MS/s, centre {args.fc/1e6:.6f} MHz")
    print(f"Length:       {n_total} samples = {duration:.2f} s")
    if n_total == 0:
        return
    # level over time in sections
    section = int(args.section * args.fs)
    times, levels = [], []
    first = None
    print("\n   time [s]   RMS [LSB]   level [dBFS]   clipping   DC [LSB]")
    for i, pos in enumerate(range(0, n_total, section)):
        n = min(section, n_total - pos)
        st = iqm.stats(iqm.read_iq(args.file, args.format, pos, n), args.format)
        times.append(pos / args.fs)
        levels.append(st.dbfs)
        if i < args.rows:
            print(f"   {pos/args.fs:8.2f}   {st.rms:9.2f}   {st.dbfs:12.1f}   "
                  f"{100*st.clipping_fraction:7.3f} %   {st.dc.real:+.2f}{st.dc.imag:+.2f}j")
        if first is None:
            first = st
    if len(times) > args.rows:
        print(f"   … ({len(times) - args.rows} more sections)")
    print(f"\nLevel min/max: {min(levels):.1f} / {max(levels):.1f} dBFS")
    print(f"I/Q imbalance (1st section): {first.iq_amplitude_db:+.2f} dB, "
          f"{first.iq_phase_deg:+.2f}°")
    verdict = []
    if max(levels) > -10:
        verdict.append("level high – overload possible, reduce gain (-l/-g).")
    if min(levels) < -40:
        verdict.append("level very low – only a few quantisation steps, "
                       "increase gain (-l/-g).")
    if first.clipping_fraction > 1e-4:
        verdict.append("clipping detected – reduce gain.")
    if levels and len(levels) > 1 and levels[0] < np.median(levels) - 3:
        verdict.append("beginning noticeably quieter – settling; use --skip with acq.")
    print("Assessment:   " + ("\n              ".join(verdict) if verdict else
                              "level fine (−35 … −15 dBFS is good for GNSS)."))

    if args.plot or args.save:
        from . import plots
        n = min(n_total, int(args.fs * 0.5))
        freq, psd = iqm.spectrum(iqm.read_iq(args.file, args.format, 0, n, remove_dc=False),
                                 args.fs)
        plots.info(freq, psd, times, levels, args.fs, args.save, args.plot)


# --------------------------------------------------------------------------- synth

def _parse_sat(text: str):
    from .signalgen import SatSignal
    parts = text.split(":")
    if not 1 <= len(parts) <= 4:
        raise argparse.ArgumentTypeError("format: PRN[:DOPPLER[:CODEPHASE[:CN0]]]")
    values = [_number(t) for t in parts]
    s = SatSignal(prn=int(values[0]))
    if len(values) > 1:
        s.doppler = values[1]
    if len(values) > 2:
        s.code_phase = values[2]
    if len(values) > 3:
        s.cn0 = values[3]
    return s


def _parse_jammer(text: str):
    """KIND:JS[:FREQ[:START[:END]]] – e.g. cw:25:200k:10 or noise:10::5:20"""
    from .signalgen import Jammer
    t = text.split(":")
    if len(t) < 2 or t[0] not in ("cw", "noise"):
        raise argparse.ArgumentTypeError("KIND:JS[:FREQ[:START[:END]]], KIND = cw or noise")
    value = lambda i, d: _number(t[i]) if len(t) > i and t[i] else d
    return Jammer(t[0], float(t[1]), value(2, 0.0), value(3, 0.0), value(4, None))


def _parse_spoofer(text: str):
    """LOCATOR[:START[:CN0[:TIME_OFFSET]]]"""
    t = text.split(":")
    try:
        from .position import maidenhead_square
        maidenhead_square(t[0])
        return {"locator": t[0], "start_s": float(t[1]) if len(t) > 1 and t[1] else 0.0,
                "cn0": float(t[2]) if len(t) > 2 and t[2] else 48.0,
                "time_offset_s": float(t[3]) if len(t) > 3 and t[3] else 0.0}
    except (ValueError, KeyError) as e:
        raise argparse.ArgumentTypeError(f"LOCATOR[:START[:CN0[:TIME_OFFSET]]] ({e})")


def cmd_synth(args):
    from .signalgen import Scenario, generate_file, random_scenario
    if args.spoofer and not args.locator:
        sys.exit("--spoofer needs --locator (orbit-consistent scenario)")
    l5_, e5b_ = args.l5 or args.e5a or args.b2a, args.e5b or args.b2b or args.b2i
    if sum(map(bool, (args.glonass, args.g2, l5_, e5b_, args.l2c, args.b3i))) > 1:
        sys.exit("--glonass, --g2, --l5/--e5a/--b2a, --e5b/--b2b/--b2i, --l2c and --b3i are different "
                 "bands – one file each")
    if args.glonass or args.g2:
        sz = _glonass_scenario(args)
    elif l5_ or e5b_ or args.l2c or args.b3i:
        sz = _l5_scenario(args)
    elif args.locator:
        from .guard import example_scenario
        sz, _ = example_scenario(args.locator, args.duration, fs=args.fs, tow=args.tow,
                                 week=args.week, max_sats=args.count,
                                 jammers=args.jammer or [], spoofer=args.spoofer,
                                 seed=args.seed or 4, ppm=args.ppm)
        sz.level_dbfs = args.level
    elif args.sat:
        sz = Scenario(fs=args.fs, ppm=args.ppm, level_dbfs=args.level, seed=args.seed,
                      sats=args.sat)
    else:
        sz = random_scenario(args.count, fs=args.fs, ppm=args.ppm, seed=args.seed,
                             cn0_range=(args.cn0_min, args.cn0_max), level_dbfs=args.level)
    sz.dc = complex(args.dc, args.dc)
    if args.galileo:
        from .signalgen import random_galileo
        sz.sats += random_galileo(args.galileo, seed=args.seed)
    if getattr(args, "beidou", 0):
        from .signalgen import random_beidou
        sz.sats += random_beidou(args.beidou, seed=args.seed)
    if not args.locator:
        sz.jammers = args.jammer or []
    for sat in sz.sats:
        if (args.locator or args.glonass or args.g2 or l5_ or e5b_ or args.l2c or args.b3i) and \
                sat.system in ("gps", "glonass") + OWN_BANDS:
            continue                          # navigation data already matches the orbit
        if args.random_bits:
            sat.nav_tow_s = None
        elif sat.nav_bits is None:
            sat.nav_tow_s, sat.nav_week = args.tow, args.week
    kind = ("GLONASS" if args.glonass else "GLONASS G2" if args.g2 else " + ".join(
        n for n, on in (("GPS L5", args.l5), ("Galileo E5a", args.e5a),
                        ("BeiDou B2a", args.b2a), ("Galileo E5b", args.e5b),
                        ("BeiDou B2b", args.b2b), ("GPS L2C", args.l2c),
                        ("BeiDou B3I", args.b3i), ("BeiDou B2I", args.b2i)) if on) or "GPS")
    print(f"Generating a synthetic {kind} recording "
          "(for analysis only – never transmit!)")
    print(f"  {args.duration:g} s, {args.fs/1e6:g} MS/s, {args.format}, level {args.level:g} dBFS, "
          f"crystal offset {args.ppm:+g} ppm = {sz.offset_hz():+.0f} Hz")
    if args.random_bits:
        print("  navigation bits: random")
    else:
        from .navigation import gps_time_text
        print(f"  navigation message from {gps_time_text(args.week, args.tow)} "
              f"(week {args.week}, TOW {args.tow:g} s, example ephemerides)")
    print("   PRN   Doppler[Hz]   measured[Hz]   codephase[chips]   C/N0[dB-Hz]")
    for s in sz.sats:
        name = _sys_name(s.system, s.prn)
        print(f"   {name}   {s.doppler:+10.0f}   {sz.measured_doppler(s):+11.0f}   "
              f"{s.code_phase:16.2f}   {s.cn0:11.1f}"
              + (f"   from {s.start_s:g} s (spoofer)" if s.start_s or args.spoofer and s.cn0 ==
                 args.spoofer["cn0"] else ""))
    for jm in sz.jammers:
        print(f"  jammer {jm.kind}: J/S {jm.js_db:g} dB, {jm.frequency / 1e3:+g} kHz, "
              f"{jm.start_s:g} s to {'end' if jm.end_s is None else f'{jm.end_s:g} s'}")
    t0 = time.time()
    n = generate_file(args.output, sz, args.duration, args.format)
    print(f"Written: {args.output} ({n} samples) and {args.output}.json "
          f"in {time.time()-t0:.1f} s")


def _glonass_scenario(args):
    """GLONASS band scenario (G1, stage 9, at 1601.71875 MHz; --g2, stage 21, at
    1245.78125 MHz): orbit-consistent with --locator, otherwise random channels;
    navigation strings from --tow."""
    from . import g2, glonass
    glo = g2 if args.g2 else glonass
    from .signalgen import SatSignal, Scenario
    if args.galileo or getattr(args, "beidou", 0) or args.sat or args.jammer or args.spoofer:
        sys.exit("--glonass and --g2 make a GLONASS band file: no --galileo/--beidou/--sat/--jammer/"
                 "--spoofer")
    if args.locator:
        from . import position as po
        f = po.maidenhead_square(args.locator)
        sz, _ = po.scenario_from_orbits(f["lat"], f["lon"], 75.0, args.tow, args.duration,
                                        fs=args.fs, week=args.week, max_sats=args.count,
                                        seed=args.seed or 4, ppm=args.ppm, glonass=not args.g2, g2=args.g2,
                                        cn0=(args.cn0_min, args.cn0_max))
    else:
        rng = np.random.default_rng(args.seed)
        chans = rng.choice(glonass.CHANNELS, size=min(args.count, len(glo.PRNS)), replace=False)
        sz = Scenario(fs=args.fs, ppm=args.ppm, seed=args.seed, fc=glo.F_CENTER, sats=[
            SatSignal(prn=int(k) + 8, system="g2" if args.g2 else "glonass", doppler=float(rng.uniform(-4000, 4000)),
                      code_phase=float(rng.uniform(0, glo.CODE_LEN)),
                      cn0=float(rng.uniform(args.cn0_min, args.cn0_max)),
                      nav_tow_s=args.tow, nav_week=args.week) for k in sorted(chans)])
    sz.level_dbfs = args.level
    half = args.fs / 2 - 0.3e6                  # main lobe ±0.511 MHz, some margin
    out = [s for s in sz.sats if abs(glo.offset(s.prn)) <= half]
    if len(out) < len(sz.sats):
        print(f"  note: at {args.fs / 1e6:g} MS/s only channels within ±{half / 1e6:.1f} MHz fit "
              f"– left out: {', '.join(glo.label(s.prn) for s in sz.sats if s not in out)} "
              f"(the whole band needs --fs 10M)")
    sz.sats = out
    return sz


def _l5_scenario(args):
    """L5 band scenario (stage 10) at 1176.45 MHz with GPS L5 (--l5), Galileo
    E5a (--e5a) and/or BeiDou B2a (--b2a): orbit-consistent with --locator
    (--count per system), otherwise random satellites; CNAV / F/NAV / B-CNAV2
    from --tow. The same for the E5b band (stage 14) at 1207.14 MHz with Galileo
    E5b (--e5b), BeiDou B2b (--b2b) and/or BeiDou B2I (--b2i, stage 22), for GPS L2C (--l2c, stage 15) and
    for BeiDou B3I (--b3i, stage 19)."""
    from . import b2a, b2b, b2i, b3i, e5a, e5b, l2c, l5
    from .signalgen import SatSignal, Scenario
    if args.galileo or getattr(args, "beidou", 0) or args.sat or args.jammer or args.spoofer:
        sys.exit("--l5/--e5a/--b2a/--e5b/--b2b/--b2i/--l2c/--b3i make a file of their band: no "
                 "--galileo/--beidou/--sat/--jammer/"
                 "--spoofer")
    if args.fs < 10e6 and not args.l2c:
        print("  note: below 10 MS/s the 10.23-Mchip/s code is cut hard – use --fs 20M "
              "(the HackRF's L5 setting) or at least 12M")
    if args.locator:
        from . import position as po
        f = po.maidenhead_square(args.locator)
        sz, _ = po.scenario_from_orbits(f["lat"], f["lon"], 75.0, args.tow, args.duration,
                                        fs=args.fs, week=args.week, max_sats=args.count,
                                        seed=args.seed or 4, ppm=args.ppm, l5=args.l5,
                                        e5a=args.e5a, b2a=args.b2a, e5b=args.e5b,
                                        b2b=args.b2b, l2c=args.l2c, b3i=args.b3i, b2i=args.b2i,
                                        cn0=(args.cn0_min, args.cn0_max))
    else:
        rng = np.random.default_rng(args.seed)
        sats = []
        for system, mod, on in (("l5", l5, args.l5), ("e5a", e5a, args.e5a),
                                ("b2a", b2a, args.b2a), ("e5b", e5b, args.e5b),
                                ("b2b", b2b, args.b2b), ("l2c", l2c, args.l2c),
                                ("b3i", b3i, args.b3i), ("b2i", b2i, args.b2i)):
            if not on:
                continue
            prns = rng.choice(mod.PRNS, size=min(args.count, len(mod.PRNS)), replace=False)
            sats += [SatSignal(prn=int(p), system=system, doppler=float(rng.uniform(-3500, 3500)),
                               code_phase=float(rng.uniform(0, mod.CODE_LEN)),
                               cn0=float(rng.uniform(args.cn0_min, args.cn0_max)),
                               nav_tow_s=args.tow, nav_week=args.week) for p in sorted(prns)]
        sz = Scenario(fs=args.fs, ppm=args.ppm, seed=args.seed, sats=sats,
                      fc=l2c.F_L2 if args.l2c else b3i.F_B3I if args.b3i else
                      e5b.F_E5B if args.e5b or args.b2b or args.b2i else l5.F_L5)
    sz.level_dbfs = args.level
    return sz


# --------------------------------------------------------------------------- acq

def _prn_list(text: str):
    prns = set()
    for part in text.split(","):
        if "-" in part:
            a, b = part.split("-")
            prns.update(range(int(a), int(b) + 1))
        elif part.strip():
            prns.add(int(part))
    if not prns or min(prns) < 1 or max(prns) > 63:
        raise argparse.ArgumentTypeError("PRNs 1–32 (GPS), 1–50 (Galileo) or 1–63 (BeiDou), e.g. 3,7,12")
    return sorted(prns)


def cmd_acq(args):
    from dataclasses import replace
    from .acquisition import AcqParams, acquire, correlate, correlate_for, refine, samples_per_ms
    from .iq import read_iq, sample_count

    _check_file(args.file)
    _glonass_file_defaults(args)
    gal = args.system == "galileo"
    bds = args.system == "beidou"
    b1i_ = args.system == "b1i"
    glo_ = args.system == "glonass"
    l5_ = args.system == "l5"
    e5a_ = args.system == "e5a"
    b2a_ = args.system == "b2a"
    e5b_, b2b_ = args.system == "e5b", args.system == "b2b"
    if args.prn and args.system == "gps" and max(args.prn) > 32:
        sys.exit("GPS PRNs are 1–32")
    per = {"galileo": 4, "beidou": 10, "l2c": 20}.get(args.system, 1)
    name = {"galileo": "Galileo", "beidou": "BeiDou", "b1i": "BeiDou B1I",
            "glonass": "GLONASS", "l5": "GPS L5", "e5a": "Galileo E5a",
            "b2a": "BeiDou B2a", "e5b": "Galileo E5b",
            "b2b": "BeiDou B2b", "l2c": "GPS L2C",
            "b3i": "BeiDou B3I", "g2": "GLONASS G2", "b2i": "BeiDou B2I"}.get(args.system, "")
    if args.ms is None:
        args.ms = {"galileo": 40, "beidou": 80, "l2c": 100}.get(args.system, 20)
    if args.ms % per:
        sys.exit(f"{name}: --ms must be a multiple of {per} (one code period is {per} ms)")
    if args.refine and args.refine % per:
        sys.exit(f"{name}: --refine must be a multiple of {per}")
    if bds:
        from .beidou import PRNS as BDS_PRNS
    if b1i_:
        from .b1i import PRNS as BDS_PRNS
    if glo_ or args.system == "g2":
        from .glonass import PRNS as BDS_PRNS
    if l5_:
        from .l5 import PRNS as BDS_PRNS
    if e5a_:
        from .e5a import PRNS as BDS_PRNS
    if b2a_:
        from .b2a import PRNS as BDS_PRNS
    if e5b_:
        from .e5b import PRNS as BDS_PRNS
    if b2b_:
        from .b2b import PRNS as BDS_PRNS
    if args.system == "b3i":
        from .b3i import PRNS as BDS_PRNS
    if args.system == "b2i":
        from .b2i import PRNS as BDS_PRNS
    par = AcqParams(fs=args.fs, ms=args.ms, doppler_max=args.doppler,
                    doppler_step=args.step or {"galileo": 125.0, "beidou": 50.0}.get(
                        args.system, 250.0),
                    doppler_center=args.center + _centre_offset(args),
                    threshold=args.threshold, z_threshold=args.significance,
                    max_sat_doppler=args.max_sat_doppler,
                    max_ppm=args.max_ppm, code_doppler=not args.no_code_doppler,
                    prns=args.prn or (list(BDS_PRNS) if bds or b1i_ or glo_ or
                                      args.system in FAST_CODES + G2_BAND else
                                      list(range(1, 37 if gal else 33))),
                    system=args.system)
    if args.system == "l2c":                     # blocks of 20 ms: own step and thresholds
        from . import l2c
        par = replace(par, doppler_step=min(args.step or 25.0, 25.0),
                      threshold=3.0 if args.threshold == 2.0 else args.threshold,
                      z_threshold=l2c.z_threshold(args.ms) if args.significance == 10.0
                      else args.significance)
    n = samples_per_ms(args.fs)
    ms_read = max(args.ms, args.refine or 0)
    start = int(round(args.skip * args.fs / 1000))
    total = sample_count(args.file, args.format)
    if start + ms_read * n > total:
        sys.exit(f"file too short: {total/args.fs:.3f} s available, "
                 f"{(start + ms_read*n)/args.fs:.3f} s needed (--skip {args.skip:g} ms + {ms_read} ms)")
    print(f"Reading {args.file} from {args.skip:g} ms …")
    iq = read_iq(args.file, args.format, start, ms_read * n, remove_dc=True)
    rms = float(np.sqrt(np.mean(np.abs(iq[: args.ms * n]) ** 2)))
    from .iq import get_format
    fsc = get_format(args.format).full_scale
    print(f"  {args.ms * n} samples, RMS {rms:.1f} LSB ({20*np.log10(max(rms,1e-12)/fsc):.1f} dBFS)")

    n_dop = len(par.dopplers())
    print(f"Searching {'Galileo E1 (data + pilot, 4 ms blocks) ' if gal else ''}"
          f"{'BeiDou B1C (pilot + data, 10 ms blocks) ' if bds else ''}"
          f"{'BeiDou B1I (2046 chips, 1 ms) ' if b1i_ else ''}"
          f"{'GLONASS L1OF (511 chips, 1 ms, FDMA channel by channel) ' if glo_ else ''}"
          f"{'GLONASS L2OF (511 chips, 1 ms, FDMA channel by channel) ' if args.system == 'g2' else ''}"
          f"{'GPS L5 (I5 + Q5, 10230 chips, 1 ms) ' if l5_ else ''}"
          f"{'Galileo E5a (I + Q, 10230 chips, 1 ms) ' if e5a_ else ''}"
          f"{'BeiDou B2a (data + pilot, 10230 chips, 1 ms) ' if b2a_ else ''}"
          f"{'Galileo E5b (I + Q, 10230 chips, 1 ms) ' if e5b_ else ''}"
          f"{'BeiDou B2b (I, 10230 chips, 1 ms) ' if b2b_ else ''}"
          f"{'GPS L2C (CM, 10230 chips, 20 ms) ' if args.system == 'l2c' else ''}"
          f"{'BeiDou B3I (10230 chips, 1 ms) ' if args.system == 'b3i' else ''}"
          f"{'BeiDou B2I (2046 chips, 1 ms) ' if args.system == 'b2i' else ''}"
          f"PRN {_prn_text(par.prns)}, Doppler {par.doppler_center:+.0f} Hz ±"
          f"{par.doppler_max/1000:g} kHz in {par.doppler_step:g} Hz steps ({n_dop} bins), "
          f"{par.ms} ms non-coherent …")
    res = acquire(iq, par, start_sample=start)
    print(f"  done in {res.compute_time:.1f} s")

    if args.refine:
        if res.offset_reliable:
            print(f"Refinement: remaining PRNs in the window {res.offset_hz:+.0f} Hz "
                  f"±{par.max_sat_doppler/1000:g} kHz with {args.refine} ms …")
            t0 = time.time()
            new = refine(res, iq, args.refine)
            print(f"  done in {time.time()-t0:.1f} s, newly found: "
                  f"{', '.join(map(str, new)) if new else 'none'}")
        else:
            print("Refinement skipped: crystal offset not reliably estimated (< 3 satellites).")
    print()
    _table(res)
    _truth_comparison(args, res)

    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump(res.as_dict(), fh, indent=2, ensure_ascii=False)
        print(f"\nResult saved: {args.json}")

    if args.plot or args.save:
        from . import plots
        prn = args.surface or (max(res.channels, key=lambda k: k.significance).prn)
        # recompute the correlation surface only for the chosen satellite (saves memory)
        raw = correlate_for(iq, par, [prn], surface_prns=[prn])
        res.surfaces[prn] = raw["surfaces"][prn]
        res.doppler_profile[prn] = raw["profile"][0]
        plots.acquisition(res, prn, args.save, args.plot)


def _prn_text(prns):
    prns = list(prns)
    if prns == list(range(prns[0], prns[-1] + 1)) and len(prns) > 2:
        return f"{prns[0]}–{prns[-1]}"
    return ",".join(map(str, prns))


def _sat_name(res, prn: int) -> str:
    return _sys_name(res.params.system, prn)


def _sys_name(system: str, prn: int) -> str:
    """Satellite name in tables: '  5', 'E11' or 'C30'."""
    if system == "galileo":
        return f"E{prn:02d}"
    if system == "beidou":
        return f"C{prn:02d}"
    if system == "b1i":
        return f"C{prn:02d}i"
    if system == "glonass":
        from .glonass import label
        return label(prn)
    if system == "l5":
        return f"G{prn:02d} L5"
    if system == "e5a":
        return f"E{prn:02d} E5a"
    if system == "b2a":
        return f"C{prn:02d} B2a"
    if system == "e5b":
        return f"E{prn:02d} E5b"
    if system == "b2b":
        return f"C{prn:02d} B2b"
    if system == "l2c":
        return f"G{prn:02d} L2C"
    if system == "b3i":
        return f"C{prn:02d} B3I"
    if system == "b2i":
        return f"C{prn:02d} B2I"
    if system == "g2":
        from .glonass import label
        return label(prn) + " G2"
    return f"{prn:3d}"


def _table(res):
    print(" PRN  peak/side  signif.  SNR[dB]  C/N0*[dB-Hz]  measured Doppler  sat Doppler  "
          "codephase[chips]  status")
    print(" ---  ---------  -------  -------  ------------  ----------------  -----------  "
          "----------------  ------")
    for k in sorted(res.channels, key=lambda k: -k.significance):
        sd = f"{k.sat_doppler:+8.0f} Hz" if k.sat_doppler is not None else "          -"
        cn0 = f"{k.cn0_dbhz:12.1f}" if k.detected else "           -"
        st = k.status + (" (refined)" if k.refined else "")
        if k.note:
            st += f" – {k.note}"
        print(f" {_sat_name(res, k.prn)}  {k.ratio:9.2f}  {k.significance:7.1f}  {k.snr_db:7.1f}  {cn0}  "
              f"{k.doppler:+13.0f} Hz  {sd}  {k.code_phase_chips:16.2f}  {st}")
    print()
    found = res.found()
    if found:
        print(f"Found: {len(found)} satellites: "
              f"{', '.join(_sat_name(res, k.prn).strip() for k in found)}")
        if res.offset_hz is not None:
            print(f"Common frequency offset (receiver oscillator): {res.offset_hz:+.0f} Hz "
                  f"≈ {res.offset_ppm:+.2f} ppm"
                  + ("" if res.offset_reliable else "  (uncertain)"))
        print("  sat Doppler = measured Doppler minus offset; about ±5 kHz is realistic.")
        print("  The offset is the median of the detections – accuracy about ±1–2 kHz, "
              "exact only with the position solution.")
        print(f"  Found means: peak/side peak ≥ {res.params.threshold:g} or "
              f"significance ≥ {res.params.z_threshold:g} σ.")
        print("  * C/N0 from the acquisition: rough estimate (rather 1–2 dB too low"
              + ("; Galileo/BeiDou 2–3 dB: narrow BOC peak between samples)." if
                 res.params.system in ("galileo", "beidou") else ")."))
    else:
        print("No satellites found above the threshold.")
        print("Tips: antenna with a clear view of the sky, bias tee on (-p 1)?, "
              "try --ms 100 or --refine 400, check the gain (gnsslab info), "
              "without TCXO --doppler 40000.")
    for h in res.notes:
        print(f"Note: {h}")


def _truth_comparison(args, res):
    """For synthetic files: comparison with the expected values from FILE.json."""
    meta_path = args.file + ".json"
    if args.no_truth or not os.path.isfile(meta_path):
        return
    try:
        with open(meta_path, encoding="utf-8") as fh:
            meta = json.load(fh)
        sats = meta["satellites"]
    except (OSError, ValueError, KeyError):
        return
    print(f"\nComparison with expected values from {meta_path} (synthetic recording):")
    print(f"  offset expected {meta['offset_hz']:+.0f} Hz, measured "
          + (f"{res.offset_hz:+.0f} Hz" if res.offset_hz is not None else "–"))
    print("   PRN   C/N0 true   found   ΔDoppler[Hz]   Δcodephase[chips]")
    true_prns = set()
    system = res.params.system
    code_len = {"galileo": 4092, "beidou": 10230}.get(system, 1023)
    for s in sats:
        if s.get("system", "gps") != system:
            continue
        true_prns.add(s["prn"])
        if s["prn"] not in [k.prn for k in res.channels]:
            continue
        k = res.channel(s["prn"])
        start_chips = res.start_sample * 1.023e6 / res.params.fs
        # advance the expected code phase to the start sample of the search window
        cp_true = (s["code_phase"] - start_chips * (1 + s["measured_doppler"] / F_L1)) % code_len
        dcp = (k.code_phase_chips - cp_true + code_len / 2) % code_len - code_len / 2
        print(f"   {s['prn']:3d}   {s['cn0']:9.1f}   {'yes' if k.ok else 'NO':>5}   "
              f"{k.doppler - s['measured_doppler']:+12.1f}   {dcp:+17.3f}")
    false = [k.prn for k in res.found() if k.prn not in true_prns]
    print(f"  false alarms: {', '.join(map(str, false)) if false else 'none'}")


# --------------------------------------------------------------------------- track

def _acq_for_tracking(args) -> dict:
    """Start values: from --acq JSON or by a separate (staged) acquisition."""
    from .acquisition import AcqParams, staged_search
    if args.acq:
        with open(args.acq, encoding="utf-8") as fh:
            return json.load(fh)
    print("No --acq file given: running the acquisition first …")
    if getattr(args, "system", "gps") == "galileo":
        from .galileo import acq_params
        par = acq_params(args.fs, ms=max(40, args.ms // 4 * 4), doppler_max=args.doppler,
                         doppler_center=_centre_offset(args))
    elif getattr(args, "system", "gps") == "beidou":
        from .beidou import acq_params as bds_acq_params
        par = bds_acq_params(args.fs, ms=max(80, args.ms // 10 * 10), doppler_max=args.doppler,
                             doppler_center=_centre_offset(args))
    elif getattr(args, "system", "gps") == "b1i":
        from .b1i import acq_params as b1i_acq_params
        par = b1i_acq_params(args.fs, ms=args.ms, doppler_max=args.doppler,
                             doppler_center=_centre_offset(args))
    elif getattr(args, "system", "gps") == "glonass":
        from .glonass import acq_params as glo_acq_params
        par = glo_acq_params(args.fs, ms=args.ms, doppler_max=args.doppler,
                             doppler_center=_centre_offset(args))
    elif getattr(args, "system", "gps") == "g2":
        from .g2 import acq_params as g2_acq_params
        par = g2_acq_params(args.fs, ms=args.ms, doppler_max=args.doppler,
                            doppler_center=_centre_offset(args))
    elif getattr(args, "system", "gps") == "l5":
        from .l5 import acq_params as l5_acq_params
        par = l5_acq_params(args.fs, ms=args.ms, doppler_max=args.doppler,
                            doppler_center=_centre_offset(args))
    elif getattr(args, "system", "gps") == "e5a":
        from .e5a import acq_params as e5a_acq_params
        par = e5a_acq_params(args.fs, ms=args.ms, doppler_max=args.doppler,
                             doppler_center=_centre_offset(args))
    elif getattr(args, "system", "gps") == "b2a":
        from .b2a import acq_params as b2a_acq_params
        par = b2a_acq_params(args.fs, ms=args.ms, doppler_max=args.doppler,
                             doppler_center=_centre_offset(args))
    elif getattr(args, "system", "gps") in E5B_BAND:
        from . import b2b, b2i, e5b
        par = {"e5b": e5b, "b2b": b2b, "b2i": b2i}[args.system].acq_params(
            args.fs, ms=args.ms, doppler_max=args.doppler, doppler_center=_centre_offset(args))
    elif getattr(args, "system", "gps") == "b3i":
        from .b3i import acq_params as b3i_acq_params
        par = b3i_acq_params(args.fs, ms=args.ms, doppler_max=args.doppler,
                             doppler_center=_centre_offset(args))
    elif getattr(args, "system", "gps") == "l2c":
        from .l2c import acq_params as l2c_acq_params
        par = l2c_acq_params(args.fs, ms=max(100, args.ms), doppler_max=args.doppler,
                             doppler_center=_centre_offset(args))
    else:
        par = AcqParams(fs=args.fs, ms=args.ms, doppler_max=args.doppler,
                        doppler_center=_centre_offset(args))
    shared = getattr(args, "_shared", None)
    # Galileo and BeiDou take over the offset of the GPS search of the same recording
    # (same oscillator); otherwise the stored clock drift of the last fix is the start value
    known = shared if shared and par.system in ("galileo", "beidou") else {}
    if shared and par.system in ("e5a", "b2a", "b2b", "b2i"):   # after the L5 or E5b search: same carrier
        known = shared
    if shared and par.system == "b1i":            # same oscillator, other carrier
        from .b1i import F_CARRIER
        known = dict(shared, offset_hz=shared["offset_hz"] * F_CARRIER / F_L1)
    if not known and not getattr(args, "no_stored_drift", False):
        from . import drift
        known, note = drift.for_recording(args.file, getattr(args, "format", "int8"))
        if note and not getattr(args, "_drift_noted", False):
            print("  " + note)
            args._drift_noted = True
        if known and par.system in ("glonass",) + OWN_BANDS:   # stored at L1: scale
            from .glonass import F_CENTER
            f_band = F_CENTER if par.system == "glonass" else par.carrier
            known = dict(known, offset_hz=known["offset_hz"] * f_band / F_L1)
    try:
        res, _iq = staged_search(args.file, args.format, par, skip_ms=args.skip,
                                 refine_ms=args.refine, long_ms=args.long_ms, **known)
    except ValueError as e:
        sys.exit(str(e))
    if shared is not None and par.system in ("gps", "l5", "e5b") and res.offset_reliable:
        shared.update(offset_hz=res.offset_hz, offset_source="the E5b search"
                      if par.system == "e5b" else "the GPS search")
    if known and res.offset_hz == known["offset_hz"]:
        print(f"  frequency offset {known['offset_hz']:+.0f} Hz taken over from "
              f"{known['offset_source']}")
    elif known:
        print(f"  stored frequency offset {known['offset_hz']:+.0f} Hz does not fit the "
              f"detections – estimated {res.offset_hz:+.0f} Hz from this search")
    print(f"  found: {', '.join(_sat_name(res, k.prn).strip() for k in res.found()) or 'none'} "
          f"({res.compute_time:.1f} s)")
    return res.as_dict()


def _track_table(tracks):
    print(" PRN  dur.[s]  bit/sec.  PLL from[s]  C/N0[dB-Hz]  lock frac.  "
          "Doppler start→end [Hz]  rate[Hz/s]  status")
    print(" ---  -------  --------  -----------  -----------  ----------  "
          "----------------------  ----------  ------")
    for tr in tracks:
        z = tr.summary()
        name = _sys_name(tr.system, tr.prn)
        if not z.get("code_periods"):
            print(f" {name}  {'–':>7}  {tr.status}")
            continue
        cn0 = f"{z['cn0_mean_dbhz']:11.1f}" if z["cn0_mean_dbhz"] is not None else "          –"
        rate = f"{z['doppler_rate_hz_s']:+10.2f}" if z["doppler_rate_hz_s"] is not None else "         –"
        pll = f"{z['pll_from_s']:11.2f}" if z["pll_from_s"] is not None else "          –"
        bb = f"{z['bit_boundary']:8d}" if z["bit_boundary"] is not None else "       –"
        print(f" {name}  {z['duration_s']:7.2f}  {bb}  {pll}  {cn0}  "
              f"{100*z['lock_fraction']:8.1f} %  {z['doppler_start_hz']:+10.0f} → "
              f"{z['doppler_end_hz']:+8.0f}  {rate}  {tr.status}")
    print("\n  bit/sec.: GPS bit boundary (code period mod 20), Galileo secondary code "
          "alignment (mod 25), BeiDou (mod 1800 = 18 s frame), GLONASS meander (mod 20).")
    print("  lock fraction: share of time in PLL mode with lock indicator > threshold.")
    print("  The Doppler rate of real satellites is about −1 … +1 Hz/s "
          "(plus drift of the receiver oscillator).")


def _compute_tracks(args):
    band = _l5_band(getattr(args, "system", "gps"))
    if len(band) > 1:                                    # one L5 band file, several systems
        if args.acq:
            sys.exit(f"--system {args.system} runs its own acquisitions – leave out --acq.")
        tracks, shared, par = [], {}, None
        for system in band:
            print(f"=== {SYSTEM_NAMES[system]} ===")
            t, p = _compute_tracks(argparse.Namespace(**{**vars(args), "system": system,
                                                        "_shared": shared, "b1i": None,
                                                        "_optional": True}))
            tracks += t
            par = par or p
        if not tracks:
            sys.exit("No satellites to track (acquisition found nothing).")
        return tracks, par
    if getattr(args, "system", "gps") in ("both", "all"):
        if args.acq:
            sys.exit(f"--system {args.system} runs its own acquisitions – leave out --acq.")
        tracks, shared = [], {}       # the GPS search hands its frequency offset on
        systems = ("gps", "galileo") + (("beidou",) if args.system == "all" else ())
        par = None
        for system in systems:
            print(f"=== {SYSTEM_NAMES[system]} ===")
            t, p = _compute_tracks(argparse.Namespace(**{**vars(args), "system": system,
                                                        "_shared": shared, "b1i": None,
                                                        "_optional": system != "gps"}))
            tracks += t
            par = par or p
        if not tracks:
            sys.exit("No satellites to track (acquisition found nothing).")
        if getattr(args, "b1i", None):
            tracks += _b1i_tracks(args, shared)
        return tracks, par
    if getattr(args, "b1i", None):
        tracks, par = _compute_tracks(argparse.Namespace(**{**vars(args), "b1i": None,
                                                           "_shared": {}}))
        return tracks + _b1i_tracks(args, getattr(args, "_shared", {})), par
    from .tracking import TrackParams, starts_from_acq, track_all
    _check_file(args.file)
    _glonass_file_defaults(args)
    acq = _acq_for_tracking(args)
    starts = starts_from_acq(acq, args.prn)
    if not starts:
        if getattr(args, "_optional", False):
            print("  none found – continuing without this system")
            return [], None
        sys.exit("No satellites to track (acquisition found nothing).")
    par = TrackParams(fs=args.fs, fmt=args.format, duration=args.duration, coh_ms=args.coh_ms,
                      pilot=not getattr(args, "no_pilot", False),
                      bn_pll=args.bn_pll, bn_dll=args.bn_dll, bn_fll=args.bn_fll,
                      correlator_spacing=args.correlator_spacing)
    gal = starts[0].system in ("galileo", "beidou", "b1i", "glonass") + OWN_BANDS
    names = ", ".join(_sys_name(s.system, s.prn).strip() for s in starts)
    print(f"Tracking {SYSTEM_NAMES[starts[0].system] + ' ' + names if gal else 'PRN ' + names}"
          + (f" for {args.duration:g} s" if args.duration else " to the end of the file")
          + (f" (pilot PLL {par.bn_pll:g} Hz, 20 ms coherent, BOC DLL {par.bn_dll:g} Hz, "
             "spacing 0.2 chip) …" if gal and starts[0].system not in ("glonass",) + OWN_BANDS
             else
             f" (PLL {par.bn_pll:g} Hz, "
             f"{min(par.coh_ms, {'b2a': 5, 'e5b': 4, 'b2b': 1}.get(starts[0].system, 20))} ms coherent, "
             f"DLL {par.bn_dll:g} Hz) …"))
    t0 = time.time()

    def progress(tr):
        ms = len(tr) * {"galileo": 4, "beidou": 10}.get(tr.system, 1)
        print(f"  {tr.name:>6}: {ms} ms in {tr.compute_time:.1f} s – {tr.status}")

    tracks = track_all(args.file, starts, par, processes=args.processes, progress=progress)
    print(f"  total {time.time() - t0:.1f} s\n")
    return tracks, par


def _b1i_tracks(args, shared) -> list:
    """B1I tracks from the B1I band file of the same wideband recording (--b1i).

    'gnsslab split' gives both band files the same sample clock, so the B1I
    samples count on the same time line as those of the main file."""
    _check_file(args.b1i)
    print(f"=== BeiDou B1I ({args.b1i}) ===")
    t, _par = _compute_tracks(argparse.Namespace(
        **{**vars(args), "file": args.b1i, "system": "b1i", "fc": F_L1, "acq": None,
           "_shared": shared, "b1i": None, "prn": None}))
    return t


def cmd_track(args):
    from .tracking import save
    tracks, par = _compute_tracks(args)
    _track_table(tracks)
    if args.npz:
        save(args.npz, tracks, par, args.file)
        print(f"\nTracks saved: {args.npz}")
    _track_plot(args, tracks)


def _track_plot(args, tracks):
    if not (args.plot or args.save):
        return
    from . import plots
    if args.channel:
        tr = next((s for s in tracks if s.prn == args.channel), None)
        if tr is None:
            sys.exit(f"PRN {args.channel} was not tracked.")
        plots.tracking_channel(tr, args.save, args.plot)
    else:
        plots.tracking_overview(tracks, args.save, args.plot)


def cmd_trackplot(args):
    from .tracking import load
    _check_file(args.tracks)
    tracks, meta = load(args.tracks)
    print(f"Tracks from {args.tracks} (source {meta.get('source')}):\n")
    _track_table(tracks)
    if not (args.plot or args.save):
        args.plot = True
    _track_plot(args, tracks)


# --------------------------------------------------------------------------- nav

def _nav_table(channels):
    from .navigation import gps_time_text
    print(" PRN   bits  subframes        words ok  week   first transmit time (subframe start)  status")
    print(" ---  -----  ---------------  --------  -----  ------------------------------------  ------")
    for k in channels:
        ids = " ".join(str(sf.id) + ("" if sf.ok else "*") for sf in k.subframes) or "–"
        w = f"{k.words - k.parity_errors}/{k.words}" if k.words else "–"
        tm = k.time_mark()
        t = gps_time_text(k.week, tm["tow_s"]) if tm else "–"
        week = str(k.week) if k.week is not None else "–"
        print(f" {k.prn:3d}  {len(k.stream):5d}  {ids:15s}  {w:>8s}  {week:>5s}  {t:36s}  {k.note}")
    print("\n  * = subframe incomplete (end of file) or with parity errors.")


def _nav_details(channels):
    from .navigation import FIELDS_IONO_UTC, FIELDS_SF, clock_correction
    units = {n: t[4] for tab in list(FIELDS_SF.values()) + [FIELDS_IONO_UTC] for n, t in tab.items()}
    for k in channels:
        tm = k.time_mark()
        if tm:
            print(f"\nPRN {k.prn}: bit {tm['bit']} (sample {tm['sample']:.1f}) was transmitted at "
                  f"GPS time {tm['tow_s']:.0f} s of week.")
        if k.ephemeris:
            e = k.ephemeris
            print(f"  ephemeris (IODE {e['iode']}, t_oe {e['toe']:.0f} s, health {e['health']}):")
            for name, value in e.items():
                if name in units:
                    print(f"    {name:12s} {value: .12g} {units[name]}")
            if tm:
                print(f"  clock correction Δt_SV at the time mark: "
                      f"{clock_correction(e, tm['tow_s']) * 1e6:+.3f} µs")
        if k.iono_utc:
            print("  ionosphere/UTC (subframe 4, page 18): "
                  + ", ".join(f"{n}={v:.4g}" for n, v in k.iono_utc.items()))
        first = next((c for c in channels if getattr(c, "gps_blocks", None) == getattr(k, "gps_blocks", None)), k)
        if getattr(k, "gps_blocks", None) and k is first:          # every satellite sends the same
            groups = {}
            for prn, b in sorted(k.gps_blocks.items()):
                groups.setdefault(b, []).append(f"G{prn:02d}")
            print("  satellite types (subframe 4, page 25): "
                  + "; ".join(f"{b}: {' '.join(v)}" for b, v in sorted(groups.items())))


def _nav_truth(args, channels):
    """Comparison with the scenario of a synthetic file."""
    path = args.file + ".json"
    if not os.path.exists(path):
        return
    from .navigation import example_ephemeris
    with open(path, encoding="utf-8") as fh:
        sz = json.load(fh)
    print("\nComparison with the expected values of the synthetic file:")
    for k in channels:
        sat = next((x for x in sz["satellites"] if x["prn"] == k.prn), None)
        if sat is None or sat.get("nav_tow_s") is None:
            continue
        lines = []
        tm = k.time_mark()
        if k.week is not None:
            lines.append("week " + ("ok" if k.week == sat["nav_week"] else f"WRONG ({k.week})"))
        if tm:
            # transmit time must lie within the file (bit 0 = nav_tow_s)
            t_rel = tm["tow_s"] - sat["nav_tow_s"]
            lines.append("transmit time " + ("ok" if 0 <= t_rel <= sz["duration_s"] + 0.1
                                             else f"WRONG ({t_rel:+.2f} s)"))
        if k.ephemeris:
            true = example_ephemeris(k.prn, k.ephemeris["toe"], sat["nav_week"])
            dev = [n for n in ("sqrt_a", "e", "i0", "omega0", "omega", "m0", "af0")
                   if abs(k.ephemeris[n] - true[n]) > 1e-6 * max(1.0, abs(true[n]))]
            lines.append("ephemeris ok" if not dev else "ephemeris deviates: " + ", ".join(dev))
        print(f"  PRN {k.prn:2d}: " + ("; ".join(lines) if lines else "nothing decoded"))


def _tracks_and_nav(args):
    from .navigation import decode, reference_from_file
    if args.tracks:
        from .tracking import load
        _check_file(args.tracks)
        tracks, meta = load(args.tracks)
        print(f"Tracks from {args.tracks} (source {meta.get('source')})")
        source = meta.get("source") or args.file
    else:
        tracks, _par = _compute_tracks(args)
        source = args.file
    if args.prn:
        tracks = [tr for tr in tracks if tr.prn in args.prn]
    want = getattr(args, "system", "gps")
    if args.tracks and want not in ("both", "all"):
        keep = _l5_band(want) or (want,)
        tracks = [tr for tr in tracks if tr.system in keep]
    t0 = time.time()
    from . import bcnav1, inav
    gps = [tr for tr in tracks if tr.system not in ("galileo", "beidou")]
    gal = [tr for tr in tracks if tr.system == "galileo"]
    bds = [tr for tr in tracks if tr.system == "beidou"]
    b1 = [tr for tr in tracks if tr.system == "b1i"]
    glo = [tr for tr in gps if tr.system in ("glonass", "g2")]
    l5t = [tr for tr in gps if tr.system == "l5"]
    e5t = [tr for tr in gps if tr.system == "e5a"]
    b2t = [tr for tr in gps if tr.system == "b2a"]
    e5b_t = [tr for tr in gps if tr.system == "e5b"]
    b2b_t = [tr for tr in gps if tr.system == "b2b"]
    l2t = [tr for tr in gps if tr.system == "l2c"]
    b3t = [tr for tr in gps if tr.system in ("b3i", "b2i")]
    gps = [tr for tr in gps if tr.system not in ("b1i", "glonass") + OWN_BANDS]
    from . import bcnav2, bcnav3, cnav, d1nav, fnav, gnav
    channels = decode(gps, reference_from_file(source)) + inav.decode(gal) + bcnav1.decode(bds) \
        + d1nav.decode(b1) + gnav.decode(glo) + cnav.decode(l5t) + fnav.decode(e5t) \
        + bcnav2.decode(b2t) + inav.decode(e5b_t) + bcnav3.decode(b2b_t) + cnav.decode(l2t) \
        + d1nav.decode(b3t)
    return tracks, channels, source, time.time() - t0


SYSTEM_NAMES = {"gps": "GPS", "galileo": "Galileo", "beidou": "BeiDou", "b1i": "BeiDou B1I",
                "glonass": "GLONASS", "l5": "GPS L5", "e5a": "Galileo E5a",
                "b2a": "BeiDou B2a", "e5b": "Galileo E5b", "b2b": "BeiDou B2b",
                "l2c": "GPS L2C", "b3i": "BeiDou B3I", "g2": "GLONASS G2",
                "b2i": "BeiDou B2I"}


def _e5b_band_report(channels, source, args) -> None:
    """Tables of the I/NAV pages on E5b and the B-CNAV3 frames on B2b (stage 14)."""
    from .navigation import gps_time_text
    from . import bcnav3, inav
    print(" Sat      symbols  messages                            first one at (GPS / GST)"
          "      status")
    print(" -------  -------  ----------------------------------  ----------------------------"
          "  ------")
    for k in channels:
        gal = k.system == "e5b"
        if gal:
            good = [p for p in k.pages if p.crc_ok]
            ts = f"{len(good)}/{len(k.pages)} pages, words " + \
                " ".join(map(str, sorted({p.word_type for p in good})))
        else:
            ts = f"{len(k.frames)}/{len(k.frames) + k.failed} frames, types " + \
                " ".join(f"{t}×{n}" for t, n in sorted(k.counts().items()))
        tm = k.time_mark()
        off = inav.GST_WEEK_OFFSET if gal else bcnav3.BDT_WEEK_OFFSET
        t = gps_time_text(k.week + off, tm["tow_s"]) if tm and k.week is not None \
            else (f"TOW {tm['tow_s']:.0f} s" if tm else "–")
        print(f" {_sys_name(k.system, k.prn)}  {k.symbols:7d}  {ts[:34]:34s}  {t:28s}  {k.note}")
    print("\n  E5b: symbols of 4 ms (CS4 wiped), pages of 2 s (I/NAV as on E1-B). B2b: symbols "
          "of 1 ms,\n  frames of 1 s with LDPC(162,81) and CRC-24Q; types: "
          + ", ".join(f"{t} {n}" for t, n in bcnav3.NAMES.items()))
    for k in channels:
        e = k.ephemeris
        if not e:
            continue
        gd = f"BGD(E1,E5b) {e['bgd_e1e5b'] * 1e9:+.2f} ns (× {inav.E5B_BGD_FACTOR:.3f} for E5b)" \
            if k.system == "e5b" else f"TGD B2bI {e['tgd_b2bi'] * 1e9:+.2f} ns"
        print(f"\n{_sys_name(k.system, k.prn)}: "
              + (f"IODnav {e['iodnav']:.0f}, " if k.system == "e5b" else "")
              + f"t_oe {e['toe']:.0f} s, A {e['sqrt_a'] ** 2 / 1e3:.3f} km, e {e['e']:.5f}, "
              f"i0 {e['i0'] * 180 / inav.PI:.3f}°, health {e['health']:.0f}")
        print(f"    clock af0 {e['af0'] * 1e6:+.3f} µs, af1 {e['af1']:+.3e}, {gd}")
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump({"stage": "navigation", "system": "e5b+b2b", "source": source,
                       "channels": [k.as_dict() for k in channels]}, fh, indent=2,
                      ensure_ascii=False, default=float)
        print(f"\nResult saved: {args.json}")


def _bcnav2_report(channels, source, args) -> None:
    """Table of the decoded B-CNAV2 frames on B2a (stage 10)."""
    from .navigation import gps_time_text
    from . import bcnav2
    print(" Sat      symbols  frames (message types)              first frame start (GPS)"
          "       status")
    print(" -------  -------  ----------------------------------  ----------------------------"
          "  ------")
    for k in channels:
        ts = " ".join(str(f.fields["mt"]) for f in k.frames) or "–"
        tm = k.time_mark()
        t = gps_time_text(k.week + bcnav2.BDT_WEEK_OFFSET, tm["tow_s"]) \
            if tm and k.week is not None else (f"TOW {tm['tow_s']:.0f} s" if tm else "–")
        print(f" C{k.prn:02d} B2a  {k.symbols:7d}  {ts[:34]:34s}  {t:28s}  {k.note}")
    print("\n  Symbols are 5 ms (secondary code 00010 wiped); frames of 3 s with preamble, "
          "LDPC(96,48) and CRC-24Q. Types: "
          + ", ".join(f"{t} {n}" for t, n in bcnav2.NAMES.items()))
    for k in channels:
        e = k.ephemeris
        if not e:
            continue
        print(f"\nC{k.prn:02d} B2a: IODE {e['iode']:.0f}, IODC {e['iodc']:.0f}, "
              f"t_oe {e['toe']:.0f} s, A {e['sqrt_a'] ** 2 / 1e3:.3f} km, e {e['e']:.5f}, "
              f"i0 {e['i0'] * 180 / bcnav2.b1.PI:.3f}°, health {e['health']:.0f}")
        print(f"    clock af0 {e['af0'] * 1e6:+.3f} µs, af1 {e['af1']:+.3e}, "
              f"TGD B2ap {e['tgd_b2ap'] * 1e9:+.2f} ns, ISC B2ad {e['isc_b2ad'] * 1e9:+.2f} ns")
    g = next((k.bgto[1] for k in channels if 1 in k.bgto), None)
    if g:
        print(f"\n  BGTO GPS (type 33): A0 {g['a0'] * 1e9:+.2f} ns, A1 {g['a1']:+.2e}, "
              f"t0 {g['t0']:.0f} s, WN0 {g['wn0']:.0f}")
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump({"stage": "navigation", "system": "b2a", "source": source,
                       "channels": [k.as_dict() for k in channels]}, fh, indent=2,
                      ensure_ascii=False, default=float)
        print(f"\nResult saved: {args.json}")


def _fnav_report(channels, source, args) -> None:
    """Table of the decoded F/NAV pages on E5a (stage 10)."""
    from .navigation import gps_time_text
    from .inav import GST_WEEK_OFFSET
    from . import fnav
    print(" Sat      symbols  pages (type, * = CRC error)         first page start (GST)"
          "        status")
    print(" -------  -------  ----------------------------------  ----------------------------"
          "  ------")
    for k in channels:
        ts = " ".join(f"{p.page_type}{'' if p.crc_ok else '*'}" for p in k.pages) or "–"
        tm = k.time_mark()
        t = gps_time_text(k.week + GST_WEEK_OFFSET, tm["tow_s"]).replace(" GPS", " GST") \
            if tm and k.week is not None else (f"TOW {tm['tow_s']:.0f} s" if tm else "–")
        print(f" E{k.prn:02d} E5a  {k.symbols:7d}  {ts[:34]:34s}  {t:28s}  {k.note}")
    print("\n  Symbols are 20 ms (CS20 wiped); pages of 10 s with a valid CRC-24Q. Types: "
          + ", ".join(f"{t} {fnav.NAMES[t]}" for t in (1, 2, 3, 4, 5, 6)))
    for k in channels:
        e = k.ephemeris
        if not e:
            continue
        print(f"\nE{k.prn:02d} E5a: IODnav {e['iodnav']:.0f}, t_oe {e['toe']:.0f} s, "
              f"A {e['sqrt_a'] ** 2 / 1e3:.3f} km, e {e['e']:.5f}, "
              f"i0 {e['i0'] * 180 / fnav.PI:.3f}°, E5a health {e['e5a_hs']:.0f}, "
              f"validity {e['e5a_dvs']:.0f}")
        print(f"    clock af0 {e['af0'] * 1e6:+.3f} µs, af1 {e['af1']:+.3e}, "
              f"BGD(E1,E5a) {e['bgd_e1e5a'] * 1e9:+.2f} ns (× {fnav.BGD_FACTOR:.3f} for E5a)")
    g = next((k.ggto for k in channels if k.ggto), None)
    if g:
        print(f"\n  GGTO (page 4): A0G {g['a0g'] * 1e9:+.2f} ns, A1G {g['a1g']:+.2e}, "
              f"t0G {g['t0g']:.0f} s, WN0G {g['wn0g']:.0f}")
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump({"stage": "navigation", "system": "e5a", "source": source,
                       "channels": [k.as_dict() for k in channels]}, fh, indent=2,
                      ensure_ascii=False, default=float)
        print(f"\nResult saved: {args.json}")


def _cnav_report(channels, source, args) -> None:
    """Table of the decoded CNAV messages on L5 (stage 10) or L2C (stage 15)."""
    from .navigation import gps_time_text
    from . import cnav
    l2 = channels[0].system == "l2c"
    print(" Sat     symbols  messages (type)                     first message start (GPS)"
          "   status")
    print(" ------  -------  ----------------------------------  ----------------------------"
          "   ------")
    for k in channels:
        ts = " ".join(str(m.mt) for m in k.messages) or "–"
        tm = k.time_mark()
        t = gps_time_text(k.week, tm["tow_s"]) if tm and k.week is not None else \
            (f"TOW {tm['tow_s']:.0f} s" if tm else "–")
        print(f" {_sys_name(k.system, k.prn)}  {k.symbols:7d}  {ts[:34]:34s}  {t:28s}   {k.note}")
    print("\n  " + ("Symbols are 20 ms (CM); messages of 12 s" if l2 else
                    "Symbols are 10 ms (NH10 wiped); messages of 6 s") + " with a valid CRC-24Q. "
          "Types: " + ", ".join(f"{t} {cnav.NAMES[t]}" for t in (10, 11, 30)))
    for k in channels:
        e = k.ephemeris
        if not e:
            continue
        a = cnav.A_REF + e["delta_a"]
        print(f"\n{_sys_name(k.system, k.prn)}: week {e['week']}, t_oe {e['toe']:.0f} s, A {a / 1e3:.3f} km, "
              f"e {e['e']:.5f}, i0 {e['i0'] * 180 / cnav.PI:.3f}°, {'L2' if l2 else 'L5'} health {e['health']}")
        print(f"    clock af0 {e['af0'] * 1e6:+.3f} µs, af1 {e['af1']:+.3e}, "
              f"T_GD {e['tgd'] * 1e9:+.2f} ns, "
              + (f"ISC_L2C {e['isc_l2c'] * 1e9:+.2f} ns" if l2 else
                 f"ISC_L5I5 {e['isc_l5i5'] * 1e9:+.2f} ns"))
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump({"stage": "navigation", "system": channels[0].system, "source": source,
                       "channels": [k.as_dict() for k in channels]}, fh, indent=2,
                      ensure_ascii=False, default=float)
        print(f"\nResult saved: {args.json}")


def _glonass_report(channels, source, args) -> None:
    """Table of the decoded GLONASS strings (G1, stage 9; G2, stage 21)."""
    from .navigation import gps_time_text
    from .gnav import clock_correction
    print(" chan.  symbols  strings (m)                         week   first string start "
          "(GPS time)        status")
    print(" -----  -------  ----------------------------------  -----  "
          "-------------------------------  ------")
    for k in channels:
        ms = " ".join(str(s.m) + ("'" if s.corrected else "") for s in k.strings) or "–"
        tm = k.time_mark()
        t = gps_time_text(k.week, tm["tow_s"]) if tm and k.week is not None else "–"
        w = str(k.week) if k.week is not None else "–"
        print(f" {_sys_name(k.system, k.prn):>5}  {k.bits:7d}  {ms[:34]:34s}  {w:>5}  {t:31s}  {k.note}")
    print("\n  ' = one bit corrected by the Hamming code. Symbols are 10 ms (meander halves).")
    k5 = next((k for k in channels if k.tau_c is not None), None)
    if k5 is not None:
        print(f"  string 5: τc (GLONASS − UTC(SU)) {k5.tau_c * 1e9:+.1f} ns, "
              f"τGPS (fraction of GPS − GLONASS) {k5.tau_gps * 1e9:+.1f} ns")
    alm = {}
    for k in channels:
        alm.update(k.almanac)
    if alm:
        print(f"  almanac (strings 6–15) of {len(alm)} satellites: "
              + ", ".join(f"slot {n} → {a['channel']:+d}" + ("" if a["health"] == 0 else " (!)")
                          for n, a in sorted(alm.items())))
    for k in channels:
        e = k.ephemeris
        if not e:
            continue
        print(f"\n{_sys_name(k.system, k.prn)} (slot {e['slot']}): state vector at tb = {e['tb'] / 60:.0f} min "
              f"(PZ-90.02), day NT {e['nt']} of the 4-year interval N4 {e['n4']}")
        print(f"    velocity {e['vx']:+.3f} {e['vy']:+.3f} {e['vz']:+.3f} m/s, "
              f"radius {sum(e[q] ** 2 for q in 'xyz') ** 0.5 / 1e3:.1f} km")
        print(f"    clock τn {e['tau'] * 1e6:+.3f} µs, γn {e['gamma']:+.3e}, "
              f"Δτn {e['dtau'] * 1e9:+.2f} ns, health {e['health']}, age En {e['en']} d")
        if k.time_mark():
            print(f"    clock correction at the string start: "
                  f"{clock_correction(e, k.time_mark()['tow_s']) * 1e6:+.3f} µs")
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump({"stage": "navigation", "system": channels[0].system if channels else "glonass", "source": source,
                       "channels": [k.as_dict() for k in channels]}, fh, indent=2,
                      ensure_ascii=False)
        print(f"\nResult saved: {args.json}")


def _d1_report(channels, source, args) -> None:
    """Table of the decoded BeiDou D1 subframes (B1I, stage 7 step 7; B3I, stage 19;
    B2I, stage 22)."""
    from .d1nav import BDT_WEEK_OFFSET
    from .navigation import gps_time_text
    print(" Sat   bits  subframes            first BDT time             status")
    print(" ----  ----  -------------------  -------------------------  ------")
    for k in channels:
        ids = " ".join(str(f.fra_id) for f in k.subframes[:10]) + \
            (" …" if len(k.subframes) > 10 else "")
        sow = next((f.sow for f in k.subframes), None)
        week = None if k.week is None else k.week + BDT_WEEK_OFFSET
        t = gps_time_text(week, sow).replace(" GPS", " BDT") if sow is not None else "–"
        mark = "i" if k.system == "b1i" else " "
        print(f" C{k.prn:02d}{mark} {k.bits:5d}  {ids or '–':19s}  {t:25s}  {k.note}")
    print("\n  One subframe = 6 s, one frame (SF1–5) = 30 s; SF1–3 ephemeris and clock, "
          "SF4/5 almanac, SF5 page 10 UTC.")
    from .b1i import is_geo
    if any(is_geo(k.prn) for k in channels):
        from .d2nav import BETA_NOTE
        from .d2nav import corrections_from
        print(f"  GEO (C01–C05, C59–C63): {BETA_NOTE}; frame 3 s, subframe 1 in 10 pages "
              "(own orbit), subframes 2–5 corrections and ionosphere grid.")
        d2 = corrections_from(channels)
        if d2 is not None:
            print("  " + d2.summary())
    for k in channels:
        e = k.ephemeris
        if not e:
            continue
        print(f"\n {_sys_name(k.system, k.prn)}: {'GEO, D2 – BETA' if e.get('geo') else 'MEO/IGSO'}, "
              f"AODE {e['iode']}, "
              f"toe {e['toe']:.0f} s, √A {e['sqrt_a']:.3f} √m, e {e['e']:.5f}, "
              f"i0 {np.degrees(e['i0']):.2f}°, clock a0 {e['af0'] * 1e6:+.3f} µs, "
              f"TGD{2 if k.system == 'b2i' else 1} {e['tgd2' if k.system == 'b2i' else 'tgd1'] * 1e9:+.2f} ns"
              f"{' (not used: the clock refers to B3I)' if k.system == 'b3i' else ''}, health {e['health']}")
    u = next((k.utc for k in channels if getattr(k, "utc", None)), None)
    if u:
        print(f"\nBDT − UTC: {u['dt_ls']:.0f} s leap seconds (GPS − UTC = {u['dt_ls'] + 14:.0f} s), "
              f"A0 {u['a0_utc'] * 1e9:+.2f} ns")
    hea = {sv: v for k in channels for sv, v in k.hea.items()}
    if hea:
        from .d1nav import hea_summary
        print(f"\nHealth from the almanac: {hea_summary(hea)}")
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump({"stage": "navigation", "system": channels[0].system, "source": source,
                       "channels": [k.as_dict() for k in channels]}, fh, indent=2,
                      ensure_ascii=False, default=float)
        print(f"\nResult saved: {args.json}")


def _bcnav1_report(channels, source, args) -> None:
    """Table of the decoded BeiDou B-CNAV1 frames (stage 7)."""
    from .bcnav1 import BDT_WEEK_OFFSET
    from .navigation import gps_time_text
    print(" Sat  symbols  frames  SF2 ok  SF3 ok  pages        first BDT time"
          "              status")
    print(" ---  -------  ------  ------  ------  -----------  "
          "-------------------------  ------")
    for k in channels:
        n = len(k.frames)
        pages = " ".join(str(f.sf3["page"]) if f.sf3_ok else "*" for f in k.frames[:8])
        sow = next((f.sow for f in k.frames if f.sow is not None), None)
        week = None if k.week is None else k.week + BDT_WEEK_OFFSET
        t = gps_time_text(week, sow).replace(" GPS", " BDT") if sow is not None else "–"
        print(f" C{k.prn:02d}  {k.symbols:7d}  {n:6d}  {sum(f.sf2_ok for f in k.frames):3d}/{n:<2d}  "
              f"{sum(f.sf3_ok for f in k.frames):3d}/{n:<2d}  {pages or '–':11s}  {t:25s}  {k.note}")
    print("\n  One frame = 18 s. SF2: ephemeris and clock; SF3 pages: 1 ionosphere/UTC, "
          "2 reduced almanac, 3 EOP/BGTO, 4 midi almanac; * = CRC error.")
    for k in channels:
        e = k.ephemeris
        if not e:
            continue
        kind = {1: "GEO", 2: "IGSO", 3: "MEO"}.get(e["sat_type"], "?")
        print(f"\n C{k.prn:02d}: {kind}, IODE {e['iode']}, toe {e['toe']:.0f} s, "
              f"ΔA {e['delta_a']:+.1f} m, e {e['e']:.5f}, i0 {np.degrees(e['i0']):.2f}°, "
              f"clock a0 {e['af0'] * 1e6:+.3f} µs, TGD(B1Cp) {e['tgd_b1cp'] * 1e9:+.2f} ns, "
              f"health {e['health']}")
    names = {1: "GPS", 2: "Galileo", 3: "GLONASS"}
    shown = set()
    for k in channels:
        for gid, b in k.bgto.items():
            if gid in shown:
                continue
            shown.add(gid)
            print(f"\nBDT − {names.get(gid, gid)} time offset (BGTO, beyond the "
                  f"{'14 s' if gid == 1 else 'integer seconds'}): A0 {b['a0'] * 1e9:+.2f} ns, "
                  f"A1 {b['a1'] * 1e15:+.3f} fs/s")
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump({"stage": "navigation", "system": "beidou", "source": source,
                       "channels": [k.as_dict() for k in channels]}, fh, indent=2,
                      ensure_ascii=False, default=float)
        print(f"\nResult saved: {args.json}")


def _inav_report(channels, source, args) -> None:
    from .navigation import gps_time_text
    from .inav import GST_WEEK_OFFSET
    print(" Sat  symbols  pages  CRC ok  words                          first GST time"
          "                status")
    print(" ---  -------  -----  ------  -----------------------------  "
          "-------------------------  ------")
    for k in channels:
        words = " ".join(str(p.word_type) + ("" if p.crc_ok else "*") for p in k.pages[:14]) \
            + (" …" if len(k.pages) > 14 else "")
        tm = k.time_mark()
        week = None if k.week is None else k.week + GST_WEEK_OFFSET
        t = gps_time_text(week, tm["tow_s"]).replace(" GPS", " GST") if tm else "–"
        ok = f"{len(k.pages) - k.crc_errors}/{len(k.pages)}"
        print(f" E{k.prn:02d}  {k.symbols:7d}  {len(k.pages):5d}  {ok:>6}  {words or '–':29s}  "
              f"{t:25s}  {k.note}")
    print("\n  * = CRC error. Words: 1–4 ephemeris, 5 ionosphere/health/time, 6 UTC, "
          "0 time, 10 GPS–Galileo offset.")
    for k in channels:
        e = k.ephemeris
        if not e:
            continue
        print(f"\n E{k.prn:02d}: IODnav {e['iodnav']}, t0e {e['toe']:.0f} s, √A {e['sqrt_a']:.3f} √m "
              f"(a = {e['sqrt_a'] ** 2 / 1000:.0f} km), e {e['e']:.5f}, "
              f"i0 {np.degrees(e['i0']):.2f}°, clock a_f0 {e['af0'] * 1e6:+.3f} µs, "
              f"BGD(E1,E5b) {e['tgd'] * 1e9:+.2f} ns, health {e['health']}")
    g = next((k.ggto for k in channels if k.ggto), None)
    if g:
        print(f"\nGPS–Galileo time offset (GGTO): A0 {g['a0g'] * 1e9:+.2f} ns, "
              f"A1 {g['a1g'] * 1e15:+.3f} fs/s")
    u = next((k.utc for k in channels if k.utc), None)
    if u:
        print(f"GST − UTC: {u['dt_ls']:.0f} s leap seconds, A0 {u['a0'] * 1e9:+.2f} ns")
    _osnma_report(channels, args)
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump({"stage": "navigation", "system": "galileo", "source": source,
                       "channels": [k.as_dict() for k in channels]}, fh, indent=2,
                      ensure_ascii=False, default=float)
        print(f"\nResult saved: {args.json}")


def cmd_nav(args):
    from .navigation import result_dict
    tracks, channels, source, dt = _tracks_and_nav(args)
    print(f"Navigation message decoded ({dt:.2f} s):\n")
    e5b_ = [k for k in channels if getattr(k, "system", "gps") in E5B_BAND]
    if e5b_:                                     # a band of its own: nothing else in the file
        b2i_ = [k for k in e5b_ if k.system == "b2i"]
        e5b_ = [k for k in e5b_ if k.system != "b2i"]
        if e5b_:
            _e5b_band_report(e5b_, source, args)
        if b2i_ and e5b_:
            print()
            args = argparse.Namespace(**{**vars(args), "json": None})
        if b2i_:
            _d1_report(b2i_, source, args)
        return
    gal = [k for k in channels if getattr(k, "system", "gps") == "galileo"]
    bds = [k for k in channels if getattr(k, "system", "gps") == "beidou"]
    b1 = [k for k in channels if getattr(k, "system", "gps") in ("b1i", "b3i")]
    glo = [k for k in channels if getattr(k, "system", "gps") in ("glonass", "g2")]
    l5c = [k for k in channels if getattr(k, "system", "gps") in ("l5", "l2c")]
    e5c = [k for k in channels if getattr(k, "system", "gps") == "e5a"]
    b2c = [k for k in channels if getattr(k, "system", "gps") == "b2a"]
    channels = [k for k in channels
                if getattr(k, "system", "gps") not in ("galileo", "beidou", "b1i", "glonass",
                                                       "l5", "e5a", "b2a", "l2c", "b3i", "g2")]
    if b2c:
        rest = channels or gal or bds or b1 or glo or l5c or e5c
        _bcnav2_report(b2c, source, args if not rest
                       else argparse.Namespace(**{**vars(args), "json": None}))
        if not rest:
            return
        print()
    if e5c:
        _fnav_report(e5c, source, args if not (channels or gal or bds or b1 or glo or l5c)
                     else argparse.Namespace(**{**vars(args), "json": None}))
        if not (channels or gal or bds or b1 or glo or l5c):
            return
        print()
    if l5c:
        _cnav_report(l5c, source, args if not (channels or gal or bds or b1 or glo) else
                     argparse.Namespace(**{**vars(args), "json": None}))
        if not (channels or gal or bds or b1 or glo):
            return
        print()
    if glo:
        _glonass_report(glo, source, args if not (channels or gal or bds or b1) else
                        argparse.Namespace(**{**vars(args), "json": None}))
        if not (channels or gal or bds or b1):
            return
        print()
    if b1:
        _d1_report(b1, source, args if not (channels or gal or bds) else
                   argparse.Namespace(**{**vars(args), "json": None}))
        if not (channels or gal or bds):
            return
        print()
    if bds:
        _bcnav1_report(bds, source, args if not (channels or gal) else
                       argparse.Namespace(**{**vars(args), "json": None}))
        if not (channels or gal):
            return
        print()
    if gal:
        _inav_report(gal, source, args if not channels else
                     argparse.Namespace(**{**vars(args), "json": None}))
        if not channels:
            return
        print()
    _nav_table(channels)
    _nav_details(channels)
    if not args.no_truth:
        _nav_truth(args, channels)
    if not any(k.ephemeris for k in channels):
        duration = max((len(k.stream) for k in channels), default=0) / 50
        print(f"\nNote: no complete ephemeris in {duration:.0f} s of bits. Subframes 1–3 take "
              f"18 s in a row, depending on the starting point up to 30 s are needed – use "
              f"recordings of about 40 s or more.")
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump(result_dict(channels, source), fh, indent=2, ensure_ascii=False)
        print(f"\nResult saved: {args.json}")
    if args.plot or args.save:
        from . import plots
        plots.navigation(channels, tracks[0].fs if tracks else args.fs, args.save, args.plot)


# --------------------------------------------------------------------------- sbas

def _sbas_decode(args, duration=None):
    from . import sbas
    _check_file(args.file)
    print(f"SBAS search (PRN {sbas.PRNS[0]}–{sbas.PRNS[-1]}) …")

    def show(tr, ch):
        c = ch.counts()
        print(f"  S{tr.prn}: {tr.status}, {len(ch.messages)} messages with a valid CRC "
              f"(of {len(sbas.soft_symbols(tr)[0]) // sbas.SYMBOLS_PER_MSG})"
              + (f" – {ch.note}" if ch.note else ""))
        if c:
            print("    per type: " + ", ".join(f"{k} {sbas.NAMES.get(k, '?')}: {v}"
                                                for k, v in sorted(c.items())))
    chans, tracks = sbas.decode_file(args.file, args.format, args.fs, duration,
                                     getattr(args, "doppler", 0.0) or 0.0, show)
    if not chans:
        print("  no SBAS satellite found")
    return chans, tracks


def cmd_sbas(args):
    from . import sbas
    chans, _ = _sbas_decode(args, args.duration)
    state = sbas.Corrections()
    fs = args.fs
    for m in sorted((m for c in chans for m in c.messages), key=lambda m: m.sample):
        state.add(m, m.sample / fs)
        if args.messages:
            print(f"  {m.sample / fs:8.1f} s  S{m.prn}  type {m.mt:2d}  "
                  f"{sbas.NAMES.get(m.mt, '')}")
    print("\n" + state.summary())
    t_end = max((m.sample / fs for c in chans for m in c.messages), default=0.0)
    for sid, src in sorted(state.src.items()):
        z = src.time12
        if z is not None:
            print(f"S{sid} SBAS time (type 12): SNT − UTC = ΔtLS {z['dt_ls']} s + "
                  f"{z['a0'] * 1e9:+.1f} ns (A1 {z['a1']:.1e} s/s, tot {z['tot']:.0f} s, week "
                  f"{z['wnt']}); message at GPS week {z['wn']} TOW {z['tow']:.0f} s; "
                  f"UTC standard {z['utc_standard']}"
                  + ("; GLONASS offset sent" if z["glonass"] else ""))
    for sid, msgs in state.service_regions(t_end).items():
        for m in msgs:
            regs = "; ".join(f"{r['shape']} {r['lat1']}°…{r['lat2']}° N, {r['lon1']}°…{r['lon2']}° E"
                             for r in m["regions"]) or "no regions"
            print(f"S{sid} service message {m['number']}/{m['count']} (IODS {m['iods']}, priority "
                  f"{m['priority']}): δUDRE inside {m['inside']:g}, outside {m['outside']:g} – {regs}")
    if state.mask:
        prns = max(state.mask.items())[1]
        print("PRN mask: " + ", ".join(map(str, prns)))
    for p in sorted(state.fast):
        f = state.fast[p]
        lt = state.long.get(p)
        print(f"  G{p:02d}: fast correction {f['prc']:+6.2f} m (UDREI {f['udrei']})"
              + (f", long-term IODE {lt['iode']}: Δpos ({lt['dx']:+.2f}, {lt['dy']:+.2f}, "
                 f"{lt['dz']:+.2f}) m, Δclock {lt['daf0'] * 299792458:+.2f} m" if lt else ""))


def _sbas_corrections(args, corr, tracks, gps_channels=()):
    """Corrections from the SBAS messages; with --sbas-ranging also the
    SBAS satellites as channels. Returns (corrections, extra channels, notes)."""
    from dataclasses import replace
    from . import sbas
    duration = max((len(t.data["sample"]) for t in tracks), default=0) / 1000 or None
    chans, sb_tracks = _sbas_decode(args, duration)
    msgs = [m for c in chans for m in c.messages]
    if not msgs:
        print("  note: no SBAS messages – position without corrections")
        return corr, [], []
    extra, notes = [], []
    if getattr(args, "sbas_ranging", False) or getattr(args, "sbas_ranging_anyway", False):
        extra, notes = sbas.geo_channels(sb_tracks, chans, gps_channels,
                                         getattr(args, "sbas_ranging_anyway", False))
    return (replace(corr, sbas=sbas.Corrections(use_test=args.sbas_test), sbas_messages=msgs),
            extra, notes)


def _integrity_report(sols) -> None:
    from . import position as po
    from . import sbas
    z = sbas.integrity_summary(sols)
    if z is None:
        return
    print("\nEGNOS integrity (protection levels, RTCA DO-229):")
    if not z["available"]:
        print(f"  not available in {z['epochs']} epochs: {z.get('reason', '')}")
        return
    print(f"  available in {z['available']} of {z['epochs']} epochs")
    print(f"  ionosphere: EGNOS grid for {100 * z['grid_share']:.0f} % of the satellites, "
          "otherwise Klobuchar")
    print(f"  HPL median {z['hpl_median']:.1f} m (max {z['hpl_max']:.1f}), "
          f"VPL median {z['vpl_median']:.1f} m (max {z['vpl_max']:.1f})")
    print(f"  deviation from the mean position above HPL in {z['exceed_h']}, above VPL in "
          f"{z['exceed_v']} epochs")
    d = z.get("delta_udre", [])
    if d:
        print("  δUDRE (type 27): " + ", ".join("no complete set" if v is None else f"{v:g}"
                                                for v in d))
    if z["left_out"]:
        print("  not covered (no EGNOS correction): "
              + ", ".join(po.sat_label(p) for p in z["left_out"]))
    print("  σ per satellite [m] (middle epoch):  UDRE  iono  tropo  receiver")
    for p, b in sorted(z["sigma"].items()):
        print(f"    {po.sat_label(p)}  {b['udre']:12.2f} {b['iono']:5.2f} {b['tropo']:6.2f} "
              f"{b['receiver']:9.2f}")


# --------------------------------------------------------------------------- pos

def _nequick_coeff(navc, args, notes) -> Optional[dict]:
    """Galileo ai0–ai2 for NeQuick G, if received and the model files are there."""
    if getattr(args, "klobuchar", False):
        return None
    ai = next((k.iono for k in navc if getattr(k, "system", "") in ("galileo", "e5a", "e5b")
               and getattr(k, "iono", None)), None)
    if ai is None:
        return None
    from . import nequick
    if not nequick.available():
        notes.append("Galileo: ai0–ai2 received, but the NeQuick G files (MODIP, CCIR) are "
                     "missing – Klobuchar used")
        return None
    notes.append(f"Ionosphere from Galileo's NeQuick G (ai0 {ai['ai0']:.2f}, ai1 {ai['ai1']:.4f}, "
                 f"ai2 {ai['ai2']:.5f})")
    return {k: ai[k] for k in ("ai0", "ai1", "ai2")}



def _second_options(p) -> None:
    """Stage 16: a recording of a second HackRF made at the same time."""
    p.add_argument("--second", metavar="FILE",
                   help="stage 16: recording of a second HackRF made at the same time, "
                        "in another band; both give one position")
    p.add_argument("--second-system", default="gps", metavar="SYSTEM",
                   help="signals of the second recording (as --system; default gps)")
    p.add_argument("--second-fc", type=float, metavar="HZ",
                   help="centre frequency of the second recording (default: that of its "
                        "--second-system band)")
    p.add_argument("--second-fs", type=float, metavar="HZ",
                   help="sample rate of the second recording (default: as --fs)")
    p.add_argument("--sync", action="store_true",
                   help="the two HackRFs share one clock (CLKOUT → CLKIN): only a constant "
                        "offset between them is estimated, no crystal difference")
    p.add_argument("--second-offset", type=float, default=0.0, metavar="S",
                   help="start of the second recording minus start of the first [s] "
                        "(default 0: started together)")


def _second_channels(args, chans, corr):
    """Stage 16: channels of the second recording in the frame of the first,
    and the tie between both (None without --second)."""
    from . import position as po
    from . import twodev
    if not getattr(args, "second", None):
        return chans, None, []
    import copy
    b = copy.copy(args)
    b.file, b.system, b.tracks, b.acq, b.prn = args.second, args.second_system, None, None, None
    from .bands import band_for_system
    band = band_for_system(args.second_system)
    b.fs = args.second_fs or band.fs_hz
    b.fc = args.second_fc or band.fc_hz
    print(f"\nSecond recording {args.second} ({args.second_system}, "
          f"{b.fc / 1e6:.3f} MHz):")
    tracks_b, navc_b, _src, _dt = _tracks_and_nav(b)
    chans_b, notes_b = po.channels_from(tracks_b, navc_b)
    fs_a = args.fs
    fs_b = tracks_b[0].fs if tracks_b else b.fs
    print(f"Satellites of the second recording: "
          f"{', '.join(po.sat_label(k.prn) for k in chans_b) or 'none'}")
    tie = twodev.estimate(chans, chans_b, fs_a, fs_b, sync=args.sync,
                          delta0=args.second_offset, corr=corr, mask_deg=args.mask)
    if tie is None:
        sys.exit("The second recording could not be tied to the first: a joint position "
                 f"needs at least {twodev.MIN_SATS} satellites at the same time, one of them "
                 "from each recording.")
    print("  " + tie.text())
    return twodev.joint_channels(chans, chans_b, tie, fs_a, fs_b), tie, \
        ["second recording: " + h for h in notes_b]


def cmd_pos(args):
    from . import position as po
    tracks, navc, source, _dt = _tracks_and_nav(args)
    chans, notes = po.channels_from(tracks, navc)
    iono = next((k.iono_utc for k in navc if getattr(k, "iono_utc", None)), None)
    if not args.no_iono and iono is None:
        notes.append("no ionosphere parameters received (subframe 4, page 18) – "
                     "Klobuchar with default values")
    bdgim = None if getattr(args, "klobuchar", False) else \
        next((k.iono for k in navc if getattr(k, "system", "") in ("beidou", "b2a", "b2b")
              and k.iono), None)
    if bdgim:
        notes.append("BeiDou: ionosphere from BDGIM (B-CNAV1 page 1, B-CNAV2/3 type 30)"
                     + (", also for B1I" if any(po.is_b1i(k.prn) for k in chans) else ""))
    b1i_iono = None if bdgim else \
        next((k.iono for k in navc if getattr(k, "system", "") in ("b1i", "b3i", "b2i") and k.iono), None)
    if b1i_iono and not getattr(args, "klobuchar", False):
        notes.append("BeiDou B1I/B2I/B3I: ionosphere from the D1 Klobuchar parameters")
    else:
        b1i_iono = None
    neq = _nequick_coeff(navc, args, notes)
    corr = po.Corrections(ionosphere=not args.no_iono, troposphere=not args.no_tropo,
                          iono_params=iono, isb=args.isb, bdgim=bdgim, b1i_iono=b1i_iono,
                          nequick=neq)
    if not getattr(args, "no_d2", False):
        from .d2nav import corrections_from
        corr.bds_d2 = corrections_from(navc)
        if corr.bds_d2 is not None:
            notes.append(corr.bds_d2.summary() + " – applied (--no-d2 to switch off)")
    if getattr(args, "has", None):
        from .has import HasCorrections
        try:
            corr.has = HasCorrections.from_json(args.has)
        except (OSError, ValueError) as e:
            sys.exit(f"--has: {e}")
        notes.append(f"HAS: corrections of {len(corr.has.orbit)} orbits and "
                     f"{len(corr.has.clock)} clocks from {args.has}")
    if getattr(args, "pppb2b", None):
        if corr.has is not None:
            sys.exit("--has and --pppb2b: one source of precise corrections at a time")
        from .pppb2b import PppCorrections
        try:
            corr.ppp = PppCorrections.from_json(args.pppb2b)
        except (OSError, ValueError) as e:
            sys.exit(f"--pppb2b: {e}")
        notes.append(f"PPP-B2b: {corr.ppp.summary()} from {args.pppb2b}")
    if getattr(args, "sbas", False):
        corr, extra, more = _sbas_corrections(args, corr, tracks, chans)
        chans, notes = chans + extra, notes + more
    chans, tie, more = _second_channels(args, chans, corr)
    notes += more
    print(f"Satellites with time mark and ephemeris: "
          f"{', '.join(po.sat_label(k.prn) for k in chans) or 'none'}")
    for h in notes:
        print("  note: " + h)
    if len(chans) < 4:
        sys.exit("A position needs at least 4 satellites with a complete ephemeris – "
                 "use a longer recording (≥ 40 s).")
    fs = tracks[0].fs
    week = next((k.week for k in navc if k.week is not None
                 and getattr(k, "system", "gps") == "gps"), None)
    if week is None:
        from .bcnav1 import BDT_WEEK_OFFSET
        from .inav import GST_WEEK_OFFSET
        week = next((k.week + (BDT_WEEK_OFFSET if k.system in ("beidou", "b1i", "b2a", "b2b",
                                                               "b3i", "b2i")
                               else 0 if k.system in ("glonass", "g2", "l5", "l2c") else GST_WEEK_OFFSET)
                     for k in navc if k.week is not None), None)
    leap, leap_src = po.leap_seconds_from(navc)
    sw = _space_weather(args, week, chans[0].tow_mark, leap)
    sigma = sw.iono_sigma_m() if sw is not None and sw.kp is not None else 0.0
    t0 = time.time()
    est = _estimator(args, fs, _centre_offset(args), sigma)
    sols = po.positions(chans, fs, args.interval, corr, args.mask, estimator=est)
    if corr.has is not None:
        why = ", ".join(f"{n}× {k}" for k, n in sorted(corr.has.rejected.items()))
        print(f"  HAS applied to {corr.has.used} satellite measurements"
              + (f"; not applied: {why}" if why else ""))
    if corr.ppp is not None:
        why = ", ".join(f"{n}× {k}" for k, n in sorted(corr.ppp.rejected.items()))
        print(f"  PPP-B2b applied to {corr.ppp.used} satellite measurements"
              + (f"; not applied: {why}" if why else ""))
    if not sols:
        sys.exit("No solution found.")
    z = po.summary(sols, args.reference, week, leap, chans)
    z["leap_source"] = leap_src or "default"
    if sw is not None:
        z["space_weather"] = sw.as_dict()
    _store_drift(z.get("clock_drift_ppm"), args.file, args, z)
    print(f"{len(sols)} epochs solved at {args.interval:g} s intervals ({time.time() - t0:.2f} s), "
          f"solver {_solver_text(args)}\n")
    mixed = any(po.is_galileo(k.prn) for k in chans) and any(not po.is_galileo(k.prn)
                                                             for k in chans)
    mixed_bds = any(po.is_beidou(k.prn) for k in chans) and any(not po.is_beidou(k.prn)
                                                                for k in chans)
    mixed_b1i = any(po.is_b1i(k.prn) for k in chans) and any(not po.is_b1i(k.prn)
                                                             for k in chans)
    mixed_e5a = any(po.is_e5a(k.prn) for k in chans) and any(not po.is_e5a(k.prn)
                                                             for k in chans)
    mixed_b2a = any(po.is_b2a(k.prn) for k in chans) and any(not po.is_b2a(k.prn)
                                                             for k in chans)
    print("   t [s]  sats  lat [°]      lon [°]     height [m]  PDOP  HDOP  RMS [m]  clock [km]"
          "  speed [m/s]" + ("  G+E bias [m]" if mixed else "")
          + ("  G+C bias [m]" if mixed_bds else "")
          + ("  G+Ci bias [m]" if mixed_b1i else "")
          + ("     E5a bias [m]" if mixed_e5a else "")
          + ("     B2a bias [m]" if mixed_b2a else ""))
    step = max(1, len(sols) // 12)
    for l in sols[::step]:
        la, lo, h = l.lla
        v = f"{l.speed:11.2f}" if l.speed is not None else "          –"
        print(f"  {(l.sample / fs):6.1f}  {len(l.sats):4d}  {la:10.6f}  {lo:10.6f}  {h:10.1f}  "
              f"{l.dop['pdop']:4.1f}  {l.dop['hdop']:4.1f}  {l.rms:7.1f}  {l.clock_m / 1000:9.2f}"
              f"  {v}" + (f"  {l.isb_m:+12.1f}" if mixed and l.isb_m is not None else
                          ("             –" if mixed else ""))
              + (f"  {l.isb_bds_m:+12.1f}" if mixed_bds and l.isb_bds_m is not None else
                 ("             –" if mixed_bds else ""))
              + (f"  {l.isb_b1i_m:+13.1f}" if mixed_b1i and l.isb_b1i_m is not None else "")
              + (f"  {l.isb_e5a_m:+15.1f}" if mixed_e5a and l.isb_e5a_m is not None else "")
              + (f"  {l.isb_b2a_m:+15.1f}" if mixed_b2a and l.isb_b2a_m is not None else ""))
    sp = z["spread_m"]
    print(f"""
Position (mean over {z['epochs']} epochs):
  lat {z['lat']:.6f}°  lon {z['lon']:.6f}°  height {z['height_msl']:.1f} m above sea level \
({z['height']:.1f} m above ellipsoid)
  locator {z['locator']}
  spread east {sp['east']:.1f} m, north {sp['north']:.1f} m, up {sp['up']:.1f} m
  DOP: GDOP {z['dop']['gdop']:.1f}  PDOP {z['dop']['pdop']:.1f}  HDOP {z['dop']['hdop']:.1f}  \
VDOP {z['dop']['vdop']:.1f}  TDOP {z['dop']['tdop']:.1f}
  time: {z['gps_time']} = {z['utc']} (GPS − UTC = {z['leap_seconds']} s, from {z['leap_source']})
  receiver clock: error {z['clock_error_ms']:+.3f} ms (arbitrary start), drift {z['clock_drift_ppm']:+.3f} ppm""")
    if z.get("velocity"):
        print(_velocity_text(z["velocity"], "  "))
    if sw is not None:
        print(f"  space weather: {sw.summary()}"
              + (f" – ionosphere weighted with {sigma:.1f} m (zenith)" if est is not None
                 and sigma > 0 else ""))
    isb = [l.isb_m for l in sols if l.isb_m is not None]
    if est is not None and est.lo_hz is not None:
        print(f"  local oscillator off by {est.lo_hz:+.1f} Hz (code−carrier drift, corrected)")
    if est is not None and est.par.ionofree:
        n_if = [sum(1 for p in l.sats if po.is_if(p)) for l in sols]
        print(f"  ionosphere-free: {max(n_if, default=0)} GPS satellites on two bands combined "
              f"(median {float(np.median(n_if)) if n_if else 0:.0f} per epoch)"
              + (f", bias of these rows {est.isb_if:+.1f} m" if est.isb_if is not None else "")
              + ("" if max(n_if, default=0) else " – none on both bands"))
    if isb:
        print(f"  GPS–Galileo bias (receiver, after GGTO): {np.mean(isb):+.1f} m "
              f"= {np.mean(isb) / 0.299792458:+.1f} ns, spread {np.std(isb):.1f} m")
    isb_bds = [l.isb_bds_m for l in sols if l.isb_bds_m is not None]
    if isb_bds:
        print(f"  GPS–BeiDou bias (receiver, after BGTO): {np.mean(isb_bds):+.1f} m "
              f"= {np.mean(isb_bds) / 0.299792458:+.1f} ns, spread {np.std(isb_bds):.1f} m "
              f"(estimated in {len(isb_bds)} of {len(sols)} epochs)")
    isb_b1i = [l.isb_b1i_m for l in sols if l.isb_b1i_m is not None]
    if isb_b1i:
        print(f"  GPS–BeiDou B1I bias (receiver, after BGTO): {np.mean(isb_b1i):+.1f} m "
              f"= {np.mean(isb_b1i) / 0.299792458:+.1f} ns, spread {np.std(isb_b1i):.1f} m "
              f"(estimated in {len(isb_b1i)} of {len(sols)} epochs)")
    isb_e5a = [l.isb_e5a_m for l in sols if l.isb_e5a_m is not None]
    if isb_e5a:
        print(f"  {po.l5_reference(sols, 'e5a')}–Galileo E5a bias (receiver, after GGTO): {np.mean(isb_e5a):+.1f} m "
              f"= {np.mean(isb_e5a) / 0.299792458:+.1f} ns, spread {np.std(isb_e5a):.1f} m")
    isb_b2a = [l.isb_b2a_m for l in sols if l.isb_b2a_m is not None]
    if isb_b2a:
        print(f"  {po.l5_reference(sols, 'b2a')}–BeiDou B2a bias (receiver, after BGTO): {np.mean(isb_b2a):+.1f} m "
              f"= {np.mean(isb_b2a) / 0.299792458:+.1f} ns, spread {np.std(isb_b2a):.1f} m")
    for field, what in (("isb_b2b_m", "Galileo E5b–BeiDou B2b"),
                        ("isb_e5b_m", "BeiDou B2b–Galileo E5b"),
                        ("isb_glo_m", "GPS–GLONASS G1"),
                        ("isb_b3i_m", "GPS–BeiDou B3I"),
                        ("isb_b2i_m", "BeiDou B2I"),
                        ("isb_g2_m", "GPS–GLONASS G2")):
        v = [getattr(l, field) for l in sols if getattr(l, field) is not None]
        if v:
            print(f"  {what} bias (receiver, after BGTO and GGTO): {np.mean(v):+.1f} m "
                  f"= {np.mean(v) / 0.299792458:+.1f} ns, spread {np.std(v):.1f} m")
    if getattr(args, "sbas", False):
        _integrity_report(sols)
    mid = sols[len(sols) // 2]
    print("\n  sat  azimuth  elevation  residual [m]")
    for p in sorted(mid.az_el):
        az, el = mid.az_el[p]
        r = mid.residuals.get(p)
        print(f"  {po.sat_label(p)}  {az:6.0f}°  {el:8.1f}°  "
              + (f"{r:+11.1f}" if r is not None else "   rejected"))
    icb = z.get("glonass_channels")
    if icb:
        line = ", ".join(f"{k}: {v:+.1f} m" for k, v in icb["channels"].items())
        print(f"\nGLONASS mean residual per frequency channel: {line}")
        if "slope_m_per_channel" in icb:
            print(f"  inter-channel bias {icb['slope_m_per_channel']:+.2f} m per channel "
                  f"(straight line over k, remaining spread {icb['spread_m']:.1f} m)")
    if z.get("doppler"):
        print("\nDoppler check (orbit ↔ carrier; difference referred to L1, 1575.42 MHz):")
        for p, w in sorted(z["doppler"]["satellites"].items()):
            print(f"  {po.sat_label(int(p))}: orbit {w['orbit_hz']:+8.1f} Hz, measured {w['measured_hz']:+8.1f} Hz, "
                  f"difference {w['difference_hz']:+7.1f} Hz")
    if "checks" in z:
        print(f"\nPlausibility (reference {args.reference}):")
        for p in z["checks"]:
            print(f"  {'✓' if p['ok'] else '✗'} {p['text']}")
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump(po.result_dict(sols, z, source, notes), fh, indent=2, ensure_ascii=False)
        print(f"\nResult saved: {args.json}")
    if args.plot or args.save:
        from . import plots
        plots.position(sols, z, fs, args.reference, args.save, args.plot)


# --------------------------------------------------------------------------- live

def _estimator_options(p) -> None:
    p.add_argument("--solver", choices=("ekf", "ls"), default="ekf",
                   help="ekf = Kalman filter over all epochs (default), "
                        "ls = every epoch on its own (stage 4)")
    p.add_argument("--no-smoothing", action="store_true",
                   help="no carrier smoothing of the pseudoranges")
    p.add_argument("--no-velocity", action="store_true",
                   help="no Doppler velocity and clock drift")
    p.add_argument("--dynamics", choices=("static", "walk", "car"), default="static",
                   help="motion model of the Kalman filter (default static)")
    p.add_argument("--iono-free", action="store_true",
                   help="stage 16: a GPS satellite received on L1 and on L2C or L5 (two "
                        "HackRFs) is used as one ionosphere-free measurement – no model "
                        "needed, but about 3× the noise")


def _estimator_params(args, offset_hz: float = 0.0):
    from .estimation import EstimatorParams
    return EstimatorParams(solver=args.solver, smoothing=not args.no_smoothing,
                           velocity=not args.no_velocity, dynamics=args.dynamics,
                           carrier_offset_hz=offset_hz,
                           ionofree=getattr(args, "iono_free", False))


def _estimator(args, fs: float, offset_hz: float = 0.0, iono_sigma: float = 0.0):
    from .estimation import Estimator, EstimatorParams
    if args.solver == "ls" and args.no_smoothing and args.no_velocity \
            and not getattr(args, "iono_free", False):
        return None                       # exactly stage 4
    par = EstimatorParams(solver=args.solver, smoothing=not args.no_smoothing,
                          velocity=not args.no_velocity, dynamics=args.dynamics,
                          carrier_offset_hz=offset_hz, iono_sigma_zenith=iono_sigma,
                          ionofree=getattr(args, "iono_free", False))
    return Estimator(fs, par, args.interval)


def _space_weather(args, week: Optional[int], tow: float, leap: Optional[int]):
    """Space weather at the time of the recording from the local files (stage 8);
    None if switched off, the time is unknown or there are no data."""
    if getattr(args, "no_spaceweather", False) or week is None:
        return None
    from . import spaceweather as sw
    try:
        return sw.conditions_at(sw.gps_to_utc(week, tow, leap if leap is not None else 18),
                                getattr(args, "spaceweather_dir", None))
    except (OSError, ValueError):
        return None


def _solver_text(args) -> str:
    t = "Kalman filter" if args.solver == "ekf" else "least squares per epoch"
    extras = [x for x, off in (("carrier smoothing", args.no_smoothing),
                               ("Doppler velocity", args.no_velocity)) if not off]
    if args.solver == "ekf":
        extras.append(f"dynamics {args.dynamics}")
    return t + (" + " + ", ".join(extras) if extras else "")


def _velocity_text(v: dict, indent: str = "") -> str:
    d = v.get("doppler_drift_ppm")
    return (f"{indent}velocity (mean over {v['epochs']} epochs): east {v['east']:+.2f}, "
            f"north {v['north']:+.2f}, up {v['up']:+.2f} m/s – speed {v['speed_mean']:.2f} m/s "
            f"(max {v['speed_max']:.2f})\n"
            f"{indent}clock drift from Doppler: " + (f"{d:+.3f} ppm" if d is not None else "–"))


def _live_line(z: dict) -> str:
    from . import position as po
    from . import sbas
    def _n(k):
        return str(k["prn"]) if k.get("system", "gps") == "gps" else k["name"]
    chans = " ".join(f"{_n(k)}{'*' if k['used'] else ''}"
                     f"({k['cn0']:.0f})" if k["cn0"] is not None else f"{_n(k)}(–)"
                     for k in z["channels"])
    parts = [f"{z['runtime_s']:6.1f} s"]
    if z["level_dbfs"] is not None:
        parts.append(f"{z['level_dbfs']:.0f} dBFS")
    if z["load"] is not None:
        parts.append(f"load {100 * z['load']:.0f} %")
    if z["dropped_s"]:
        parts.append(f"dropped {z['dropped_s']:.1f} s")
    parts.append(f"channels {chans or '–'}")
    s = z["solution"]
    if s:
        parts.append(f"{s['lat']:.6f}° {s['lon']:.6f}° "
                     f"{s['height_msl']:.0f} m MSL "
                     f"{s['locator']} PDOP {s['dop']['pdop']:.1f} {s['time_utc']} UTC")
        if po.weak_geometry(s["dop"]):
            parts.append("UNCERTAIN (weak geometry)")
        if s.get("speed") is not None:
            parts.append(f"{s['speed']:.1f} m/s")
        pl = s.get("integrity")
        if pl and pl.get("available"):
            note = sbas.grid_note(pl)
            parts.append(f"HPL {pl['hpl']:.0f} m VPL {pl['vpl']:.0f} m"
                         + (f" ({note})" if note else ""))
        if s["age_s"] > 5:
            parts.append(f"STALE ({s['age_s']:.0f} s ago) – {z['note']}")
    elif z["note"]:
        parts.append(z["note"])
    g = z.get("guard")
    if g and g["level"]:
        parts.append(f"GUARD: {g['text']}")
    return " | ".join(parts)


def _osnma_options(p) -> None:
    p.add_argument("--no-osnma", action="store_true",
                   help="do not check the Galileo OSNMA authentication")
    p.add_argument("--no-predict", action="store_true",
                   help="search all PRNs (no almanac prediction of the satellites in view)")
    p.add_argument("--osnma-dir", metavar="DIR",
                   help="folder with the public key and Merkle tree files of the GSC OSNMA "
                        "server (default: osnma in the data folder)")
    p.add_argument("--osnma-log", metavar="FILE",
                   help="append every Galileo page (OSNMA field and word) to FILE as JSON "
                        "lines, to check the tags again with tools/osnma_replay.py")


def _osnma_report(channels, args) -> None:
    """Stage 6B step 6: OSNMA over the decoded Galileo pages."""
    from . import osnma
    if getattr(args, "no_osnma", False):
        return
    mat, notes = osnma.load_material(getattr(args, "osnma_dir", None))
    rx = osnma.Receiver(**mat, log=getattr(args, "osnma_log", None))
    osnma.feed_channels(rx, channels)
    msgs = rx.process()
    rx.save_chains()                    # root key for later runs
    print("\nOSNMA (navigation message authentication):")
    for n in notes + msgs:
        print("  " + n)
    print("  " + rx.summary())
    if not rx.public_keys:
        print(f"  note: without a public key from the GSC OSNMA server (folder "
              f"{getattr(args, 'osnma_dir', None) or osnma.default_dir()}) the root key "
              f"is checked for consistency only, not for its signature")


def _drift_for_file(args) -> dict:
    """Stored drift for a replayed recording (only the own HackRF's, drift.for_recording)."""
    from . import drift
    known, note = drift.for_recording(args.file, args.format)
    if note:
        print(note)
    return known


def _drift_start(serial: Optional[str] = None) -> dict:
    from . import drift
    return drift.start_offset(serial=serial)


def _two_device_report(rx, args, zz) -> None:
    """Stage 16: the tie of the two HackRFs at the end of a live run; each keeps
    its own crystal value (stored by serial number)."""
    t = rx.tie.tie if rx.tie is not None else None
    hc = getattr(rx.partner, "has_corr", None)
    if hc is not None:                       # stage 17: E6 for HAS, no measurements of its own
        col = rx.partner.has_col
        print(f"Second HackRF: Galileo E6, HAS – {len(col.messages)} messages "
              f"({col.repeats} received again), {len(hc.clock)} clocks and {len(hc.orbit)} "
              f"orbits; applied to {rx._has_used} satellite measurements"
              + (f"; not applied: " + ", ".join(f"{n}× {k}" for k, n in
                                                sorted(hc.rejected.items()))
                 if hc.rejected else ""))
        return
    if t is None:
        print("Second HackRF: not tied (never enough satellites at the same time)")
        return
    used = sum(1 for k in (rx.pos_channels or []) if getattr(k, "device", 0))
    print("Second HackRF: " + t.text().split(": ", 1)[1]
          + (f", {rx.tie.restarts} restarts" if rx.tie.restarts else "")
          + f"; satellites in the last epoch: {used} of the second HackRF"
          + (f"; ionosphere-free rows: {rx.estimator.if_pairs}" if rx.estimator.par.ionofree
             else "")
          + (f"; remaining offset {rx.estimator.dev:+.1f} m" if rx.estimator.dev is not None
             else ""))
    ppm = zz.get("clock_drift_ppm")
    _store_drift(ppm, args.file or "live", args, zz, serial=args.serial or "")
    if ppm is not None and not args.sync:
        _store_drift(ppm + t.rate_ppm, args.second_file or "live", args, zz,
                     serial=args.second_serial or "", what="second HackRF: ")


def _store_drift(ppm, path: str, args, summary: Optional[dict] = None,
                 serial: Optional[str] = None, what: str = "") -> None:
    """Remember the clock drift of this fix as start value for later searches
    (gnsslab.drift); not for synthetic recordings, not with --no-stored-drift and
    not from a fix with weak geometry (summary given and not position.drift_usable)."""
    from . import drift
    from . import position as po
    if getattr(args, "no_stored_drift", False) or ppm is None:
        return
    if summary is not None and not po.drift_usable(summary):
        print(f"  clock drift {ppm:+.3f} ppm not stored: geometry too weak "
              f"(PDOP {summary.get('dop', {}).get('pdop', float('inf')):.1f})")
        return
    if path != "live" and drift.is_synthetic(path):
        return
    if serial == "":                    # stage 16, replay without serial numbers
        return
    if serial is None and path != "live":
        serial = drift.recording_serial(path)        # the HackRF named in NAME.rec.json
        if serial is None and getattr(args, "format", "int8") not in ("int8", "cs8"):
            return                      # a recording of another receiver
    if drift.store(ppm, "live" if path == "live" else os.path.basename(path), serial=serial):
        print(f"  {what}clock drift {ppm:+.3f} ppm stored as start value for later searches"
              + (f" of HackRF …{serial[-8:]}" if serial else "")
              + f" ({drift.default_path()})")


def _live_serials(args) -> None:
    """Stage 16: full serial numbers for --serial and --second-serial; with a second
    HackRF and no --serial the first one is the other connected device."""
    from . import hackrf
    if args.file or not (args.serial or args.second_system):
        return
    found = hackrf.serials()
    try:
        if args.serial:
            args.serial = hackrf.resolve_serial(args.serial, found)
        if args.second_system:
            if not args.second_serial:
                sys.exit("--second-system needs --second-serial (which HackRF is the second "
                         "one): " + ", ".join("…" + x[-8:] for x in found))
            args.second_serial = hackrf.resolve_serial(args.second_serial, found)
            if not args.serial:
                rest = [x for x in found if x != args.second_serial]
                if len(rest) != 1:
                    sys.exit("give --serial for the first HackRF: "
                             + ", ".join("…" + x[-8:] for x in rest))
                args.serial = rest[0]
            if args.serial == args.second_serial:
                sys.exit("--serial and --second-serial name the same HackRF")
    except ValueError as e:
        sys.exit(str(e))


def _live_filter(system: str, fs: float) -> Optional[float]:
    """Baseband filter of a live run in a band of its own."""
    from . import g2, live
    return None if system in L2_BAND else g2.FILTER_HZ if system in G2_BAND else \
        live.L5_LIVE_FILTER if fs <= 12e6 else 20e6


def _second_band(system: str, fs: Optional[float] = None) -> tuple:
    """(fs, fc, filter, systems) of the second HackRF's band (live)."""
    from . import live
    if system == "glonass":
        from . import glonass as glo
        return glo.FS_BAND, glo.F_CENTER, glo.FILTER_HZ, ("glonass",)
    if system == "e6":                       # stage 17: HAS corrections for the first HackRF
        from . import e6
        f = fs or e6.FS_LIVE
        return f, e6.F_E6, e6.FILTER_LIVE if f <= e6.FS_LIVE else e6.FILTER_HZ, ("e6",)
    parts = _l5_band(system)
    if parts:
        if system in L2_BAND:
            return fs or 4e6, _band_carrier(system), None, parts
        f = fs or live.L5_LIVE_FS
        return f, _band_carrier(system), _live_filter(system, f), parts
    if system in ("wide", "b1i"):
        sys.exit("--second-system: the wideband split is not available for a second HackRF")
    systems = {"both": ("gps", "galileo"), "all": ("gps", "galileo", "beidou")} \
        .get(system, (system,))
    return fs or 4e6, F_L1, None, systems


def _second_receiver(args, lp, cache):
    """Stage 16: the receiver of the second HackRF (it tracks and decodes; the
    first one computes the joint position)."""
    import dataclasses
    from . import drift, hackrf, live
    second_fs = args.second_fs
    if args.second_file and second_fs is None:   # a replay: the rate of the recording
        second_fs = float(_rec_meta(args.second_file).get("fs") or 0) or None
    fs, fc, bw, systems = _second_band(args.second_system, second_fs)
    if args.second_file:
        _check_file(args.second_file)
        src = live.FileSource(args.second_file, fs, args.format, speed=args.speed)
        print(f"Second recording: {args.second_file} ({args.second_system}, "
              f"{fc / 1e6:.3f} MHz, {fs / 1e6:g} MS/s)")
    else:
        par = hackrf.RecordParams(duration=None, fs=fs, fc=fc, bandwidth=bw,
                                  lna=args.lna if args.second_lna is None else args.second_lna,
                                  vga=args.vga if args.second_vga is None else args.second_vga,
                                  amp=args.amp,
                                  antenna_power=not args.second_no_antenna_power,
                                  serial=args.second_serial)
        try:
            src = live.HackRFSource(par, capture=args.second_capture)
        except (FileNotFoundError, ValueError) as e:
            sys.exit(str(e))
        print("Second HackRF (receive only): " + " ".join(src.command))
        if args.second_capture:
            print(f"Raw data of the second HackRF is captured to: {args.second_capture}")
    prior = None if args.no_stored_drift else \
        (drift.start_offset(serial=args.second_serial) or None)
    lpb = dataclasses.replace(
        lp, fs=fs, systems=systems, guard=False, spaceweather=False, label="B",
        positioning=False, offset_prior=prior, osnma=False, sbas=False, adsb=False,
        satstatus_file=None, satstatus_online=False,
        guard_params=dataclasses.replace(lp.guard_params),
        estimator=dataclasses.replace(lp.estimator),
        track=dataclasses.replace(lp.track))
    return live.second_receiver(src, lpb, message=lambda t: print("  " + t))


def _own_aircraft(args):
    """Stage 20: own reception of aircraft during a live run (modes.Reception), or None."""
    if not (args.aircraft or args.aircraft_file):
        return None
    from . import hackrf, live, modes
    if args.aircraft_file:
        _check_file(args.aircraft_file)
        src = live.FileSource(args.aircraft_file, 4e6, "int8", speed=1.0)
        print(f"Aircraft (own reception): replay of {args.aircraft_file}")
    else:
        try:
            found = hackrf.serials()
            serial = hackrf.resolve_serial(args.aircraft, found)
            if not args.file and not args.serial and len(found) > 1:
                sys.exit("--aircraft: name the HackRF for GNSS too (--serial)")
            for name, other in (("--serial", args.serial), ("--second-serial", args.second_serial)):
                if other and hackrf.resolve_serial(other, found) == serial:
                    sys.exit(f"--aircraft and {name} name the same HackRF")
            src = live.HackRFSource(modes.record_params(args.aircraft_lna, args.aircraft_vga, serial,
                                                        args.aircraft_power))
        except (FileNotFoundError, ValueError) as e:
            sys.exit(f"--aircraft: {e}")
        print("Aircraft (own reception, receive only): " + " ".join(src.command))
    return modes.Reception(src)


def cmd_live(args):
    import threading
    from . import hackrf, live
    from . import position as po
    _live_serials(args)
    if args.second_system and args.file and not args.second_file:
        sys.exit("--second-system with --file needs --second-file (the recording of the "
                 "second HackRF)")
    cache = None if args.no_cache else (args.cache or live.default_cache_path())
    if args.wide:
        from . import wideband
        if args.fs != 4e6 or args.fc != F_L1:
            sys.exit("--wide sets the sample rate and centre itself (20 MS/s at 1568.259 MHz)")
    glo_band = {}
    if args.system == "glonass":                  # stage 9: own band, GLONASS only
        from . import glonass as glo
        if args.wide or args.sbas or args.fs != 4e6 or args.fc != F_L1:
            sys.exit("--system glonass sets the band itself (10 MS/s at 1601.71875 MHz) – "
                     "no --wide, --sbas, --fs or --fc")
        args.fs, args.fc = glo.FS_BAND, glo.F_CENTER
        glo_band = dict(fs=glo.FS_BAND, fc=glo.F_CENTER, bandwidth=glo.FILTER_HZ)
    if _l5_band(args.system):                    # stage 10: L5 band, stage 14: E5b band
        f_band = _band_carrier(args.system)
        if args.wide or args.sbas or args.fc != F_L1:
            sys.exit(f"--system {args.system} sets the band itself ({f_band / 1e6:g} MHz) – "
                     "no --wide, --sbas or --fc")
        if args.file:
            _glonass_file_defaults(args)          # sample rate from the file's description
        elif args.fs == 4e6 and args.system not in L2_BAND:
            args.fs = live.L5_LIVE_FS
        args.fc = f_band
        glo_band = dict(fs=args.fs, fc=f_band, bandwidth=_live_filter(args.system, args.fs))
    if args.file:
        _check_file(args.file)
        source = live.FileSource(args.file, wideband.WIDE_FS if args.wide else args.fs,
                                 args.format, speed=args.speed)
        if not args.cache:
            cache = None             # replay: cold start, cache untouched
        print(f"Replaying {args.file} "
              f"({'as fast as possible' if args.speed <= 0 else f'{args.speed:g}× real time'})")
    else:
        wide = dict(fs=wideband.WIDE_FS, fc=wideband.WIDE_FC, bandwidth=wideband.WIDE_BW) \
            if args.wide else glo_band or dict(fs=args.fs, fc=args.fc)
        par = hackrf.RecordParams(duration=None, lna=args.lna, vga=args.vga, amp=args.amp,
                                  antenna_power=not args.no_antenna_power,
                                  serial=args.serial, **wide)
        try:
            source = live.HackRFSource(par, capture=args.capture)
        except (FileNotFoundError, ValueError) as e:
            sys.exit(str(e))
        print("HackRF live (receive only): " + " ".join(source.command))
        if args.capture:
            print(f"Raw data is captured to: {args.capture}")
    systems = {"both": ("gps", "galileo"), "all": ("gps", "galileo", "beidou")} \
        .get(args.system, _l5_band(args.system) or (args.system,))
    if "l5" in systems and len(systems) > 1:
        # GPS L5 last: today's satellites flag L5 unhealthy and are not used, so
        # the first position comes from E5a and B2a (live 18 Dec 2026: the GPS L5
        # search first took 154 s, the first position came after 217 s)
        systems = tuple(x for x in systems if x != "l5") + ("l5",)
    if args.wide:
        source = live.WideSource(source)
        systems = tuple(systems) + ("b1i",)
        print("Wideband: split live into L1 (GPS, Galileo, B1C, SBAS) and B1I (1561.098 MHz)")
    lp = live.LiveParams(fs=4e6 if args.wide else args.fs, interval=args.interval,
                         mask_deg=args.mask,
                         ionosphere=not args.no_iono, troposphere=not args.no_tropo,
                         reference=args.reference or None, cache=cache,
                         wait_for_search=bool(args.file) and args.speed <= 0,
                         guard=not args.no_guard,
                         spaceweather=not args.no_spaceweather,
                         spaceweather_dir=args.spaceweather_dir,
                         estimator=_estimator_params(args, _centre_offset(args)),
                         systems=systems, d2=not args.no_d2,
                         offset_prior=None if args.no_stored_drift else
                         ((_drift_start(args.serial) if not args.file else
                           _drift_for_file(args)) or None),
                         osnma=not args.no_osnma, osnma_dir=args.osnma_dir,
                         osnma_log=args.osnma_log,
                         predict=not args.no_predict,
                         sbas=args.sbas, sbas_test=args.sbas_test,
                         sbas_ranging=args.sbas_ranging,
                         sbas_ranging_anyway=args.sbas_ranging_anyway,
                         adsb=args.adsb, adsb_source=args.adsb_source,
                         adsb_radius_nm=args.adsb_radius, adsb_interval_s=args.adsb_interval,
                         satstatus_file=args.satstatus_file,
                         satstatus_online=args.satstatus_online)
    lp.guard_params.stationary = args.stationary
    if args.stationary:
        print("Fixed antenna: the guard reports when the position moves")
    if args.satstatus_online:
        print("Operator status: NAVCEN (GPS) and GSC (Galileo) pages, at most once an hour; "
              "nothing about the receiver is sent")
    if args.adsb:
        from . import adsb
        print(f"Aircraft (ADS-B): online data from {args.adsb_source} – the query sends a "
              f"point rounded to {adsb.ROUND_DEG:g}° around the first fix; "
              + adsb.SOURCES[args.adsb_source]["credit"])
    print("Ephemeris cache: " + (cache or "off"))
    print("Ctrl+C stops.\n")
    rx = live.LiveReceiver(source, lp, message=lambda t: print("  " + t))
    if args.second_system:
        rx_b = _second_receiver(args, lp, cache)
        rx.attach(rx_b, sync=args.sync)
        print("Two HackRFs: one position from both"
              + (" (common clock, --sync)" if args.sync else
                 " (each with its own clock, tied by the signals)"))
    stop = threading.Event()
    own = _own_aircraft(args)
    if own is not None:
        rx.own_aircraft = lambda: own.data
        own.start()
    try:
        z = rx.run(stop, lambda z: None if z.get("finished") else print(_live_line(z)),
                   interval=args.status_every, duration=args.duration)
    except KeyboardInterrupt:
        stop.set()
        print("\nCancelled.")
        z = rx.state()
    finally:
        if own is not None:
            own.stop()
            own.wait()
    if own is not None:
        q = own.state or {}
        print(f"\nAircraft (own reception): {q.get('messages', 0)} messages, {len(q.get('aircraft', []))} "
              f"aircraft at the end, load {q.get('load', 0):.0f} % of a core, lost {q.get('dropped_s', 0):.1f} s"
              + (f"; ended: {own.error}" if own.error else ""))
    if z.get("error"):
        print(f"\nSource error: {z['error']}")
    if rx.satstatus_path:
        print(f"\nSatellite status: {rx.satstatus_path} (and .txt)")
    print(f"\nRun time {z['runtime_s']:.1f} s, compute load "
          f"{100 * rx.compute_time / max(z['runtime_s'], 1e-9):.0f} % of one core, "
          f"dropped {z['dropped_s']:.1f} s")
    if z.get("second"):
        print(f"Second HackRF: compute load "
              f"{100 * rx.partner.compute_time / max(z['runtime_s'], 1e-9):.0f} % of one core, "
              f"dropped {z['second']['dropped_s']:.1f} s")
    over = (getattr(source, "info", None) or {}).get("overflows")
    if over:
        longest = source.info.get("longest_bytes")
        print(f"HackRF: {over} overruns (samples lost on USB"
              + (f", longest {longest} bytes" if longest else "")
              + ") – every one is a jump in the signal")
    if z.get("data_gaps"):
        gl = z["data_gaps"]
        clock = {round(g["t"], 1): g["clock_ms"] for g in (z.get("guard") or {}).get("gaps", [])
                 if g.get("clock_ms") is not None}
        print(f"Data gaps in the stream: {len(gl)}, bridged by re-acquisition (a note, no "
              f"guard finding): " + ", ".join(
                  f"{g['t']:.0f} s" + (f" ({clock[round(g['t'], 1)]:.2f} ms)"
                                       if round(g['t'], 1) in clock else "") for g in gl))
    if hasattr(source, "split_time"):
        print(f"Wideband split: {100 * source.split_time / max(z['runtime_s'], 1e-9):.0f} % "
              f"of one core (own process), {source.splitter.filled} dropped input samples "
              f"filled with zeros")
    if z.get("osnma"):
        print(f"OSNMA: {z['osnma']['summary']}")
    if z.get("sbas") and rx.solutions:
        _integrity_report(list(rx.solutions))
    if z.get("sbas"):
        b = z["sbas"]
        print(f"SBAS: {b['summary']}"
              + (f"; corrected now: {', '.join(f'G{p:02d}' for p in b['corrected'])}"
                 if b["corrected"] else ""))
    if rx.guard:
        print()
        for line in rx.guard.summary_lines():
            print(line)
    if not args.file:
        from . import skyview
        if learned := skyview.after_run(rx):
            print("\n" + learned[0].upper() + learned[1:])
    zz = z["summary"]
    if not zz:
        print("No position determined. " + (z["note"] or ""))
        return
    if rx.partner is None:
        _store_drift(zz.get("clock_drift_ppm"), args.file or "live", args, zz,
                     serial=args.serial)
    else:
        _two_device_report(rx, args, zz)
    sp = zz["spread_m"]
    print(f"First position after {z['first_fix_s']:.1f} s, {len(rx.solutions)} solutions "
          f"({_solver_text(args)})")
    print(f"Position (mean of the last {zz['epochs']} solutions): {zz['lat']:.6f}° "
          f"{zz['lon']:.6f}° height {zz['height']:.1f} m  locator {zz['locator']}")
    print(f"  spread east {sp['east']:.1f} m, north {sp['north']:.1f} m, up {sp['up']:.1f} m, "
          f"PDOP {zz['dop']['pdop']:.1f}, time {zz['utc']}")
    last = rx.solutions[-1]
    print(f"  satellites: {', '.join(po.sat_label(i) for i in last.sats)}"
          + (f", GPS–Galileo bias {last.isb_m:+.1f} m" if last.isb_m is not None else "")
          + (f", GPS–BeiDou bias {last.isb_bds_m:+.1f} m" if last.isb_bds_m is not None
             else ""))
    if rx.almanac.items:
        print("  almanacs: " + ", ".join(f"{n} {s}" for s, n in sorted(rx.almanac.systems().items())))
    if rx.estimator.lo_hz is not None:
        print(f"  HackRF local oscillator off by {rx.estimator.lo_hz:+.1f} Hz "
              f"(code−carrier drift, corrected)")
    if zz.get("velocity"):
        print(_velocity_text(zz["velocity"], "  "))
    for p in zz.get("checks", []):
        print(f"  {'✓' if p['ok'] else '✗'} {p['text']}")
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            out = po.result_dict(list(rx.solutions), zz, args.file or "HackRF live",
                                 list(rx.messages))
            if rx.guard:
                out["guard"] = rx.guard.state()      # every check, evaluated how often
            json.dump(out, fh, indent=2, ensure_ascii=False, default=float)
        print(f"Result saved: {args.json}")


# --------------------------------------------------------------------------- guard

def _start_time(text: Optional[str]) -> Optional[float]:
    if not text:
        return None
    try:
        return float(text)
    except ValueError:
        pass
    for pattern in ("%Y-%m-%d %H:%M:%S", "%Y-%m-%dT%H:%M:%S", "%Y-%m-%d %H:%M"):
        try:
            return time.mktime(time.strptime(text, pattern))
        except ValueError:
            continue
    sys.exit(f"start time not readable: {text!r} (e.g. '2026-12-09 18:25:33')")


def cmd_guard(args):
    from . import live
    from .guard import LEVELS
    _check_file(args.file)
    source = live.FileSource(args.file, args.fs, args.format, speed=args.speed,
                             duration=args.duration, reference_time=_start_time(args.start_time))
    lp = live.LiveParams(fs=args.fs, reference=args.reference or None, cache=args.cache,
                         wait_for_search=args.speed <= 0)
    lp.guard_params.stationary = args.stationary
    second = None
    if args.second_band:
        from .guard import second_band_positions
        try:
            second = second_band_positions(args.second_band)
        except (OSError, ValueError, KeyError) as e:
            sys.exit(f"--second-band: {e}")
    print(f"Guard checks {args.file} – reference location {args.reference or '–'}, time check "
          + ("with start time " + time.strftime("%Y-%m-%d %H:%M:%S",
                                                time.localtime(source.reference_time))
             if source.time_reliable else "off (start time unknown)"))
    rx = live.LiveReceiver(source, lp, message=lambda t: print("  " + t)
                           if ("Guard" in t or "lost" in t or "first position" in t) else None)
    if second is not None:
        print(f"Second band: {second[0]}, {len(second[1])} positions from {args.second_band}")
        for tg, x in second[1]:
            rx.guard.second_band(tg, x, second[0])
    if args.stationary:
        print("The antenna stands still: positions must not move.")
    try:
        z = rx.run()
    except KeyboardInterrupt:
        print("\nCancelled.")
        z = rx.state()
    g = rx.guard
    zg = g.state()
    print(f"\nChecked: {z['runtime_s']:.1f} s of signal, {len(rx.solutions)} positions")
    print(f"{'check':22s} {'now':11s} {'highest':11s} finding")
    for p in zg["checks"]:
        if not p["active"]:
            print(f"{p['name']:22s} {'–':11s} {'–':11s} not checkable")
            continue
        finding = p["max_text"] if p["max_level"] else p["text"]
        if p["consequence"]:
            finding += " (consequence of the jamming)"
        print(f"{p['name']:22s} {LEVELS[p['level']]:11s} {LEVELS[p['max_level']]:11s} {finding}")
    highest = max(p["max_level"] for p in zg["checks"])
    print(f"\nResult: {zg['text']}" + ("" if zg["level"] == highest else
                                       f" (in between: {LEVELS[highest]})"))
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump(zg, fh, indent=2, ensure_ascii=False, default=float)
        print(f"Finding saved: {args.json}")
    if args.save or args.show:
        from .plots import guard as plot_guard
        plot_guard(g, args.save, args.show)


# --------------------------------------------------------------------------- record

def cmd_bands(args):
    from . import bands
    head = ["band", "description", "centre MHz", "MS/s", "filter MHz", "covers MHz", "status", ""]
    rows = bands.table()
    w = [max(len(r[i]) for r in rows + [head]) for i in range(len(head))]
    for r in [head] + rows:
        print("  ".join(v.ljust(w[i]) for i, v in enumerate(r)).rstrip())
    print("\nSignals:")
    for b in bands.BANDS.values():
        for s in b.signals:
            mark = "✓" if s.status == "done" else "·"
            print(f"  {mark} {s.name:<46} {b.name:<8} {s.note}")
    print("\n✓ processed (acquisition … position)   · record and check only "
          "(gnsslab record --band NAME, gnsslab info) – processing is a future stage."
          "\nReceive only: nothing is ever transmitted.")


def cmd_record(args):
    from . import hackrf
    if os.path.exists(args.output) and not args.overwrite:
        sys.exit(f"{args.output} already exists (--overwrite to replace it).")
    bw = args.bandwidth
    if args.band:
        from . import bands
        if args.wide or args.glonass or args.fs != 4e6 or args.fc != F_L1:
            sys.exit("--band sets --fs and --fc itself (see 'gnsslab bands')")
        try:
            b = bands.get(args.band)
        except ValueError as e:
            sys.exit(str(e))
        args.fs, args.fc, bw = b.fs_hz, b.fc_hz, bw or b.filter_hz
        print(f"Band {b.name}: {b.title} – "
              + ", ".join(f"{s.name} ({'processed' if s.status == 'done' else 'record only'})"
                          for s in b.signals))
        if not b.in_antenna_range():
            print("  note: outside 1561–1602 MHz – needs a multi-band antenna")
    if args.glonass:
        from . import glonass as glo
        if args.wide or args.fs != 4e6 or args.fc != F_L1:
            sys.exit("--glonass sets --fs and --fc itself (10 MS/s at 1601.71875 MHz)")
        args.fs, args.fc, bw = glo.FS_BAND, glo.F_CENTER, bw or glo.FILTER_HZ
    if args.wide:
        from . import wideband
        if args.fs != 4e6 or args.fc != F_L1:
            sys.exit("--wide sets --fs and --fc itself (20 MS/s at 1568.259 MHz)")
        args.fs, args.fc, bw = wideband.WIDE_FS, wideband.WIDE_FC, bw or wideband.WIDE_BW
    serial = None
    if args.serial:                          # stage 16: which of several HackRFs
        try:
            serial = hackrf.resolve_serial(args.serial)
        except ValueError as e:
            sys.exit(str(e))
    par = hackrf.RecordParams(duration=args.duration, fs=args.fs, fc=args.fc, lna=args.lna,
                              vga=args.vga, amp=args.amp,
                              antenna_power=not args.no_antenna_power, bandwidth=bw,
                              serial=serial)
    free = _free_bytes(os.path.dirname(os.path.abspath(args.output)))
    if free is not None and par.bytes > 0.95 * free:
        sys.exit(f"not enough disk space: {par.bytes/1e9:.1f} GB needed, "
                 f"{free/1e9:.1f} GB free")
    print(f"HackRF recording (receive only): {args.duration:g} s, {args.fs/1e6:g} MS/s at "
          f"{args.fc/1e6:.3f} MHz" + (f", filter {bw/1e6:g} MHz" if bw else "")
          + f", {par.bytes/1e6:.0f} MB → {args.output}")
    import datetime as dt
    start = dt.datetime.now(dt.timezone.utc)
    overruns = []                      # dropped transfers that hackrf_transfer reported
    state = {"mb": 0.0, "count": 0}

    def output(line):
        print(line)
        w = hackrf.parse_status_line(line)
        state["mb"] += w.get("mb", 0.0)
        c = w.get("overflows")
        if c is not None and c > state["count"]:
            overruns.append({"t_s": round(state["mb"] * 1e6 / 2 / par.fs, 1),
                             "count": c - state["count"],
                             "longest_bytes": w.get("longest_bytes")})
            state["count"] = c
    try:
        rec = hackrf.record(args.output, par, output=output, buffer_mb=args.buffer_mb)
    except (FileNotFoundError, ValueError, OSError) as e:
        sys.exit(str(e))
    rc = rec.returncode
    print(f"RAM buffer: at most {rec.peak_mb:.0f} of {args.buffer_mb:g} MB used"
          + (f" – full {rec.full} time(s): the disk could not keep up, samples may be "
             f"missing" if rec.full else ""))
    if rc != 0 and not rec.written:
        sys.exit(f"the reception ended with error {rc} (HackRF connected? PortaPack in "
                 f"HackRF mode?)")
    n = os.path.getsize(args.output) // 2
    _write_rec_meta(args, par, start, n, overruns, buffer={"mb": args.buffer_mb,
                                                           "peak_mb": round(rec.peak_mb, 1),
                                                           "full": rec.full})
    if overruns:
        print(f"\nWarning: the HackRF dropped samples {sum(o['count'] for o in overruns)}"
              f" time(s) (overruns, around " + ", ".join(f"{o['t_s']:.0f} s" for o in overruns[:8])
              + "). " + ("'gnsslab split' finds and fills the gaps." if args.wide else
                         f"Find and fill them: gnsslab gaps {args.output} --repair FIXED.bin"))
    print(f"\nDone: {n} samples = {n / args.fs:.2f} s. Next step: "
          + (f"gnsslab split {args.output}" if args.wide else
             f"gnsslab pos {args.output} --system glonass" if args.glonass else
             f"gnsslab info {args.output}"))


def _write_rec_meta(args, par, start, n: int, overruns=None, buffer=None) -> None:
    """NAME.rec.json: start time and settings of the recording, and the space weather
    at its start if the local files cover it (stage 8)."""
    meta = {"start_utc": start.strftime("%Y-%m-%d %H:%M:%S.%f")[:-3], "samples": n,
            "fs": args.fs, "fc": args.fc, "bandwidth": par.bandwidth, "lna": par.lna,
            "vga": par.vga, "amp": par.amp, "antenna_power": par.antenna_power,
            "format": "int8", "overruns": overruns or []}
    serial = par.serial
    if not serial:                      # the only connected HackRF made it
        from . import hackrf
        found = hackrf.serials()
        serial = found[0] if len(found) == 1 else None
    if serial:
        meta["serial"] = serial         # its stored clock drift is used for this recording
    if buffer:
        meta["ram_buffer"] = buffer
    try:
        from . import spaceweather as sw
        c = sw.conditions_at(start)
        if c is not None:
            meta["space_weather"] = c.as_dict()
            print(f"Space weather at the start: {c.summary()}")
    except (OSError, ValueError):
        pass
    try:
        with open(args.output + ".rec.json", "w", encoding="utf-8") as fh:
            json.dump(meta, fh, indent=1)
    except OSError as e:
        print(f"note: {args.output}.rec.json not written ({e})")


def _free_bytes(folder: str) -> Optional[int]:
    try:
        import shutil
        return shutil.disk_usage(folder).free
    except OSError:
        return None


# --------------------------------------------------------------------------- space weather

def _recording_time(path: str):
    """Start of a recording (UTC) from its NAME.rec.json, else from the file time."""
    import datetime as dt
    from .spaceweather import UTC, parse_time
    meta = path + ".rec.json"
    if os.path.isfile(meta):
        with open(meta, encoding="utf-8") as fh:
            t = parse_time(json.load(fh).get("start_utc"))
        if t is not None:
            return t, "recording metadata"
    n = os.path.getsize(path) // 2
    fs = getattr(_recording_time, "fs", 4e6)
    end = dt.datetime.fromtimestamp(os.path.getmtime(path), UTC)
    return end - dt.timedelta(seconds=n / fs), "file time minus length (approximate)"


def _sector(text: str) -> tuple:
    """'170-355' → (170.0, 355.0); '300-60' goes over north."""
    try:
        a, b = (float(x) for x in text.split("-"))
    except ValueError:
        raise argparse.ArgumentTypeError("two azimuths such as 170-355") from None
    if not (0 <= a <= 360 and 0 <= b <= 360):
        raise argparse.ArgumentTypeError("azimuths from 0 to 360")
    return a, b


def cmd_sky(args):
    """Sky forecast from the stored almanacs."""
    import datetime as dt
    from . import forecast as fc, live, position as po, satstatus, skyview
    systems = {"both": "gps+galileo", "all": "gps+galileo+beidou"}.get(args.system, args.system)
    try:
        systems = systems.lower().split("+")
        fc.constellations(systems)
        f = po.maidenhead_square(args.locator)
    except (ValueError, IndexError) as e:
        sys.exit(f"--system or --locator: {e}")
    if args.hours <= 0 or args.step <= 0:
        sys.exit("--hours and --step must be greater than 0")
    now = dt.datetime.now(dt.timezone.utc).replace(second=0, microsecond=0)
    cache = live.EphemerisCache(args.cache or live.default_cache_path())
    alm, blocks = cache.almanacs, {**satstatus.gps_blocks(), **cache.gps_blocks}
    view = skyview.SkyView(args.view_file or skyview.default_path())
    if args.learn:
        for line in skyview.learn_files(view, args.learn, cache):
            print(line)
        print(f"View of the antenna: {view.origin}\n")
    if args.auto_learn:
        view.auto = args.auto_learn == "on"
        view.save()
        print(f"Learning after every live run: {args.auto_learn}\n")
    if args.view and not view:
        sys.exit("No view learned yet: gnsslab sky --learn RESULT.json … (from gnsslab live --json)")
    n = fc.usable(alm, now, systems, blocks)
    if not n:
        sys.exit("No almanacs of these systems from the last 14 days – they come with live runs "
                 "(gnsslab live; GPS takes up to 12.5 minutes).")
    ms = fc.forecast(alm, po.lla_to_ecef(f["lat"], f["lon"], 0.0), now, args.hours, args.step,
                     systems, args.mask, args.azimuth, view if args.view or args.learn else None, blocks)
    where = f", azimuth {args.azimuth[0]:g}–{args.azimuth[1]:g}°" if args.azimuth else ""
    if view and (args.view or args.learn):
        where += f", view learned from {view.origin}"
    print(f"Sky forecast for {args.locator}: {n} almanacs, elevation from {args.mask:g}°{where} "
          "(local time)")
    print(f"\n{'Time':<12} {'Sat':>3}  {'PDOP':>5}  Satellites (elevation)")
    for m in ms:
        sats = " ".join(f"{k}({e:.0f})" for k, (_a, e) in
                        sorted(m.seen.items(), key=lambda x: -x[1][1]))
        print(f"{m.time.astimezone():%d %b %H:%M} {len(m.seen):3d}  "
              + (f"{m.pdop:5.1f}" if m.pdop < 100 else "    –") + f"  {sats}")
    best = fc.windows(ms, args.pdop)
    print(f"\nPDOP up to {args.pdop:g}: " + ("none in this time" if not best else ""))
    for w in best:
        c = w[2]
        print(f"  {fc.span_text(w, '%d %b ')}, best "
              f"{c.time.astimezone():%H:%M} (PDOP {c.pdop:.1f}, {len(c.seen)} satellites)")
    for note in fc.signal_notes(systems, blocks, cache.ephemerides):
        print("  note: " + note)
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump([fc.as_dict(m) for m in ms], fh, indent=1)
        print(f"Saved: {args.json}")


def cmd_satstatus(args):
    """Status pages of the operators, without reception."""
    import time as _time
    from . import satstatus
    systems = [s for s in args.system.lower().split("+") if s]
    op, notes = satstatus.operator_status(systems, max_age_s=args.max_age)
    for n in notes:
        print("  " + n)
    if not op:
        return 1
    print(f"{'Sat':<4} {'Status':<16} {'Type':<10} Reason")
    for name in sorted(op, key=lambda n: (n[0], n)):
        r = op[name]
        if r["status"] == satstatus.USABLE and not args.all:
            continue
        why = r.get("subject") or ""
        if r.get("start") and r["status"] in (satstatus.PLANNED, satstatus.NOT_USABLE):
            why += f" [{satstatus._iso(r['start'])} – {satstatus._iso(r['end'])}]"
        print(f"{name:<4} {r['status']:<16} {r.get('type') or '':<10} {why}")
    n_ok = sum(r["status"] == satstatus.USABLE for r in op.values())
    print(f"\n{len(op)} satellites, {n_ok} usable; "
          + "; ".join(satstatus.SOURCES[s]["credit"] for s in systems if s in satstatus.SOURCES))
    if args.json:
        satstatus.write_info(args.json, satstatus.info({}, op, [], notes, _time.time()))
        print(f"Saved: {args.json}")
    return 0


def _adsb_centre(args):
    if args.center:
        from .radar import parse_position
        la, lo, _ = parse_position(args.center)
        return la, lo
    if not args.locator:
        sys.exit("adsb: give --locator or --center")
    from . import position as po
    f = po.maidenhead_square(args.locator)
    return f["lat"], f["lon"]


def cmd_adsb(args):
    """Stage 11: one query of the online ADS-B data and its assessment."""
    import json as _json
    from . import adsb
    lat, lon = _adsb_centre(args)
    print(f"Aircraft within {args.radius:.0f} NM of a point rounded to {args.round:g}° – "
          f"source {args.source} ({adsb.SOURCES[args.source]['home']})")
    try:
        data = adsb.fetch(lat, lon, args.radius, args.source, step=args.round)
    except adsb.FetchError as e:
        sys.exit(f"Query failed: {e}")
    w = adsb.Watch(source=args.source, radius_nm=args.radius)
    z = w.assess(data)
    from .guard import LEVELS
    print(f"\n  jamming indicator:  {LEVELS[z.jam_level]:10s} {z.jam_text}")
    print(f"  spoofing indicator: {LEVELS[z.spoof_level]:10s} {z.spoof_text}")
    if args.list:
        print("\n  flight    type          NIC NACp SIL  alt [ft]  GNSS")
        for a in sorted(z.aircraft, key=lambda a: (a.quality == "good", a.flight)):
            if a.adsb:
                print(f"  {a.flight or a.hex:9s} {a.kind:13s} {a.nic if a.nic is not None else '–':>3} "
                      f"{a.nac_p if a.nac_p is not None else '–':>4} "
                      f"{a.sil if a.sil is not None else '–':>3} "
                      f"{'–' if a.alt_ft is None else f'{a.alt_ft:.0f}':>9} {a.quality}")
    print(f"\n  {adsb.SOURCES[args.source]['credit']}")
    if args.json:
        cl, co = adsb.round_centre(lat, lon, args.round)
        with open(args.json, "w", encoding="utf-8") as fh:
            _json.dump(z.as_dict(cl, co), fh, indent=1)
        print(f"  saved: {args.json}")


def cmd_aircraft(args):
    """Stage 20: own reception of aircraft at 1090 MHz (receive only)."""
    import json as _json
    import threading
    from . import hackrf, live, modes, radar
    try:
        place = radar.parse_position(args.place)
    except ValueError as e:
        sys.exit(f"--place: {e}")
    ref = place[:2] if place else None
    if args.synth:
        modes.synth_file(args.synth, modes.example_flights(*(ref or (50.0, 10.0)), n=args.count),
                         args.duration or 30.0)
        print(f"Synthetic aircraft: {args.synth} (4 MS/s, int8; for replay only, never transmit)")
        return 0
    try:
        if args.file:
            source = live.FileSource(args.file, args.fs, args.format, speed=args.speed)
        else:
            found = hackrf.serials()
            if args.serial:
                serial = hackrf.resolve_serial(args.serial, found)
            elif len(found) > 1:
                sys.exit("Several HackRFs are connected – choose one with --serial: "
                         + ", ".join("…" + x[-8:] for x in found))
            else:
                serial = None
            par = modes.record_params(args.lna, args.vga, serial, args.antenna_power)
            source = live.HackRFSource(par, capture=args.capture)
            print("Receive only: " + " ".join(source.command))
        rx = modes.Receiver(source, ref)
    except (ValueError, FileNotFoundError) as e:
        sys.exit(f"aircraft: {e}")

    def show(z):
        n = lambda v, f: "–" if v is None else format(v, f)      # noqa: E731
        print(f"\n{z['t']:7.0f} s  {len(z['aircraft'])} aircraft, "
              f"{sum('en' in a for a in z['aircraft'])} with position, {z['rate']:.0f} messages/s, "
              f"{z['messages']} in all; level {z['noise']:.0f} dBFS, "
              f"at full scale {100 * z['clipped']:.1f} %, load {z['load']:.0f} % of a core"
              + (f", lost {z['dropped_s']:.1f} s" if z["dropped_s"] else ""))
        if z["good"] + z["unreadable"] >= 50:
            print(f"  clear ADS-B messages: {z['good']} read, {z['unreadable']} not (mostly two at once)")
        if z["aircraft"]:
            print("  flight   address  height ft  speed kt  course  distance    NIC NACp  level  messages")
        for a in sorted(z["aircraft"], key=lambda a: (a.get("distance") or (1e9,))[0]):
            d = a.get("distance")
            print(f"  {a['flight'] or '–':8s} {a['hex']}   {'ground' if a['ground'] else n(a['alt_ft'], '.0f'):>9} "
                  f"{n(a['gs_kt'], '.0f'):>9} {n(a['track'], '.0f'):>6}° "
                  f"{f'{d[0]:.0f} km {d[1]:03.0f}°' if d else ('–' if 'en' not in a else 'known'):>12} "
                  f"{n(a['nic'], 'd'):>4} {n(a['nac_p'], 'd'):>4} {a['level']:6.0f} {a['messages']:9d}"
                  + (f"  {a['emergency']}" if a["emergency"] else ""))
        if z["gnss"]:
            print(f"  GNSS of the aircraft: {z['gnss']}")
    stop = threading.Event()
    worker = threading.Thread(target=rx.run, args=(stop, show, args.interval, args.duration), daemon=True)
    worker.start()
    try:
        while worker.is_alive():
            worker.join(0.2)
    except KeyboardInterrupt:
        stop.set()
        worker.join(10.0)
    if source.error:
        sys.exit(f"Reception ended: {source.error}")
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            _json.dump(rx.aircraft.readsb(rx.now, rx.clock), fh, indent=1)
        print(f"Saved: {args.json}")
    if args.kml:
        with open(args.kml, "w", encoding="utf-8") as fh:
            fh.write(rx.tracks.kml())
        print(f"Paths of {len(rx.tracks)} aircraft saved: {args.kml}")
    return 0


def cmd_spaceweather(args):
    import datetime as dt
    from . import spaceweather as sw
    folder = args.dir or sw.cache_dir()
    if args.action == "fetch":
        print(f"Loading space weather of the NOAA SWPC ({sw.SWPC_BASE}) into {folder} …")
        got = sw.fetch(folder)
        if not got:
            sys.exit("Nothing loaded.")
        print(f"{len(got)} files; history kept in archive_*.json.")
        return
    if args.action == "import":
        if not args.files:
            sys.exit("import needs files (SWPC JSON or the GFZ Kp text file)")
        a = sw.Archive(args.files)
        for e in a.errors:
            print("  " + e)
        if a.empty:
            sys.exit("no known values in these files")
        os.makedirs(folder, exist_ok=True)
        merged = sw.Archive.from_dir(folder)
        for f in a.files:
            merged.add(f)
        merged.save_archive(folder)
        print(f"Imported into {folder}: " + ", ".join(
            f"{q} {n} values" for q, (_a, _b, n) in a.coverage().items()))
        return
    a = sw.Archive.from_dir(folder)
    for f in args.files or []:
        a.add(f)
    if a.empty:
        sys.exit(f"No space weather files in {folder} – 'gnsslab spaceweather fetch' loads "
                 f"the current ones, 'import FILE' reads others.")
    if args.action == "status":
        print(f"Space weather files in {folder}:")
        for q, (t0, t1, n) in a.coverage().items():
            print(f"  {q:8s} {n:6d} values  {t0:%Y-%m-%d %H:%M} … {t1:%Y-%m-%d %H:%M} UTC")
        for e in a.errors:
            print("  " + e)
        return
    # show
    if args.recording:
        _check_file(args.recording)
        _recording_time.fs = args.fs
        when, how = _recording_time(args.recording)
        print(f"Recording {args.recording}: start {when:%Y-%m-%d %H:%M:%S} UTC ({how})")
    elif args.time:
        when = sw.parse_time(args.time)
        if when is None:
            sys.exit(f"time not understood: {args.time} (YYYY-MM-DD HH:MM, UTC)")
    else:
        when = dt.datetime.now(sw.UTC)
    c = a.at(when)
    print(f"Space weather at {when:%Y-%m-%d %H:%M} UTC: {c.summary()}")
    if c.kp is not None:
        print(f"  Kp {c.kp:.2f} ({sw.kp_text(c.kp)}), highest in the 24 h before "
              f"{sw.kp_text(c.kp_max_24h)}; NOAA scale G{c.g}")
        print(f"  ionosphere model error assumed in the zenith: {c.iono_sigma_m():.1f} m on L1 "
              f"(×{sw.slant_factor(10):.1f} at 10° elevation)")
    if c.bz is not None and c.bz < -10:
        print("  strongly southward Bz: energy flows into the magnetosphere – storm possible")
    if c.flare:
        print(f"  flare {sw.xray_class(c.xray)} (R{c.r}): on the day side solar radio "
              f"bursts can lower the C/N0 of all satellites")
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump(c.as_dict(), fh, indent=2, ensure_ascii=False)
        print(f"\nResult saved: {args.json}")


# --------------------------------------------------------------------------- iono

PERIOD_S = {"galileo": 0.004, "beidou": 0.010}


def cmd_iono(args):
    """Stage 8: own ionosphere measurements – S4, ΔTEC/ROTI, B1C/B1I pair."""
    from . import ionomon as im
    from . import position as po
    tracks, navc, source, _dt = _tracks_and_nav(args)
    fs = tracks[0].fs
    chans, notes = po.channels_from(tracks, navc)
    # elevations from a coarse position (least squares every 10 s)
    el = {}
    week = next((k.week for k in navc if k.week is not None
                 and getattr(k, "system", "gps") == "gps"), None)
    leap, _src = po.leap_seconds_from(navc)
    sols = po.positions(chans, fs, 10.0, po.Corrections()) if len(chans) >= 4 else []
    if sols:
        mid = sols[len(sols) // 2]
        el = {p: v[1] for p, v in mid.az_el.items()}
    sw = _space_weather(args, week, chans[0].tow_mark if chans else 0.0, leap)
    dur = max((t.summary().get("duration_s") or 0.0) for t in tracks)
    print(f"Ionosphere from the tracking data ({len(tracks)} channels, {dur:.0f} s)"
          + (f" – space weather: {sw.summary()}" if sw is not None else ""))
    print("\n  sat    elev  C/N0   S4 meas.  noise  S4 corr.   ΔTEC range  scatter   ROTI")
    print("               dB-Hz                                [TECU]      [TECU]  [TECU/min]")
    offset = _centre_offset(args)
    cmc = im.cmc_all(chans, fs, carrier_offset_hz=offset)
    out = {"source": source, "space_weather": None if sw is None else sw.as_dict(),
           "satellites": {}, "dual_frequency": {}}
    s4 = {}
    for tr in sorted(tracks, key=lambda t: po.sat_id(t.system, t.prn)):
        sid = po.sat_id(tr.system, tr.prn)
        s4[sid] = res = im.s4_from_track(tr, PERIOD_S.get(tr.system, 0.001))
        r = res.summary()
        c = cmc[sid].summary() if sid in cmc else {}
        e = el.get(sid)
        cn = float(np.median(res.cn0)) if len(res.cn0) else None

        def fmt(v, f):
            return (f % v) if v is not None else "–"
        print(f"  {po.sat_label(sid):5s} {fmt(e, '%4.0f°'):>5s}  {fmt(cn, '%4.1f'):>4s}"
              f"   {fmt(r.get('s4_raw_median'), '%6.3f'):>6s}  {fmt(r.get('noise_median'), '%5.3f'):>5s}"
              f"  {fmt(r.get('s4_median'), '%6.3f'):>6s}     {fmt(c.get('dtec_range_tecu'), '%7.2f'):>7s}"
              f"   {fmt(c.get('noise_tecu'), '%6.2f'):>6s}  {fmt(c.get('roti_median'), '%6.2f'):>6s}")
        out["satellites"][po.sat_label(sid)] = {"elevation": e, "s4": r, "cmc": c}
    if cmc:
        k = next(iter(cmc.values()))
        print(f"\n  common trend of code minus carrier removed: {k.trend_tecu_min:+.1f} TECU/min "
              f"(local-oscillator error of the HackRF: {k.trend_tecu_min / 60 * im.metres_per_tecu() * 2 / (po.C / im.F_L1):+.2f} Hz)")
    # B1C and B1I of the same satellite
    by = {(po.system_of(c.prn), c.prn % 100): c for c in chans}
    pairs = [(by[("beidou", p)], by[("b1i", p)]) for (s_, p) in by if s_ == "beidou"
             and ("b1i", p) in by]
    if pairs:
        print("\n  B1C/B1I carrier combination (λ₁Φ₁ − λ₂Φ₂, 3.0 mm per TECU):")
        print("  sat    ΔTEC range  scatter  trend        correlation with B1C code−carrier")
        print("         (10-s mean)  (1 s)")
        for c1, c2 in pairs:
            d = im.dual_frequency(c1, c2, fs, offsets_hz=(offset, 0.0))
            if d is None:
                continue
            ref = cmc.get(c1.prn)
            if ref is not None:
                d.cmc_dtec = np.interp(d.t, ref.t, ref.dtec)
            z = d.summary()
            corr = z.get("correlation_with_cmc")
            print(f"  C{c1.prn % 100:02d}   {z['dtec_range_tecu']:9.2f}   {z['noise_tecu']:7.2f}  "
                  f"{z['trend_mm_s']:+6.2f} mm/s  " + ("–" if corr is None else f"{corr:+.2f}"))
            out["dual_frequency"][f"C{c1.prn % 100:02d}"] = z
    print("\n  S4: amplitude scintillation (noise floor from the C/N0 subtracted); ΔTEC from code "
          "minus carrier (relative, common trend removed), scatter = noise around a 60-s mean; "
          "ROTI over 5 min (shorter recordings: their whole span). Through a window "
          "multipath enters ΔTEC and ROTI.")
    for h in notes:
        print("  note: " + h)
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump(out, fh, indent=2, ensure_ascii=False, default=float)
        print(f"\nResult saved: {args.json}")
    if args.plot or args.save:
        from . import plots
        plots.ionosphere(cmc, s4, args.save, args.plot)


# --------------------------------------------------------------------------- split

def cmd_split(args):
    from . import wideband
    _check_file(args.file)
    out = wideband.output_paths(args.file)
    if args.output_dir:
        out = {b: os.path.join(args.output_dir, os.path.basename(o)) for b, o in out.items()}
    for o in out.values():
        if os.path.exists(o) and not args.overwrite:
            sys.exit(f"{o} already exists (--overwrite to replace it).")
    print(f"Splitting {args.file} ({args.fs/1e6:g} MS/s at {args.fc/1e6:.3f} MHz) into "
          + ", ".join(f"{b} {wideband.BANDS[b]/1e6:.3f} MHz" for b in out)
          + f" at {args.fs / wideband.DECIM / 1e6:g} MS/s …")
    t0 = time.time()

    def progress(frac):
        print(f"  {100 * frac:5.1f} %", end="\r", flush=True)
    try:
        res = wideband.split(args.file, args.format, args.fs, args.fc, out, progress=progress)
    except ValueError as e:
        sys.exit(str(e))
    print(f"\n  done in {time.time() - t0:.0f} s")
    if not args.no_gap_check:
        res = _split_gap_check(args, out, res, progress)
    for b, o in out.items():
        print(f"  {b:4s}: {o}")
    print(f"\nNext steps:\n  gnsslab pos {out['l1']} --system all --b1i {out['b1i']}\n"
          f"  gnsslab acq {out['b1i']} --system b1i")
    return res


def _split_gap_check(args, out, res, progress):
    """Searches the L1 band for dropped samples; if there are any, splits again with
    zeros in their place and checks once more."""
    from . import gaps as gp, wideband
    fs = args.fs / wideband.DECIM
    print("Checking the L1 band for dropped samples (code phase jumps of all satellites) …")
    rep = gp.find_gaps(out["l1"], "int8", fs, report=print)
    if rep.notes:
        for h in rep.notes:
            print("  note: " + h)
    meta = _rec_meta(args.file)
    if meta.get("overruns"):
        print(f"  hackrf_transfer reported {sum(o['count'] for o in meta['overruns'])} "
              f"overrun(s) at " + ", ".join(f"{o['t_s']:.0f} s" for o in meta["overruns"]))
    if not rep.gaps:
        print("  no gaps found" if rep.checked else "  not checked")
        return res
    if any(g.whole_ms is None for g in rep.gaps):
        print("  note: for at least one gap the whole milliseconds could not be read from the "
              "data bits; 0 assumed (time stamps after it may be off by whole ms)")
    fill = [(int(round(g.sample * wideband.DECIM)), int(round(g.missing * wideband.DECIM)))
            for g in rep.gaps]
    info = [dict(g.as_dict(), input_sample=p, missing_input=m) for g, (p, m) in
            zip(rep.gaps, fill)]
    print(f"Splitting again with {len(fill)} gap(s) filled with zeros …")
    t0 = time.time()
    res = wideband.split(args.file, args.format, args.fs, args.fc, out, progress=progress,
                         gaps=fill, gap_info=info)
    print(f"\n  done in {time.time() - t0:.0f} s – checking again …")
    again = gp.find_gaps(out["l1"], "int8", fs, report=print)
    print("  no gaps left" if not again.gaps and again.checked else
          "  not checked" if not again.gaps else
          f"  {len(again.gaps)} gap(s) left – sections: see 'gnsslab gaps {out['l1']}'")
    return res


def _rec_meta(path: str) -> dict:
    try:
        with open(path + ".rec.json", encoding="utf-8") as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return {}


def cmd_has(args):
    """Stage 17: Galileo E6 – search, tracking of E6-B/E6-C, C/NAV pages and the
    corrections of the High Accuracy Service (HAS)."""
    import numpy as np
    from . import acquisition as acq, e6, has, iq as iqm, tracking as tk
    _check_file(args.file)
    meta = _rec_meta(args.file)
    if args.fs == 4e6:
        args.fs = float(meta.get("fs") or e6.FS_BAND)
    fc = float(meta.get("fc") or (args.fc if args.fc != F_L1 else e6.F_E6))
    total = iqm.sample_count(args.file, args.format)
    start = int(args.skip * args.fs)
    end = total if args.duration is None else min(total, start + int(args.duration * args.fs))
    print(f"Galileo E6 in {args.file}: {args.fs / 1e6:g} MS/s, centre {fc / 1e6:.3f} MHz, "
          f"{(end - start) / args.fs:.0f} s")
    if abs(fc - e6.F_E6) > 2e6:
        sys.exit(f"the recording is not on the E6 band ({e6.F_E6 / 1e6:.2f} MHz, "
                 f"'gnsslab record --band e6')")
    x = iqm.read_iq(args.file, args.format, start, int(args.ms / 1000 * args.fs), remove_dc=True)
    par = e6.acq_params(fs=args.fs, ms=args.ms, doppler_center=e6.F_E6 - fc)
    res = acq.acquire(x, par, start_sample=start)
    found = res.found()
    print("  found: " + (", ".join(f"E{k.prn:02d} ({k.cn0_dbhz:.0f} dB-Hz)" for k in found)
                         or "none") + f" ({res.compute_time:.1f} s)")
    if not found:
        return
    tpar = tk.TrackParams(fs=args.fs, fmt=args.format, duration=(end - start) / args.fs)
    tracks = tk.track_all(args.file, tk.starts_from_acq(res.as_dict()), tpar,
                          processes=args.processes)
    chans, col = has.decode(tracks)
    masks: dict = {}
    for tr, ch in zip(tracks, chans):
        cn0 = tr.data["cn0"][np.isfinite(tr.data["cn0"])]
        dummies = sum(1 for _, p in ch.pages if p is None)
        print(f"  {tr.name}: {tr.status}, {np.median(cn0) if cn0.size else float('nan'):.1f} dB-Hz"
              + (f", pilot from {tr.pilot_from_s:.1f} s" if tr.pilot_from_s is not None else "")
              + f"; C/NAV pages {ch.crc_ok} (CRC failed {ch.crc_bad}), dummy {dummies}")
    print(f"  HAS pages: {col.received}, dummy pages: {col.dummies}, "
          f"messages: {len(col.messages)} (received again: {col.repeats})")
    out = {"stage": "has", "source": args.file, "channels": [], "messages": [],
           "t0_gps_tow": None}
    if meta.get("start_utc"):                # GPS/GST second of week at the first sample of the file
        out["gps_week"], out["t0_gps_tow"] = has.gps_tow_from_utc(meta["start_utc"])
    for tr, ch in zip(tracks, chans):
        out["channels"].append({"prn": tr.prn, "status": tr.status, "pages": ch.crc_ok,
                                "crc_failed": ch.crc_bad,
                                "dummy": sum(1 for _, p in ch.pages if p is None)})
    for m in col.messages:
        line = (f"    {m.t:6.1f} s  MID {m.mid:2d}, {m.k:2d} pages, "
                f"{has.HASS.get(m.hass, '?')}, from " + " ".join(f"E{p:02d}" for p in m.prns))
        item = {"t_s": round(m.t, 3), "mid": m.mid, "pages": m.k, "status": has.HASS.get(m.hass),
                "satellites": list(m.prns), "hex": m.data.hex()}
        if m.mt == 1:
            try:
                c = has.parse_mt1(m.data, masks)
            except ValueError as e:
                c, line = None, line + f" – unreadable: {e}"
            if c is not None:
                blocks = [n for n, f in zip(("mask", "orbit", "clock", "clock subset",
                                             "code biases", "phase biases"), c.flags) if f]
                line += f"; TOH {c.toh} s, mask {c.mask_id}, IOD set {c.iod_set}: " \
                    + ", ".join(blocks) + (f" ({c.note})" if c.note else "")
                item.update(toh=c.toh, mask_id=c.mask_id, iod_set=c.iod_set, blocks=blocks)
                if c.mask:
                    line += "\n      mask: " + "; ".join(
                        f"{g.gnss} {len(g.prns)} satellites" for g in c.mask)
                if c.orbit:
                    r = np.array([v[1:] for v in c.orbit.values()])
                    line += (f"\n      orbit: {len(r)} satellites, RMS radial "
                             f"{np.sqrt(np.mean(r[:, 0] ** 2)):.2f} m, in-track "
                             f"{np.sqrt(np.mean(r[:, 1] ** 2)):.2f} m, cross-track "
                             f"{np.sqrt(np.mean(r[:, 2] ** 2)):.2f} m")
                    item["orbit"] = {f"{g}{p}": v for (g, p), v in c.orbit.items()}
                if c.clock:
                    v = np.array([q for q in c.clock.values() if q is not None])
                    line += (f"\n      clock: {len(c.clock)} satellites"
                             + (f", RMS {np.sqrt(np.mean(v ** 2)):.2f} m" if v.size else "")
                             + (f", {sum(q is None for q in c.clock.values())} 'do not use'"
                                if any(q is None for q in c.clock.values()) else ""))
                    item["clock"] = {f"{g}{p}": q for (g, p), q in c.clock.items()}
                if c.code_bias:
                    n = sum(len(v) for v in c.code_bias.values())
                    line += f"\n      code biases: {n} values"
                    item["code_bias"] = {f"{g}{p}": q for (g, p), q in c.code_bias.items()}
                if c.phase_bias:
                    n = sum(len(v) for v in c.phase_bias.values())
                    line += f"\n      phase biases: {n} values"
        print(line)
        out["messages"].append(item)
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump(out, fh, indent=1)
        print(f"Result saved: {args.json}")


def cmd_pppb2b(args):
    """Stage 18: BeiDou PPP-B2b – search of the BeiDou-3 GEOs in an E5b recording,
    tracking, frames and the corrections they carry."""
    import numpy as np
    from . import acquisition as acq, b2b, has, iq as iqm, pppb2b as pp, tracking as tk
    _check_file(args.file)
    meta = _rec_meta(args.file)
    if args.fs == 4e6:
        args.fs = float(meta.get("fs") or b2b.FS_BAND)
    fc = float(meta.get("fc") or (args.fc if args.fc != F_L1 else b2b.F_B2B))
    total = iqm.sample_count(args.file, args.format)
    start = int(args.skip * args.fs)
    end = total if args.duration is None else min(total, start + int(args.duration * args.fs))
    print(f"BeiDou PPP-B2b in {args.file}: {args.fs / 1e6:g} MS/s, centre {fc / 1e6:.3f} MHz, "
          f"{(end - start) / args.fs:.0f} s")
    if abs(fc - b2b.F_B2B) > 2e6:
        sys.exit(f"the recording is not on the E5b band ({b2b.F_B2B / 1e6:.2f} MHz, "
                 f"'gnsslab record --band e5b')")
    x = iqm.read_iq(args.file, args.format, start, int(args.ms / 1000 * args.fs), remove_dc=True)
    par = b2b.acq_params(fs=args.fs, ms=args.ms, prns=b2b.GEO_PRNS,
                         doppler_center=b2b.F_B2B - fc)
    res = acq.acquire(x, par, start_sample=start)
    found = res.found()
    print("  GEOs found: " + (", ".join(f"C{k.prn:02d} ({k.cn0_dbhz:.0f} dB-Hz)" for k in found)
                              or "none (in view in East Asia and around it only)")
          + f" ({res.compute_time:.1f} s)")
    if not found:
        return
    tpar = tk.TrackParams(fs=args.fs, fmt=args.format, duration=(end - start) / args.fs)
    tracks = tk.track_all(args.file, tk.starts_from_acq(res.as_dict()), tpar,
                          processes=args.processes)
    out = {"stage": "pppb2b", "source": args.file, "channels": [], "messages": [],
           "t0_gps_tow": None}
    if meta.get("start_utc"):
        out["gps_week"], out["t0_gps_tow"] = has.gps_tow_from_utc(meta["start_utc"])
    store = pp.PppCorrections()
    t0 = out["t0_gps_tow"] or 0.0
    for tr in tracks:
        ch = pp.decode_track(tr)
        cn0 = tr.data["cn0"][np.isfinite(tr.data["cn0"])]
        counts = ", ".join(f"{n}× type {t}" for t, n in sorted(ch.counts().items()))
        off = sum(f.unavailable for f in ch.frames)
        print(f"  {tr.name}: {tr.status}, {np.median(cn0) if cn0.size else float('nan'):.1f} dB-Hz"
              f"; frames {len(ch.frames)} (failed {ch.failed})"
              + (f": {counts}" if counts else "")
              + (f"; {off} with 'PPP service unavailable'" if off else "")
              + (f" – {ch.note}" if ch.note else ""))
        out["channels"].append({"prn": tr.prn, "status": tr.status, "frames": len(ch.frames),
                                "failed": ch.failed, "counts": ch.counts(), "unavailable": off})
        for f in ch.frames:
            t_s = f.sample / args.fs
            out["messages"].append({"t_s": round(t_s, 3), "prn": tr.prn, "type": f.fields["mt"],
                                    "unavailable": f.unavailable,
                                    "bits": pp.message_bits_text(f.fields)})
    out["messages"].sort(key=lambda m: m["t_s"])
    for m in out["messages"]:                 # in the order of reception, as pos does
        bits = np.array([int(c) for c in m["bits"]], dtype=np.int8)
        store.add(pp.parse_message(bits), t0 + m["t_s"], m["unavailable"])
    for iodp, (sats, ssr) in sorted(store.masks.items()):
        by: dict = {}
        for s in sats:
            if s is not None:
                by[s[0]] = by.get(s[0], 0) + 1
        print(f"  mask IODP {iodp} (IOD SSR {ssr}): "
              + ", ".join(f"{n} {dict(bds='BDS', gps='GPS', galileo='Galileo').get(g, g)}"
                          for g, n in sorted(by.items())))
    if store.orbit:
        r = np.array([v[2:5] for v in store.orbit.values() if None not in v[2:5]])
        if r.size:
            print(f"  orbit: {len(store.orbit)} satellites, RMS radial "
                  f"{np.sqrt(np.mean(r[:, 0] ** 2)):.2f} m, along "
                  f"{np.sqrt(np.mean(r[:, 1] ** 2)):.2f} m, cross "
                  f"{np.sqrt(np.mean(r[:, 2] ** 2)):.2f} m")
    if store.clock:
        v = np.array([q[0] for q in store.clock.values() if q[0] is not None])
        print(f"  clock: {len(store.clock)} satellites"
              + (f", RMS {np.sqrt(np.mean(v ** 2)):.2f} m" if v.size else ""))
    if store.dcb:
        print(f"  code biases: {sum(len(v[0]) for v in store.dcb.values())} values of "
              f"{len(store.dcb)} satellites")
    if store.skipped:
        print("  not usable: " + ", ".join(f"{n}× {k}" for k, n in sorted(store.skipped.items())))
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump(out, fh, indent=1)
        print(f"Result saved: {args.json}")


def cmd_gaps(args):
    """Dropped samples (hackrf_transfer overruns) in a recording: find, optionally fill."""
    from . import gaps as gp
    from .iq import write_iq
    _check_file(args.file)
    meta = _rec_meta(args.file)
    if args.fs == 4e6 and meta.get("fs") and float(meta["fs"]) != args.fs:
        args.fs = float(meta["fs"])                  # from NAME.rec.json, as 'info' does
        print(f"  sample rate {args.fs / 1e6:g} MS/s taken from {args.file}.rec.json")
    fc = meta.get("fc", args.fc)
    band = args.band or gp.band_of(fc)
    print(f"Searching {args.file} for dropped samples ("
          + {"gps": "GPS L1", "l5": "L5 band", "e5b": "E5b band",
             "l2c": "GPS L2C", "b3i": "BeiDou B3I", "g2": "GLONASS G2",
             "glonass": "GLONASS"}[band] + ") …")
    try:
        rep = gp.find_gaps(args.file, args.format, args.fs, report=print, band=band, fc=fc)
    except ValueError as e:
        sys.exit(str(e))
    for h in rep.notes:
        print("  note: " + h)
    if meta.get("overruns"):
        print(f"  hackrf_transfer reported {sum(o['count'] for o in meta['overruns'])} "
              f"overrun(s) at " + ", ".join(f"{o['t_s']:.0f} s" for o in meta["overruns"]))
    from .position import sat_label
    print("  satellites used: " + ", ".join(sat_label(p) for p in rep.prns)
          + f"; {rep.usable} of {rep.probes} probes usable over {rep.duration_s:.0f} s")
    if not rep.gaps:
        print("  no gaps found" if rep.checked else "  not checked")
    else:
        edges = [0.0] + [g.time_s for g in rep.gaps] + [rep.duration_s]
        longest = max(range(len(edges) - 1), key=lambda i: edges[i + 1] - edges[i])
        print(f"  clean sections: " + ", ".join(f"{a:.1f}–{b:.1f} s" for a, b in
                                                zip(edges[:-1], edges[1:]))
              + f"; longest: --skip {edges[longest] * 1000 + 500:.0f} --duration "
              f"{edges[longest + 1] - edges[longest] - 1:.0f}")
    if args.json:
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump(rep.as_dict(), fh, indent=1)
        print(f"Result saved: {args.json}")
    if args.repair and rep.gaps:
        from .wideband import GapFiller
        if os.path.exists(args.repair) and not args.overwrite:
            sys.exit(f"{args.repair} already exists (--overwrite to replace it).")
        src = GapFiller(args.file, args.format, [(g.sample, int(round(g.missing)))
                                                 for g in rep.gaps])
        pos, block = 0, 1 << 22
        while pos < src.total:
            write_iq(args.repair, src.read(pos, block), args.format, append=pos > 0)
            pos += block
        print(f"Repaired copy (zeros in the gaps): {args.repair}")


# --------------------------------------------------------------------------- main

def _tracking_options(p):
    p.add_argument("--system", choices=("gps", "galileo", "beidou", "b1i", "glonass")
                   + L5_BAND + L5_COMBOS + E5B_BAND + E5B_COMBOS + L2_BAND + B3_BAND
                   + G2_BAND + ("both", "all"),
                   default="gps",
                   help="gps (C/A), galileo (E1, stage 6B), beidou (B1C, stage 7), "
                        "b1i (BeiDou B1I, a band file of 'gnsslab split'), "
                        "glonass (L1OF band file, 'gnsslab record --glonass', stage 9), "
                        "l5 / e5a / b2a (GPS L5, Galileo E5a, BeiDou B2a from an L5 band "
                        "file, 'gnsslab record --band l5', stage 10) or combined with + "
                        "(l5+e5a, l5+b2a, e5a+b2a, l5+e5a+b2a), "
                        "e5b / b2b / b2i (Galileo E5b, BeiDou B2b, BeiDou B2I from an E5b band "
                        "file, 'gnsslab record --band e5b', stages 14 and 22) or combined, "
                        "for example e5b+b2b+b2i, "
                        "l2c (GPS L2C, 'gnsslab record --band l2', stage 15), "
                        "b3i (BeiDou B3I, 'gnsslab record --band b3', stage 19), "
                        "g2 (GLONASS L2OF, 'gnsslab record --band g2', stage 21), "
                        "both (GPS + Galileo) or all three – default gps")
    p.add_argument("--b1i", metavar="FILE",
                   help="add BeiDou B1I from this band file of the same wideband recording "
                        "('gnsslab split': NAME_b1i.bin with NAME_l1.bin as FILE)")
    p.add_argument("--acq", metavar="JSON",
                   help="start values from 'gnsslab acq --json'; otherwise a search runs first")
    p.add_argument("--prn", type=_prn_list, default=None,
                   help="only these PRNs (default: all found)")
    p.add_argument("--duration", type=float, default=None,
                   help="tracked duration [s] (default: everything)")
    p.add_argument("--coh-ms", type=int, default=10, choices=[1, 2, 4, 5, 10, 20],
                   help="coherent integration in PLL mode [ms] (default 10)")
    p.add_argument("--bn-pll", type=float, default=8.0, help="PLL bandwidth [Hz] (default 8)")
    p.add_argument("--bn-fll", type=float, default=1.0,
                   help="FLL assist in PLL mode [Hz] (default 1, 0 = off)")
    p.add_argument("--bn-dll", type=float, default=0.5, help="DLL bandwidth [Hz] (default 0.5)")
    p.add_argument("--no-pilot", action="store_true",
                   help="L5, E5a, B2a, E5b: follow the data component alone, not the pilot")
    p.add_argument("--correlator-spacing", type=float, default=1.0,
                   help="early–late spacing [chips] (default 1)")
    p.add_argument("--processes", type=int, default=0,
                   help="parallel processes (default: one core per channel)")
    # only for the built-in acquisition (without --acq)
    p.add_argument("--ms", type=int, default=20, help="acquisition: ms (default 20)")
    p.add_argument("--skip", type=float, default=100, help="acquisition: skip the beginning [ms]")
    p.add_argument("--doppler", type=_number, default=10000, help="acquisition: search range ± [Hz]")
    p.add_argument("--refine", type=int, default=400, metavar="MS",
                   help="acquisition: refinement with MS ms (default 400, 0 = off)")
    p.add_argument("--long-ms", type=int, default=200, metavar="MS",
                   help="acquisition: with fewer than 4 detections retry with MS ms "
                        "(default 200, 0 = off)")
    _drift_option(p)


def _spaceweather_options(p):
    p.add_argument("--no-spaceweather", action="store_true",
                   help="stage 8: ignore the space weather files (Kp, solar wind, X-rays)")
    p.add_argument("--spaceweather-dir", metavar="DIR",
                   help="folder of the space weather files (default: the data folder of "
                        "'gnsslab spaceweather fetch')")


def _drift_option(p):
    p.add_argument("--no-stored-drift", action="store_true",
                   help="neither use nor store the receiver clock drift of the last "
                        "position fix (start value of the frequency offset of the search)")


def _hackrf_options(p):
    p.add_argument("--fs", type=_number, default=4e6, help="sample rate [Hz] (default 4e6)")
    p.add_argument("--fc", type=_number, default=F_L1, help="centre frequency [Hz] (default L1)")
    p.add_argument("--lna", type=int, default=32,
                   help="LNA gain 0–40 dB in 8 dB steps (default 32)")
    p.add_argument("--vga", type=int, default=30,
                   help="VGA gain 0–62 dB in 2 dB steps (default 30)")
    p.add_argument("--amp", action="store_true", help="switch on the RF preamplifier (+14 dB)")
    p.add_argument("--no-antenna-power", action="store_true",
                   help="switch off the bias tee (3.3 V for an active antenna)")


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="gnsslab",
        description="GNSS-Lab – GNSS software receiver for GPS L1 C/A, Galileo E1 and BeiDou B1C "
                    "(HackRF One, receive only)")
    ap.add_argument("--version", action="version", version=f"gnsslab {__version__}")
    sub = ap.add_subparsers(dest="command", metavar="COMMAND")

    p = sub.add_parser("info", help="level, clipping, DC and spectrum of a recording")
    _common_input(p)
    p.add_argument("--section", type=float, default=1.0, help="section length [s] (default 1)")
    p.add_argument("--rows", type=int, default=20, help="max. table rows (default 20)")
    p.add_argument("--plot", action="store_true", help="show spectrum/level plot")
    p.add_argument("--save", metavar="PNG", help="save the plot to a file")
    p.set_defaults(func=cmd_info)

    p = sub.add_parser("record", help="record with the HackRF (receive only)")
    p.add_argument("output", help="target file (int8, like hackrf_transfer)")
    p.add_argument("--duration", type=float, default=60.0, help="duration [s] (default 60)")
    p.add_argument("--serial", metavar="DIGITS",
                   help="which HackRF (its serial number, or the end of it; default: the first "
                        "one found); written to NAME.rec.json")
    _hackrf_options(p)
    p.add_argument("--bandwidth", type=_number, default=None,
                   help="baseband filter [Hz] (1.75M … 28M; default: hackrf_transfer's "
                        "choice, 0.75 × fs)")
    p.add_argument("--wide", action="store_true",
                   help="wideband recording for GPS/Galileo/B1C and BeiDou B1I: "
                        "20 MS/s at 1568.259 MHz, 20 MHz filter (40 MB/s) – then "
                        "'gnsslab split'")
    p.add_argument("--glonass", action="store_true",
                   help="GLONASS L1OF band (stage 9): 10 MS/s at 1601.71875 MHz, 9 MHz "
                        "filter (20 MB/s) – then gnsslab pos FILE --system glonass")
    p.add_argument("--band", default=None,
                   help="frequency plan of a band (l1, wide, glonass, l5, e5b, l2, g2, b3, e6 – "
                        "see 'gnsslab bands'); sets --fs, --fc and the filter")
    p.add_argument("--overwrite", action="store_true", help="replace an existing file")
    p.add_argument("--buffer-mb", type=float, default=1024,
                   help="RAM buffer between the HackRF and the disk [MB] (default 1024 = "
                        "25 s at 20 MS/s): takes up stalls of the disk that would make the "
                        "HackRF drop samples")
    p.set_defaults(func=cmd_record)

    p = sub.add_parser("bands", help="list the frequency bands: recording plan and what "
                                     "GNSS-Lab processes")
    p.set_defaults(func=cmd_bands)

    p = sub.add_parser("spaceweather",
                       help="stage 8: space weather (Kp, solar wind, X-rays) – fetch, show")
    p.add_argument("action", nargs="?", default="show",
                   choices=("show", "status", "fetch", "import"),
                   help="show (default): conditions at a time; status: what the files cover; "
                        "fetch: load the current NOAA SWPC values (internet); "
                        "import: take over files from elsewhere (e.g. GFZ Kp)")
    p.add_argument("files", nargs="*", help="import: SWPC JSON or GFZ Kp text files")
    p.add_argument("--time", help="show: UTC time 'YYYY-MM-DD HH:MM' (default: now)")
    p.add_argument("--recording", metavar="FILE",
                   help="show: at the start of this recording (NAME.rec.json or file time)")
    p.add_argument("--fs", type=_number, default=4e6,
                   help="sample rate of --recording without metadata (default 4e6)")
    p.add_argument("--dir", help="folder of the files (default: data folder)")
    p.add_argument("--json", metavar="FILE", help="show: save the conditions as JSON")
    p.set_defaults(func=cmd_spaceweather)

    p = sub.add_parser("adsb", help="stage 11: aircraft as GNSS observers – online ADS-B "
                                    "data (NIC/NACp) of a region (internet)")
    p.add_argument("--locator", default="JO31jf",
                   help="centre as Maidenhead locator (default JO31jf)")
    p.add_argument("--center", metavar="LAT,LON", help="centre in decimal degrees instead")
    p.add_argument("--radius", type=float, default=150.0, help="radius [NM] (default 150, "
                   "at most 250)")
    p.add_argument("--round", type=float, default=0.5,
                   help="round the centre sent in the query to … ° (default 0.5)")
    p.add_argument("--source", choices=("adsb.lol", "adsb.fi"), default="adsb.lol",
                   help="adsb.lol (ODbL, default) or adsb.fi (personal non-commercial use)")
    p.add_argument("--list", action="store_true", help="list the aircraft")
    p.add_argument("--json", metavar="FILE", help="save the assessment (positions relative "
                   "to the rounded centre in km)")
    p.set_defaults(func=cmd_adsb)

    p = sub.add_parser("aircraft", help="stage 20: own reception of aircraft (ADS-B, 1090 MHz) with a "
                                        "HackRF or from a recording")
    p.add_argument("file", nargs="?", help="recording at 1090 MHz (default: live with the HackRF)")
    p.add_argument("--fs", type=_number, default=4e6, help="sample rate of the recording (default 4M)")
    p.add_argument("--format", default="int8", help="format of the recording (default int8)")
    p.add_argument("--speed", type=float, default=0.0, help="replay speed (1 = real time, default 0 = "
                   "as fast as possible)")
    p.add_argument("--place", metavar="LAT,LON", help="place of the receiver, for distances (stays "
                   "in this computer)")
    p.add_argument("--duration", type=float, help="stop after … s")
    p.add_argument("--interval", type=float, default=5.0, help="list every … s (default 5)")
    p.add_argument("--serial", help="which HackRF (last digits of its serial number)")
    p.add_argument("--lna", type=int, default=24, help="LNA gain 0–40 dB in steps of 8 (default 24)")
    p.add_argument("--vga", type=int, default=30, help="VGA gain 0–62 dB in steps of 2 (default 30)")
    p.add_argument("--antenna-power", action="store_true", help="3.3 V through the antenna cable, at "
                   "most 50 mA (default off)")
    p.add_argument("--capture", metavar="FILE", help="also save the samples")
    p.add_argument("--kml", metavar="FILE", help="save the paths of the aircraft for Google Earth and "
                                                 "similar programs")
    p.add_argument("--json", metavar="FILE", help="save the aircraft at the end (readsb format)")
    p.add_argument("--synth", metavar="FILE", help="write synthetic aircraft to a file instead")
    p.add_argument("--count", type=int, default=8, help="--synth: number of aircraft (default 8)")
    p.set_defaults(func=cmd_aircraft)

    p = sub.add_parser("sky", help="sky forecast from the stored almanacs: satellites and "
                                   "geometry of the next hours, best times")
    p.add_argument("--system", default="all",
                   help="signals joined with + (gps, galileo, beidou, glonass, g2, l5, e5a, …), "
                        "both or all (GPS, Galileo, BeiDou; default)")
    p.add_argument("--locator", default="JO31jf", help="place (Maidenhead locator)")
    p.add_argument("--hours", type=float, default=24.0, help="how far ahead (default 24)")
    p.add_argument("--step", type=float, default=30.0, help="minutes between the lines (default 30)")
    p.add_argument("--mask", type=float, default=10.0, help="lowest elevation [°] (default 10)")
    p.add_argument("--azimuth", type=_sector, metavar="FROM-TO",
                   help="only this part of the sky, clockwise, e.g. 90-270 for a window to the south")
    p.add_argument("--pdop", type=float, default=6.0, help="best times: PDOP up to this (default 6)")
    p.add_argument("--learn", nargs="+", metavar="JSON",
                   help="learn the view of the antenna from results of own live runs "
                        "(gnsslab live --json), then use it")
    p.add_argument("--auto-learn", choices=("on", "off"),
                   help="learn after every live run (command line and tab 6); stays as set")
    p.add_argument("--view", action="store_true", help="only directions of the learned view")
    p.add_argument("--view-file", metavar="JSON", help="learned view (default: data folder)")
    p.add_argument("--cache", metavar="JSON", help="almanacs (default: data folder)")
    p.add_argument("--json", metavar="FILE", help="save as JSON")
    p.set_defaults(func=cmd_sky)

    p = sub.add_parser("satstatus", help="stage 12: satellite status of the operators "
                                         "(NAVCEN for GPS, GSC for Galileo; internet)")
    p.add_argument("--system", default="gps+galileo",
                   help="gps, galileo, beidou, joined with + (default gps+galileo)")
    p.add_argument("--all", action="store_true", help="list the usable satellites too")
    p.add_argument("--max-age", type=float, default=3600.0,
                   help="use the cached pages if younger than … s (default 3600)")
    p.add_argument("--json", metavar="FILE", help="save as JSON (and FILE.txt)")
    p.set_defaults(func=cmd_satstatus)

    p = sub.add_parser("split", help="split a wideband recording into the L1 and B1I bands")
    p.add_argument("file", help="wideband IQ file ('gnsslab record --wide')")
    from .wideband import WIDE_FC, WIDE_FS
    p.add_argument("--fs", type=_number, default=WIDE_FS, help="sample rate [Hz] (default 20e6)")
    p.add_argument("--fc", type=_number, default=WIDE_FC,
                   help="centre frequency [Hz] (default 1568.259M)")
    p.add_argument("--format", default="int8", help="sample format (default int8)")
    p.add_argument("--overwrite", action="store_true", help="replace existing band files")
    p.add_argument("--output-dir", metavar="DIR",
                   help="write the band files there (default: next to the recording)")
    p.add_argument("--no-gap-check", action="store_true",
                   help="do not search for dropped samples (and do not fill them)")
    p.set_defaults(func=cmd_split)

    p = sub.add_parser("live", help="stage 5: live operation with the HackRF (or replay)")
    p.add_argument("--file", help="replay a recording instead of the HackRF")
    p.add_argument("--speed", type=float, default=1.0,
                   help="replay: 1 = real time, 0 = as fast as possible (default 1)")
    p.add_argument("--format", default="int8", help="sample format of the file (default int8)")
    _hackrf_options(p)
    p.add_argument("--capture", metavar="BIN", help="also write the raw data to a file")
    p.add_argument("--serial", metavar="DIGITS",
                   help="which HackRF (its serial number, or the end of it; default: the first "
                        "one found)")
    p.add_argument("--second-system", metavar="SYSTEM",
                   help="stage 16: a second HackRF receives these signals at the same time "
                        "(as --system, another band); needs --second-serial (or "
                        "--second-file for a replay)")
    p.add_argument("--second-serial", metavar="DIGITS",
                   help="serial number (or its end) of the second HackRF")
    p.add_argument("--second-lna", type=int, default=None,
                   help="LNA gain of the second HackRF (default: as --lna)")
    p.add_argument("--second-vga", type=int, default=None,
                   help="VGA gain of the second HackRF (default: as --vga)")
    p.add_argument("--second-no-antenna-power", action="store_true",
                   help="switch off the bias tee of the second HackRF")
    p.add_argument("--second-capture", metavar="BIN",
                   help="also write the raw data of the second HackRF to a file")
    p.add_argument("--second-file", metavar="FILE",
                   help="replay: recording of the second HackRF made together with --file")
    p.add_argument("--second-fs", type=_number, default=None,
                   help="replay: sample rate of --second-file (default: that of the band)")
    p.add_argument("--sync", action="store_true",
                   help="the two HackRFs share one clock (CLKOUT → CLKIN): only a constant "
                        "offset between their streams is estimated")
    p.add_argument("--duration", type=float, default=None, help="stop after this many seconds")
    p.add_argument("--interval", type=float, default=1.0, help="position every … s (default 1)")
    p.add_argument("--mask", type=float, default=5.0, help="elevation mask [°] (default 5)")
    p.add_argument("--no-iono", action="store_true", help="without ionosphere correction")
    p.add_argument("--no-tropo", action="store_true", help="without troposphere correction")
    p.add_argument("--reference", default="JO31jf", help="locator for the check ('' = none)")
    p.add_argument("--system", choices=("gps", "galileo", "beidou", "both", "all", "glonass")
                   + L5_BAND + L5_COMBOS + E5B_BAND + E5B_COMBOS + L2_BAND + B3_BAND
                   + G2_BAND,
                   default="gps",
                   help="satellite systems (default gps; both = GPS + Galileo, stage 6B; "
                        "all = GPS + Galileo + BeiDou, stage 7; glonass = GLONASS L1OF "
                        "alone on its own band, 10 MS/s at 1601.71875 MHz, stage 9; "
                        "l5, e5a, b2a or combined such as l5+e5a+b2a = the L5 band, "
                        "10 MS/s at 1176.45 MHz, stage 10; e5b, b2b, b2i or e5b+b2b+b2i = the E5b "
                        "band, 10 MS/s at 1207.14 MHz, stages 14 and 22; l2c = GPS L2C, "
                        "4 MS/s at 1227.60 MHz, stage 15; b3i = BeiDou B3I, "
                        "10 MS/s at 1268.52 MHz, stage 19; g2 = GLONASS L2OF, "
                        "10 MS/s at 1245.78125 MHz, stage 21)")
    p.add_argument("--wide", action="store_true",
                   help="wideband mode: 20 MS/s at 1568.259 MHz (HackRF or a wideband "
                        "recording with --file), split live into L1 and B1I – adds BeiDou B1I")
    p.add_argument("--no-d2", action="store_true",
                   help="wideband: do not apply the BeiDou D2 corrections of the GEOs (beta)")
    p.add_argument("--cache", metavar="JSON",
                   help="ephemeris cache (default: data folder; off for replay)")
    p.add_argument("--no-cache", action="store_true", help="do not use the cache")
    _drift_option(p)
    p.add_argument("--status-every", type=float, default=1.0,
                   help="status line every … s (default 1)")
    p.add_argument("--json", metavar="FILE", help="save the solutions as JSON at the end")
    p.add_argument("--no-guard", action="store_true",
                   help="switch off the jamming and spoofing guard")
    p.add_argument("--stationary", action="store_true",
                   help="stage 13: the antenna stands still – the guard reports when the "
                        "position moves")
    _spaceweather_options(p)
    _osnma_options(p)
    p.add_argument("--sbas", action="store_true",
                   help="stage 6D: receive EGNOS/SBAS and apply its corrections")
    p.add_argument("--sbas-test", action="store_true",
                   help="use SBAS corrections even while type 0 (test mode) is sent")
    p.add_argument("--sbas-ranging", action="store_true",
                   help="use the SBAS satellites as additional ranging sources (with --sbas)")
    p.add_argument("--sbas-ranging-anyway", action="store_true",
                   help="… also when they send URA 15 (no ranging offered; experiment)")
    p.add_argument("--adsb", action="store_true",
                   help="stage 11: online ADS-B data of the aircraft in the region as a guard "
                        "source (HackRF only; sends a point rounded to 0.5°; internet)")
    p.add_argument("--aircraft", metavar="SERIAL", help="stage 20: receive aircraft with this further "
                   "HackRF (last digits of its serial number) for the guard, no internet")
    p.add_argument("--aircraft-file", metavar="FILE", help="a recording at 1090 MHz (4 MS/s) instead")
    p.add_argument("--aircraft-lna", type=int, default=24, help="its LNA gain (default 24)")
    p.add_argument("--aircraft-vga", type=int, default=30, help="its VGA gain (default 30)")
    p.add_argument("--aircraft-power", action="store_true", help="3.3 V through its antenna cable, at "
                   "most 50 mA (default off)")
    p.add_argument("--adsb-source", choices=("adsb.lol", "adsb.fi"), default="adsb.lol",
                   help="source of the aircraft data (default adsb.lol)")
    p.add_argument("--adsb-radius", type=float, default=150.0, help="radius [NM] (default 150)")
    p.add_argument("--adsb-interval", type=float, default=300.0,
                   help="query every … s (default 300; adsb.lol allows 500 a day)")
    p.add_argument("--satstatus-file", metavar="FILE",
                   help="stage 12: write the satellite status (signal and operators) to FILE "
                        "as JSON and FILE.txt every minute (default live: satstatus.json in "
                        "the data folder; '' = off)")
    p.add_argument("--satstatus-online", action="store_true",
                   help="stage 12: compare with the status pages of NAVCEN (GPS) and GSC "
                        "(Galileo), at most once an hour (internet)")
    _estimator_options(p)
    p.set_defaults(func=cmd_live)

    p = sub.add_parser("guard", help="stage 6: check a recording for jamming and spoofing")
    p.add_argument("file", help="IQ file")
    p.add_argument("--fs", type=_number, default=4e6, help="sample rate [Hz] (default 4e6)")
    p.add_argument("--format", default="int8", help="sample format (default int8)")
    p.add_argument("--speed", type=float, default=0.0,
                   help="0 = as fast as possible (default), 1 = real time")
    p.add_argument("--duration", type=float, default=None, help="only the first … s")
    p.add_argument("--reference", default="JO31jf",
                   help="reference location as locator ('' = do not check the distance)")
    p.add_argument("--start-time", metavar="TIME",
                   help="computer clock at the first sample: 'YYYY-MM-DD HH:MM:SS' (local time) or "
                        "Unix seconds; otherwise from the file name (gps_live_…), otherwise no "
                        "time check")
    p.add_argument("--cache", metavar="JSON",
                   help="ephemeris cache for comparison (default: none)")
    p.add_argument("--save", metavar="PNG", help="save the history as an image")
    p.add_argument("--show", action="store_true", help="show the history in a window")
    p.add_argument("--json", metavar="FILE", help="save the finding as JSON")
    p.add_argument("--stationary", action="store_true",
                   help="the antenna stands still: report when the position moves (stage 13)")
    p.add_argument("--second-band", metavar="JSON",
                   help="positions of a second band of the same antenna ('gnsslab pos --json', "
                        "e.g. of the L5 recording): report when only one band moves (stage 13)")
    p.set_defaults(func=cmd_guard)

    p = sub.add_parser("synth", help="generate a synthetic GPS recording (file only)")
    p.add_argument("output", help="output file (OUTPUT.json with expected values is written too)")
    p.add_argument("--duration", type=float, default=1.0, help="duration [s] (default 1)")
    p.add_argument("--fs", type=_number, default=4e6, help="sample rate [Hz] (default 4e6)")
    p.add_argument("--format", default="int8", help="sample format (default int8)")
    p.add_argument("--ppm", type=float, default=0.5,
                   help="receiver crystal offset [ppm] (default 0.5 like a TCXO)")
    p.add_argument("--level", type=float, default=-31.5, help="level [dBFS] (default −31.5)")
    p.add_argument("--dc", type=float, default=0.0, help="DC offset [LSB] (default 0)")
    p.add_argument("--seed", type=int, default=None, help="random seed (reproducible)")
    p.add_argument("--sat", type=_parse_sat, action="append",
                   help="satellite PRN[:DOPPLER[:CODEPHASE[:CN0]]], can be repeated; "
                        "without it a random constellation")
    p.add_argument("--count", type=int, default=8, help="number of random satellites (default 8)")
    p.add_argument("--galileo", type=int, default=0, metavar="N",
                   help="add N random Galileo E1 satellites (stage 6B; random data symbols)")
    p.add_argument("--beidou", type=int, default=0, metavar="N",
                   help="add N random BeiDou-3 B1C satellites (stage 7)")
    p.add_argument("--glonass", action="store_true",
                   help="GLONASS L1OF band file at 1601.71875 MHz instead (stage 9; use "
                        "--fs 10M for all 14 channels; with --locator orbit-consistent)")
    p.add_argument("--g2", action="store_true",
                   help="GLONASS L2OF band file at 1245.78125 MHz instead (stage 21; as --glonass)")
    p.add_argument("--l5", action="store_true",
                   help="GPS L5 band file at 1176.45 MHz instead (stage 10; use --fs 20M "
                        "like the HackRF, at least 12M; with --locator orbit-consistent)")
    p.add_argument("--e5a", action="store_true",
                   help="Galileo E5a in the L5 band file (stage 10; alone or with --l5 – "
                        "--count then per system)")
    p.add_argument("--b2a", action="store_true",
                   help="BeiDou B2a in the L5 band file (stage 10; alone or with --l5/--e5a – "
                        "--count then per system)")
    p.add_argument("--e5b", action="store_true",
                   help="Galileo E5b band file at 1207.14 MHz instead (stage 14; --fs 20M)")
    p.add_argument("--b2b", action="store_true",
                   help="BeiDou B2b in the E5b band file (stage 14; alone or with --e5b – "
                        "--count then per system)")
    p.add_argument("--b2i", action="store_true",
                   help="BeiDou B2I in the E5b band file (stage 22; alone or with --e5b/--b2b – "
                        "--count then per system)")
    p.add_argument("--l2c", action="store_true",
                   help="GPS L2C file at 1227.60 MHz instead (stage 15; 4 MS/s is enough)")
    p.add_argument("--b3i", action="store_true",
                   help="BeiDou B3I file at 1268.52 MHz instead (stage 19; use --fs 10M or 20M)")
    p.add_argument("--cn0-min", type=float, default=38.0, help="min. random C/N0 [dB-Hz]")
    p.add_argument("--cn0-max", type=float, default=50.0, help="max. random C/N0 [dB-Hz]")
    p.add_argument("--tow", type=float, default=300628.0,
                   help="transmit time at the start of the file [s of GPS week] (default 300628: "
                        "subframe 1 starts after 2 s)")
    p.add_argument("--week", type=int, default=2448, help="GPS week (default 2448)")
    p.add_argument("--random-bits", action="store_true",
                   help="random bits instead of a navigation message")
    p.add_argument("--locator", metavar="LOCATOR",
                   help="orbit-consistent signal for a receiver at this locator "
                        "(example ephemerides; --count = at most this many satellites)")
    p.add_argument("--jammer", type=_parse_jammer, action="append", metavar="KIND:JS[:F[:S[:E]]]",
                   help="jammer: cw or noise, J/S [dB], frequency, start, end [s]; "
                        "e.g. cw:25:200k:10 – can be repeated")
    p.add_argument("--spoofer", type=_parse_spoofer, metavar="LOC[:START[:CN0[:DT]]]",
                   help="spoofer faking position LOC (and time offset DT s); "
                        "only with --locator. File only – never transmit!")
    p.set_defaults(func=cmd_synth)

    p = sub.add_parser("acq", help="stage 1: satellite search (acquisition)")
    _common_input(p)
    p.add_argument("--system", choices=("gps", "galileo", "beidou", "b1i", "glonass", "l5",
                                        "e5a", "b2a", "e5b", "b2b", "b2i", "l2c", "b3i", "g2"),
                   default="gps",
                   help="gps (C/A), galileo (E1, stage 6B), beidou (B1C, stage 7), b1i "
                        "(BeiDou B1I, band file of 'gnsslab split'), glonass (L1OF band "
                        "file, stage 9), l5, e5a or b2a (GPS L5 / Galileo E5a / BeiDou B2a in an L5 band "
                        "file, stage 10), e5b, b2b or b2i (Galileo E5b / BeiDou B2b / BeiDou B2I in an "
                        "E5b band file, stages 14 and 22), l2c (GPS L2C, stage 15), b3i (BeiDou B3I, "
                        "stage 19), g2 (GLONASS L2OF, stage 21) – default gps")
    p.add_argument("--ms", type=int, default=None,
                   help="integration [ms], code periods summed non-coherently "
                        "(default 20 for GPS, 40 for Galileo, 100 for L2C)")
    p.add_argument("--skip", type=float, default=100,
                   help="skip at the beginning [ms] – settling (default 100)")
    p.add_argument("--doppler", type=_number, default=10000,
                   help="Doppler search range ± [Hz] (default 10k for a TCXO; without TCXO 40k)")
    p.add_argument("--step", type=_number, default=None,
                   help="Doppler step [Hz] (default 250 for GPS, 125 for Galileo)")
    p.add_argument("--center", type=_number, default=0.0,
                   help="centre of the search range [Hz] (default 0)")
    p.add_argument("--threshold", type=float, default=2.0,
                   help="minimum ratio peak/side peak (default 2.0)")
    p.add_argument("--significance", type=float, default=10.0,
                   help="minimum significance (peak above noise in σ), alternative to the "
                        "threshold (default 10)")
    p.add_argument("--max-sat-doppler", type=_number, default=6000,
                   help="plausibility limit sat Doppler ± [Hz] (default 6000)")
    p.add_argument("--max-ppm", type=float, default=5.0,
                   help="plausibility limit crystal offset [ppm] (default 5 for a TCXO)")
    p.add_argument("--prn", type=_prn_list, default=None,
                   help="PRN selection, e.g. 1-32 or 3,7,12 (default all: GPS 1-32, "
                        "Galileo 1-36)")
    p.add_argument("--refine", type=int, metavar="MS", default=0,
                   help="second pass for PRNs not found, with MS ms in a narrow window "
                        "around the offset (e.g. 80)")
    p.add_argument("--no-code-doppler", action="store_true",
                   help="switch off the code Doppler correction (for comparison)")
    p.add_argument("--json", metavar="FILE",
                   help="save the result as JSON (hand-over to tracking)")
    p.add_argument("--plot", action="store_true", help="show plots")
    p.add_argument("--save", metavar="PNG", help="save the plot to a file")
    p.add_argument("--surface", type=int, metavar="PRN",
                   help="PRN for the correlation surface (default: strongest)")
    p.add_argument("--no-truth", action="store_true",
                   help="no comparison with the expected values in FILE.json")
    p.set_defaults(func=cmd_acq)

    p = sub.add_parser("track", help="stage 2: follow satellites (tracking)")
    _common_input(p)
    _tracking_options(p)
    p.add_argument("--npz", metavar="FILE", help="save the tracks (hand-over to stage 3)")
    p.add_argument("--plot", action="store_true", help="show plots")
    p.add_argument("--save", metavar="PNG", help="save the plot to a file")
    p.add_argument("--channel", type=int, metavar="PRN", help="detailed view of one channel")
    p.set_defaults(func=cmd_track)

    p = sub.add_parser("trackplot", help="show saved tracking results")
    p.add_argument("tracks", help=".npz file from 'gnsslab track --npz'")
    p.add_argument("--channel", type=int, metavar="PRN", help="detailed view of one channel")
    p.add_argument("--plot", action="store_true", help="show plots (default without --save)")
    p.add_argument("--save", metavar="PNG", help="save the plot to a file")
    p.set_defaults(func=cmd_trackplot)

    p = sub.add_parser("nav", help="stage 3: decode the navigation message")
    _common_input(p)
    p.add_argument("--tracks", metavar="NPZ",
                   help="saved tracks from 'gnsslab track --npz' (otherwise tracking runs)")
    _tracking_options(p)
    p.add_argument("--json", metavar="FILE", help="save the result as JSON (hand-over to stage 4)")
    p.add_argument("--plot", action="store_true", help="show the bit stream")
    p.add_argument("--save", metavar="PNG", help="save the plot to a file")
    p.add_argument("--no-truth", action="store_true",
                   help="no comparison with FILE.json (synthetic expected values)")
    _osnma_options(p)
    p.set_defaults(func=cmd_nav)

    p = sub.add_parser("pos", help="stage 4: determine the position")
    p.add_argument("--isb", choices=("auto", "estimate", "fixed"), default="auto",
                   help="GPS–Galileo and GPS–BeiDou receiver bias: auto = estimate with ≥ 2 "
                        "satellites of the system and one measurement more than unknowns, "
                        "estimate = always, fixed = 0 (only GGTO/BGTO)")
    p.add_argument("--klobuchar", action="store_true",
                   help="all satellites with the GPS ionosphere model (Klobuchar) "
                        "instead of BDGIM and NeQuick G")
    p.add_argument("--no-d2", action="store_true",
                   help="do not apply the BeiDou D2 corrections of the GEOs (beta): Δt for "
                        "the B1I satellites and the ionosphere grid over China")
    _common_input(p)
    p.add_argument("--tracks", metavar="NPZ",
                   help="saved tracks from 'gnsslab track --npz' (otherwise tracking runs)")
    _tracking_options(p)
    p.add_argument("--interval", type=float, default=1.0, help="epoch spacing [s] (default 1)")
    p.add_argument("--mask", type=float, default=5.0, help="elevation mask [°] (default 5)")
    p.add_argument("--no-iono", action="store_true", help="without ionosphere correction")
    p.add_argument("--no-tropo", action="store_true", help="without troposphere correction")
    p.add_argument("--reference", default="JO31jf",
                   help="locator for the plausibility check (default JO31jf, '' = none)")
    p.add_argument("--json", metavar="FILE", help="save the result as JSON")
    p.add_argument("--plot", action="store_true", help="show plots")
    p.add_argument("--save", metavar="PNG", help="save the plot to a file")
    p.add_argument("--has", metavar="JSON",
                   help="stage 17: apply the Galileo HAS corrections (orbit, clock, code biases) "
                        "of 'gnsslab has E6FILE --json JSON' – an E6 recording made at the same "
                        "time (GPS L1 C/A, Galileo E1 and E5b)")
    p.add_argument("--pppb2b", metavar="JSON",
                   help="stage 18: apply the BeiDou PPP-B2b corrections (orbit, clock, code "
                        "biases) of 'gnsslab pppb2b E5BFILE --json JSON' – GPS L1 C/A, BeiDou "
                        "B1C, Galileo E1 and E5b (the GEOs are in view in East Asia only)")
    p.add_argument("--sbas", action="store_true",
                   help="stage 6D: apply EGNOS/SBAS corrections from the same recording")
    p.add_argument("--sbas-test", action="store_true",
                   help="use SBAS corrections even while type 0 (test mode) is sent")
    p.add_argument("--sbas-ranging", action="store_true",
                   help="use the SBAS satellites as additional ranging sources (with --sbas)")
    p.add_argument("--sbas-ranging-anyway", action="store_true",
                   help="… also when they send URA 15 (no ranging offered; experiment)")
    _second_options(p)
    _estimator_options(p)
    _spaceweather_options(p)
    p.set_defaults(func=cmd_pos)

    p = sub.add_parser("has", help="stage 17: Galileo E6 – C/NAV pages and HAS corrections")
    _common_input(p)
    p.add_argument("--skip", type=float, default=0.0, help="start after S seconds")
    p.add_argument("--duration", type=float, default=None, help="use only S seconds")
    p.add_argument("--ms", type=int, default=20, help="search length [ms] (default 20)")
    p.add_argument("--processes", type=int, default=0, help="CPU cores (default: all)")
    p.add_argument("--json", metavar="FILE", help="save pages and messages as JSON")
    p.set_defaults(func=cmd_has)

    p = sub.add_parser("pppb2b", help="stage 18: BeiDou PPP-B2b – corrections from the GEOs "
                                      "(E5b band)")
    _common_input(p)
    p.add_argument("--skip", type=float, default=0.0, help="start after S seconds")
    p.add_argument("--duration", type=float, default=None, help="use only S seconds")
    p.add_argument("--ms", type=int, default=20, help="search length [ms] (default 20)")
    p.add_argument("--processes", type=int, default=0, help="CPU cores (default: all)")
    p.add_argument("--json", metavar="FILE", help="save the messages as JSON")
    p.set_defaults(func=cmd_pppb2b)

    p = sub.add_parser("gaps", help="find dropped samples (hackrf_transfer overruns), fill them")
    _common_input(p)
    p.add_argument("--band", choices=("gps", "l5", "e5b", "l2c", "b3i", "g2", "glonass"),
                   default=None,
                   help="signals to use: gps (L1), l5 (GPS L5, E5a, B2a), e5b (E5b, B2b), l2c, b3i, g2 or glonass "
                        "(default: from the centre frequency of the recording)")
    p.add_argument("--repair", metavar="OUT", help="write a copy with zeros in the gaps")
    p.add_argument("--overwrite", action="store_true", help="overwrite OUT")
    p.add_argument("--json", metavar="FILE", help="save the result as JSON")
    p.set_defaults(func=cmd_gaps)

    p = sub.add_parser("iono", help="stage 8: measure the ionosphere – S4, ΔTEC/ROTI, B1C/B1I")
    _common_input(p)
    p.add_argument("--tracks", metavar="NPZ",
                   help="saved tracks from 'gnsslab track --npz' (otherwise tracking runs)")
    _tracking_options(p)
    p.add_argument("--json", metavar="FILE", help="save the result as JSON")
    p.add_argument("--plot", action="store_true", help="show ΔTEC and S4 over time")
    p.add_argument("--save", metavar="PNG", help="save the plot to a file")
    _spaceweather_options(p)
    p.set_defaults(func=cmd_iono)

    p = sub.add_parser("sbas", help="stage 6D: decode EGNOS/SBAS messages of a recording")
    _common_input(p)
    p.add_argument("--duration", type=float, help="decoded duration [s] (default: everything)")
    p.add_argument("--doppler", type=float, default=0.0,
                   help="centre of the search [Hz] (receiver frequency offset, default 0)")
    p.add_argument("--messages", action="store_true", help="list every message")
    p.set_defaults(func=cmd_sbas)
    return ap


def main(argv=None):
    ap = build_parser()
    args = ap.parse_args(argv)
    if not getattr(args, "command", None):
        ap.print_help()
        return 1
    args.func(args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
