"""Compare the broadcast ionosphere models with a global ionosphere map (IONEX).

Usage:
    python tools/iono_vs_ionex.py MAP.INX PARAMS.json WEEK TOW [--lat 35 70 --lon -10 30]
                                  [--step 1]

MAP.INX      an IONEX file, e.g. a CODE or IGS global ionosphere map (uncompressed)
PARAMS.json  the parameters as received, any subset of
               "gps":     {"alpha0": …, "beta3": …}   GPS subframe 4 page 18 (Klobuchar)
               "d1":      {"alpha0": …, "beta3": …}   BeiDou D1 (Klobuchar, BDS variant)
               "bdgim":   {"alpha1": …, "alpha9": …}  BeiDou B-CNAV1 page 1
               "nequick": {"ai0": …, "ai1": …, "ai2": …}  Galileo word 5
WEEK TOW     GPS week and second of week of the reception
--step N     use every N-th grid point (NeQuick G takes a few ms per point)

For every map epoch within ±2 h of the reception and every grid point of the
region it computes vertical TEC of each model and compares it with the map.
The map is the reference: it is computed from about 120 dual-frequency
stations; the broadcast models are predictions. Klobuchar gives a delay, which
is converted to TEC on its own frequency (GPS L1, BeiDou B1I); NeQuick G is
integrated vertically from the ground to 20 200 km at each grid point.
"""
import argparse
import datetime as dt
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.dirname(__file__))
from bdgim_vs_ionex import read_ionex  # noqa: E402
from gnsslab import bdgim, d1nav, nequick  # noqa: E402
from gnsslab import position as po  # noqa: E402

C = 299792458.0
F_L1 = 1575.42e6
F_B1I = 1561.098e6


def tecu(delay_s: float, f_hz: float) -> float:
    """Group delay [s] on f_hz → TEC [TECU] (delay = 40.3·TEC/f²)."""
    return delay_s * C * f_hz ** 2 / 40.3 / 1e16


def models(par: dict):
    """(name, function(lat, lon, t_utc, tow_gps) → vertical TEC [TECU]) for every
    parameter set in par."""
    out = []
    if "gps" in par:
        out.append(("Klobuchar GPS", lambda la, lo, t, tow:
                    tecu(po.klobuchar(par["gps"], la, lo, 0.0, 90.0, tow), F_L1)))
    if "d1" in par:
        out.append(("Klobuchar D1", lambda la, lo, t, tow:
                    tecu(d1nav.klobuchar(par["d1"], la, lo, 0.0, 90.0, tow - 14.0), F_B1I)))
    if "bdgim" in par:
        def f_bdgim(la, lo, t, tow):
            mjd = 40587 + (t - dt.datetime(1970, 1, 1)).total_seconds() / 86400.0
            return max(bdgim.vtec(par["bdgim"], math.radians(la), math.radians(lo), mjd), 0.0)
        out.append(("BDGIM", f_bdgim))
    if "nequick" in par:
        ai = tuple(float(par["nequick"][k]) for k in ("ai0", "ai1", "ai2"))
        out.append(("NeQuick G", lambda la, lo, t, tow:
                    nequick.stec(ai, t.month, t.hour + t.minute / 60.0,
                                 (la, lo, 0.0), (la, lo, 20200e3))))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("ionex")
    p.add_argument("params")
    p.add_argument("week", type=int)
    p.add_argument("tow", type=float)
    p.add_argument("--lat", nargs=2, type=float, default=(35.0, 70.0))
    p.add_argument("--lon", nargs=2, type=float, default=(-10.0, 30.0))
    p.add_argument("--step", type=int, default=1)
    a = p.parse_args()
    with open(a.params, encoding="utf-8") as fh:
        par = json.load(fh)
    mods = models(par)
    epochs, lats, lons, maps = read_ionex(a.ionex)
    t_rx = dt.datetime(1980, 1, 6) + dt.timedelta(weeks=a.week, seconds=a.tow - 18)  # ≈ UTC
    print(f"{os.path.basename(a.ionex)}: {len(epochs)} maps, reception {t_rx:%Y-%m-%d %H:%M} UTC")
    print(f"region lat {a.lat[0]:g}…{a.lat[1]:g}°, lon {a.lon[0]:g}…{a.lon[1]:g}°, "
          f"every {a.step}. grid point")
    ii = np.where((lats >= a.lat[0]) & (lats <= a.lat[1]))[0][::a.step]
    jj = np.where((lons >= a.lon[0]) & (lons <= a.lon[1]))[0][::a.step]
    diffs = {name: [] for name, _ in mods}
    ref_all = []
    print("  epoch  map mean  " + "  ".join(f"{n:>14s}" for n, _ in mods) + "   [TECU, model − map]")
    for t, m in zip(epochs, maps):
        dt_s = (t - t_rx).total_seconds()
        if abs(dt_s) > 2 * 3600:
            continue
        tow = (a.tow + dt_s) % 604800.0
        ref = np.array([m[i, j] for i in ii for j in jj])
        ref_all.append(ref)
        cols = []
        for name, f in mods:
            mod = np.array([f(lats[i], lons[j], t, tow) for i in ii for j in jj])
            d = mod - ref
            diffs[name].append(d)
            cols.append(f"{d.mean():+6.1f} ±{np.sqrt((d ** 2).mean()):4.1f}")
        print(f"  {t:%H:%M}  {ref.mean():8.1f}  " + "  ".join(f"{c:>14s}" for c in cols))
    if not ref_all:
        print("no map epoch within ±2 h of the reception")
        return
    ref = np.concatenate(ref_all)
    print(f"all ({ref.size} values, map mean {ref.mean():.1f} TECU):")
    for name, ds in diffs.items():
        d = np.concatenate(ds)
        rms = np.sqrt((d ** 2).mean())
        print(f"  {name:14s} mean {d.mean():+5.1f} TECU, RMS {rms:4.1f} TECU "
              f"({rms * 0.162:.2f} m on L1), max |Δ| {np.abs(d).max():4.1f}")


if __name__ == "__main__":
    main()
