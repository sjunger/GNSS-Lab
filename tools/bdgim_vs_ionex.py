"""Compare the BeiDou ionosphere model BDGIM with a global ionosphere map (IONEX).

Usage:
    python tools/bdgim_vs_ionex.py MAP.INX ALPHA.json WEEK TOW [--lat 35 70 --lon -10 30]

MAP.INX     an IONEX file, e.g. a CODE or IGS global ionosphere map (uncompressed)
ALPHA.json  {"alpha1": …, …, "alpha9": …} as received on B-CNAV1 page 1
            (gnsslab nav --system beidou shows them)
WEEK TOW    GPS week and second of week of the reception

For every map epoch within ±2 h of the reception and every grid point of the
region, it prints vertical TEC of the map and of BDGIM and the statistics of
the difference. The map is the reference: it is computed from about 120 to
several hundred dual-frequency stations; BDGIM is a broadcast prediction.
"""
import argparse
import datetime as dt
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from gnsslab import bdgim  # noqa: E402


def read_ionex(path):
    """Returns (epochs [datetime], lats, lons, maps [epoch, lat, lon] in TECU)."""
    exponent = -1
    epochs, maps = [], []
    lats, lons = [], None
    cur, row, lat = None, [], None
    in_tec = False
    with open(path, encoding="ascii", errors="replace") as fh:
        for line in fh:
            label = line[60:].strip()
            if label == "EXPONENT":
                exponent = int(line[:6])
            elif label == "START OF TEC MAP":
                in_tec, cur, lats_now = True, [], []
            elif label == "END OF TEC MAP":
                if row:
                    cur.append(row)
                maps.append(np.array(cur, dtype=float) * 10.0 ** exponent)
                if not lats:
                    lats = lats_now
                in_tec, row = False, []
            elif in_tec and label == "EPOCH OF CURRENT MAP":
                v = [int(x) for x in line[:36].split()]
                epochs.append(dt.datetime(*v[:6]))
            elif in_tec and label == "LAT/LON1/LON2/DLON/H":
                if row:
                    cur.append(row)
                row = []
                lat = float(line[2:8])
                lon1, lon2, dlon = float(line[8:14]), float(line[14:20]), float(line[20:26])
                lats_now.append(lat)
                if lons is None:
                    lons = np.arange(lon1, lon2 + dlon / 2, dlon)
            elif in_tec and label not in ("EPOCH OF CURRENT MAP",):
                row.extend(int(line[i:i + 5]) for i in range(0, len(line.rstrip("\n")), 5)
                           if line[i:i + 5].strip())
            elif label == "START OF RMS MAP":
                break
    return epochs, np.array(lats), lons, np.array(maps)


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("ionex")
    p.add_argument("alpha")
    p.add_argument("week", type=int)
    p.add_argument("tow", type=float)
    p.add_argument("--lat", nargs=2, type=float, default=(35.0, 70.0))
    p.add_argument("--lon", nargs=2, type=float, default=(-10.0, 30.0))
    a = p.parse_args()
    with open(a.alpha, encoding="utf-8") as fh:
        alpha = {k: float(v) for k, v in json.load(fh).items() if k.startswith("alpha")}
    epochs, lats, lons, maps = read_ionex(a.ionex)
    t_rx = dt.datetime(1980, 1, 6) + dt.timedelta(weeks=a.week, seconds=a.tow - 18)  # ≈ UTC
    print(f"{os.path.basename(a.ionex)}: {len(epochs)} maps, reception {t_rx:%Y-%m-%d %H:%M} UTC")
    print(f"region lat {a.lat[0]:g}…{a.lat[1]:g}°, lon {a.lon[0]:g}…{a.lon[1]:g}°")
    print("  epoch   points  map mean  BDGIM mean  difference mean  RMS   max |Δ|  [TECU]")
    sel_lat = (lats >= a.lat[0]) & (lats <= a.lat[1])
    sel_lon = (lons >= a.lon[0]) & (lons <= a.lon[1])
    all_d = []
    for t, m in zip(epochs, maps):
        if abs((t - t_rx).total_seconds()) > 2 * 3600:
            continue
        mjd = 40587 + (t - dt.datetime(1970, 1, 1)).total_seconds() / 86400.0
        ref, mod = [], []
        for i in np.where(sel_lat)[0]:
            for j in np.where(sel_lon)[0]:
                ref.append(m[i, j])
                mod.append(max(bdgim.vtec(alpha, math.radians(lats[i]), math.radians(lons[j]),
                                          mjd), 0.0))
        ref, mod = np.array(ref), np.array(mod)
        d = mod - ref
        all_d.append(d)
        print(f"  {t:%H:%M}  {len(d):7d}  {ref.mean():8.1f}  {mod.mean():10.1f}  "
              f"{d.mean():+15.1f}  {np.sqrt((d ** 2).mean()):4.1f}  {np.abs(d).max():7.1f}")
    if all_d:
        d = np.concatenate(all_d)
        print(f"all: mean {d.mean():+.1f} TECU, RMS {np.sqrt((d ** 2).mean()):.1f} TECU "
              f"(1 TECU = 0.16 m on L1/B1C)")


if __name__ == "__main__":
    main()
