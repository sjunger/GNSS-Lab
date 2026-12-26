"""Stage 6A: guard against interference (jamming) and deception (spoofing).

The guard continuously assesses whether what is received fits genuine GPS
signals. Each check has a level: 0 = normal, 1 = suspicious, 2 = alarm.

Jamming – someone drowns the weak GPS signals:
  * level        total level rises compared to the beginning (wide-band jammer)
  * spectrum     new narrow line in the spectrum (continuous wave, sweeper)
  * cn0_drop     C/N0 of all satellites drops at the same time
  * losses       several satellites lost within a short time

Spoofing – someone transmits counterfeit GPS signals:
  * peaks        second correlation peak for the same PRN (genuine and
                 counterfeit signal at the same time)
  * cn0_pattern  C/N0 unnaturally high or equal for all satellites
                 (one transmitter, one antenna)
  * position     position far from the reference location
  * jump         position jumps
  * clock        jump in the receiver clock error
  * doppler      measured Dopplers do not match orbit and position
  * time         GPS time deviates from the computer clock
  * ephemeris    received ephemeris contradicts the cache or is physically
                 impossible
  * osnma        Galileo navigation data whose OSNMA tags or TESLA keys do not
                 check out (stage 6B, step 6)
  * operator     a satellite's own message says healthy while its operator
                 (NAVCEN, GSC) lists it as not usable (stage 12, online,
                 suspicious at most – the page may lag)
  * motion       a fixed antenna (setting) moves away from its anchor or
                 drifts at walking speed (stage 13)
  * cross_band   the position differs from the one of a second band of the
                 same antenna, e.g. L5/E5a against L1/E1 (stage 13)
  * band_pair    the same satellite on two bands (two HackRFs: L1/E1/B1 on one,
                 a lower band on the other; GPS, Galileo, BeiDou) disagrees in range or range rate
                 (stage 16) – a spoofer of one band has to match the other

Regional, from aircraft (online ADS-B data, stage 11, adsb.py; own reception, stage 20, modes.py):
  * aircraft     share of aircraft in the region reporting degraded GNSS
                 (NIC/NACp, GNSS lost) – jamming
  * aircraft_pos aircraft positions that cannot be genuine – spoofing
  These describe the region, not the own receiver: alone they raise the
  overall light to "suspicious" at most.

No single check proves anything: shadowing lowers C/N0, multipath shifts
the position. Only several suspicious checks together form a picture.

Jamming and spoofing signals generated for tests (signalgen) exist only as
files. They are never transmitted.
"""

from __future__ import annotations

import bisect
import math
from collections import deque
from dataclasses import dataclass
from typing import Callable, Dict, List, Optional, Sequence

import numpy as np

LEVELS = ("normal", "suspicious", "alarm")
JAMMING, SPOOFING = "jamming", "spoofing"

# key, display name, kind
CHECKS = (
    ("level", "Level", JAMMING),
    ("spectrum", "Spectrum", JAMMING),
    ("cn0_drop", "Common C/N0", JAMMING),
    ("losses", "Satellite losses", JAMMING),
    ("peaks", "Double peaks", SPOOFING),
    ("cn0_pattern", "C/N0 pattern", SPOOFING),
    ("position", "Distance to reference", SPOOFING),
    ("jump", "Position jump", SPOOFING),
    ("clock", "Receiver clock", SPOOFING),
    ("doppler", "Doppler/orbit", SPOOFING),
    ("time", "Time/computer clock", SPOOFING),
    ("ephemeris", "Ephemeris", SPOOFING),
    ("osnma", "OSNMA", SPOOFING),
    ("operator", "Operator status", SPOOFING),
    ("motion", "Stationary antenna", SPOOFING),
    ("cross_band", "Second band", SPOOFING),
    ("band_pair", "Same satellite, two bands", SPOOFING),
    ("aircraft", "Aircraft GNSS (ADS-B)", JAMMING),
    ("aircraft_pos", "Aircraft positions (ADS-B)", SPOOFING),
)
REGIONAL = ("aircraft", "aircraft_pos")       # context from outside, not own measurements

R_ORBIT_M = 26_560e3           # orbit radius of the GPS satellites
R_ORBIT_GAL_M = 29_600e3       # orbit radius of the Galileo satellites
# Possible orbits: (name, semi-major axis [m], tolerance [m], eccentricity min, max).
# Galileo E14 and E18 were launched in 2014 into a wrong, elliptical orbit
# (a ≈ 27 977 km, e ≈ 0.16): their radius swings between about 23 500 and
# 32 400 km. Checking the radius against 29 600 km took them for spoofing.
ORBITS = {
    "gps": (("GPS orbit", R_ORBIT_M, 500e3, 0.0, 0.05),),
    "galileo": (("Galileo orbit", R_ORBIT_GAL_M, 500e3, 0.0, 0.05),
                ("eccentric Galileo orbit (like E14, E18)", 27_977e3, 500e3, 0.10, 0.20)),
    "beidou": (("BeiDou MEO orbit", 27_906.1e3, 500e3, 0.0, 0.05),
               ("BeiDou IGSO/GEO orbit", 42_162.2e3, 500e3, 0.0, 0.05)),
}

# signals of the L5, E5b and L2 bands: the orbits of their system
ORBIT_SYSTEM = {"l5": "gps", "e5a": "galileo", "b2a": "beidou", "e5b": "galileo", "b2b": "beidou",
                "l2c": "gps", "b3i": "beidou"}


def semi_major_axis(eph: dict) -> Optional[float]:
    """a [m] from sqrt_a, or from delta_a of a GPS CNAV ephemeris (A_REF + ΔA)."""
    try:
        if eph.get("sqrt_a") is not None:
            return float(eph["sqrt_a"]) ** 2
        if eph.get("delta_a") is not None:
            from .cnav import A_REF
            return A_REF + float(eph["delta_a"])
    except (TypeError, ValueError):
        pass
    return None


# These spoofing checks also trigger when a jammer corrupts the measurements.
# If they only become suspicious after a jamming onset, they count as its
# consequence.
CONSEQUENCES = ("jump", "clock", "doppler", "cn0_pattern", "motion", "cross_band", "band_pair")


@dataclass
class GuardParams:
    startup_s: float = 10.0         # reference values for level and spectrum
    hold_s: float = 10.0            # lower a level only after … s without finding
    fft: int = 4096
    blocks: int = 32                # averaged FFTs per spectrum
    level_db: Sequence[float] = (3.0, 6.0)        # rise: suspicious, alarm
    line_db: Sequence[float] = (10.0, 20.0)       # new line above the reference
    line_absolute_db: float = 25.0                # line above the median (even without reference)
    level_fall_db: float = 3.0                    # fall: less signal arrives, no jammer adds any
    cn0_drop_db: Sequence[float] = (4.0, 8.0)
    losses: int = 3                 # this many losses …
    losses_s: float = 15.0          # … within this time
    cn0_max: float = 53.0           # GPS is never received stronger than this on the ground
    cn0_equal_db: float = 0.5       # spread below this: suspiciously equal …
    cn0_equal_from: float = 40.0    # … for strong signals (mean from … dB-Hz)
    peaks_every_s: float = 30.0
    peaks_ms: int = 40
    peak_z: float = 9.0             # significance of a second peak
    peak_alarm_db: float = 6.0      # second peak at most this much weaker: alarm
    jump_m: float = 300.0
    # the ephemeris check only runs when a data set arrives (every 30 s per
    # satellite at most, often minutes apart): a finding is lowered after this
    # many seconds without a new one, else it stays until the next comparison
    ephemeris_hold_s: float = 120.0
    # a failed OSNMA tag or key is lowered after this many seconds without a new one
    osnma_hold_s: float = 300.0
    osnma_tags_alarm: int = 3       # this many failed tags (and more than verified): alarm
    # with weak geometry a single-epoch position scatters by PDOP × range error:
    # the jump limit grows to this many metres per PDOP (≈ 3σ at 5 m range error)
    jump_m_per_pdop: float = 15.0
    jump_storm_factor: float = 0.25   # stage 8: jump limit × (1 + factor × G scale)
    reference_km: Sequence[float] = (10.0, 50.0)
    clock_jump_m: Sequence[float] = (1000.0, 10000.0)
    doppler_hz: Sequence[float] = (30.0, 80.0)
    # the Doppler check needs positions: without them a finding is lowered after
    # this many seconds, else it would stay until the next position
    doppler_hold_s: float = 60.0
    time_s: Sequence[float] = (5.0, 30.0)
    orbit_m: Sequence[float] = (200.0, 5000.0)
    # short data gaps (samples missing in the stream, e.g. HackRF USB losses that
    # hackrf_transfer does not report): the satellites of a gap must be back
    # within gap_grace_s, and the receiver clock may move by at most gap_clock_ms
    # with it – then the gap is only a note, no finding
    gap_grace_s: float = 10.0
    gap_clock_ms: float = 50.0
    # signal lost before the receiver (live: the stream is shorter than the wall
    # clock time): solutions of the next lost_quiet_s are not judged, and the
    # clock may step by up to the lost time (+ gap_clock_ms) with the next gap
    lost_quiet_s: float = 10.0
    # stage 13: the antenna stands still (setting). Judged is the filtered position:
    # single epochs scatter too much (live run 17 December 2026: false findings in
    # 2091 of 3319 s). The anchor is the median of motion_anchor_s of positions
    # that agree within motion_anchor_m at PDOP ≤ motion_pdop.
    stationary: bool = False
    motion_settle_s: float = 30.0                   # after the first fix
    motion_anchor_s: float = 60.0
    motion_anchor_m: float = 5.0                    # 90 % of them within this radius
    motion_pdop: float = 5.0
    motion_refine: float = 0.8                      # new anchor at ≤ 0.8 × its PDOP
    motion_m: Sequence[float] = (30.0, 60.0)        # distance: suspicious, alarm
    motion_m_per_pdop: float = 15.0                 # limit grows with weak geometry
    motion_speed: Sequence[float] = (0.5, 1.5)      # m/s, in both halves of the window
    motion_window_s: float = 60.0
    motion_epochs: int = 3                          # this many epochs in a row
    # After a data gap the satellites come back one by one: with few of them the
    # filtered position runs off by metres and back (live run of 18 Dec 2026: 10 m
    # and 0.7 m/s after two gaps). The check pauses until all are back plus
    # motion_gap_settle_s, at most motion_gap_max_s, and starts a new window.
    motion_gap_settle_s: float = 20.0
    motion_gap_max_s: float = 60.0
    # Weak geometry: above this PDOP the filtered position wanders by 100 m (L5 band
    # live, 19 Dec 2026: 88 m from the anchor at PDOP 70–80) – not judged, and a new
    # window starts motion_gap_settle_s after it has become better.
    motion_max_pdop: float = 20.0
    # stage 13: positions of a second band of the same antenna (e.g. L5/E5a while
    # L1/E1 is checked). A spoofer of one band moves only that one; the horizontal
    # distance between the bands at the same GPS time is judged.
    cross_m: Sequence[float] = (20.0, 50.0)         # suspicious, alarm
    cross_m_per_pdop: float = 15.0
    cross_dt_s: float = 0.6                         # counterpart at most this far apart
    cross_epochs: int = 3
    # stage 16: the same GPS satellite on L1 and on L2C/L5 (two HackRFs, tied by the
    # signals). Range: difference of the two residuals of the joint single-epoch
    # solution (ionosphere, multipath and noise of both bands). Range rate: from the
    # two carriers, each divided by its own frequency (the crystal error is then the
    # same for both, after the tie); the median of the pairs is taken off with ≥ 3
    # pairs (what the tie leaves of the crystal difference).
    pair_code_m: Sequence[float] = (40.0, 100.0)    # suspicious, alarm
    pair_rate_mps: Sequence[float] = (8.0, 20.0)
    pair_epochs: int = 3                             # this many epochs in a row
    pair_wander_hz: float = 20.0                     # carrier unsteady: rate not used


def orbit_kind(eph: dict) -> Optional[str]:
    """Name of the possible orbit the ephemeris describes, or None (impossible).

    Judged by semi-major axis and eccentricity, not by the radius at one
    moment: an elliptical orbit is a real orbit too."""
    a, e = semi_major_axis(eph), eph.get("e")
    if a is None or e is None:
        return None
    e = float(e)
    system = ORBIT_SYSTEM.get(eph.get("system", "gps"), eph.get("system", "gps"))
    for name, a0, tol, e_min, e_max in ORBITS.get(system, ORBITS["gps"]):
        if abs(a - a0) <= tol and e_min <= e <= e_max:
            return name
    return None


@dataclass
class Check:
    key: str
    name: str
    kind: str
    level: int = 0
    text: str = "–"
    max_level: int = 0
    max_text: str = ""
    since: Optional[float] = None   # time of the last increase
    _last_high: float = -1e9
    active: bool = False            # evaluated at least once?
    evaluated: int = 0              # how often (each call of _set)
    first_t: Optional[float] = None  # time of the first evaluation

    def as_dict(self) -> dict:
        return {"key": self.key, "name": self.name, "kind": self.kind,
                "level": self.level, "level_text": LEVELS[self.level], "text": self.text,
                "max_level": self.max_level, "max_text": self.max_text, "since": self.since,
                "active": self.active, "evaluated": self.evaluated, "first_t": self.first_t}


def _level(value: float, limits: Sequence[float]) -> int:
    return 2 if value >= limits[1] else 1 if value >= limits[0] else 0


def doppler_detail(dk: dict) -> str:
    """Who drives a Doppler finding: the satellite furthest from the common
    crystal offset, how far the others are, and which ones were left out as
    unsteady. L2C live run 21 December 2026: a 10-s finding (spread 50 Hz)
    could not be traced afterwards, because the message named no satellite."""
    from . import position as po
    d = {p: w["difference_hz"] for p, w in dk["satellites"].items()}
    mid = float(np.median(list(d.values())))
    dev = {p: v - mid for p, v in d.items()}
    worst = max(dev, key=lambda p: abs(dev[p]))
    rest = max((abs(v) for p, v in dev.items() if p != worst), default=0.0)
    text = (f"; furthest {po.sat_label(worst)} {dev[worst]:+.0f} Hz, "
            f"the other {len(dev) - 1} within ±{rest:.0f} Hz")
    if dk.get("unsteady"):
        text += f"; left out as unsteady: {', '.join(po.sat_label(p) for p in dk['unsteady'])}"
    return text


def _slope(t: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Median of all pairwise slopes of the columns of y (Theil–Sen): single
    outliers do not count."""
    i, j = np.triu_indices(len(t), 1)
    return np.median((y[j] - y[i]) / (t[j] - t[i])[:, None], axis=0)


class Guard:
    """Collects measurements of the receiver and assesses them (no signal processing
    of its own except the spectrum). Times t in seconds of signal time."""

    def __init__(self, fs: float, par: Optional[GuardParams] = None,
                 full_scale: float = 128.0, reference_ecef: Optional[np.ndarray] = None,
                 message: Optional[Callable[[float, str], None]] = None):
        self.fs = fs
        self.par = par or GuardParams()
        self.full = full_scale
        self.reference = None if reference_ecef is None else np.asarray(reference_ecef, float)
        self._message = message
        self.p: Dict[str, Check] = {k: Check(k, n, a) for k, n, a in CHECKS}
        self.events: List[str] = []
        # spectrum and level
        self.history = {"t": [], "level": [], "line": [], "cn0": [], "distance": []}
        self._psd_startup: List[np.ndarray] = []
        self._level_startup: List[float] = []
        self.psd_ref: Optional[np.ndarray] = None
        self.fall_db = 0.0                               # level below the reference [dB]
        self.level_ref: Optional[float] = None
        self.psd: Optional[np.ndarray] = None
        self.freq = np.fft.fftshift(np.fft.fftfreq(self.par.fft, 1 / fs))
        # C/N0 per PRN: (t, cn0)
        self._cn0: Dict[int, deque] = {}
        self._losses: deque = deque(maxlen=64)       # (t, prn)
        # data gaps: one dict per gap (t, sats, back, clock_ms, until)
        self.gaps: List[dict] = []
        self._gap: Optional[dict] = None             # gap whose satellites are still missing
        self._clock_since = -1e30                    # clock check only with epochs from here
        self._clock_gap: Optional[dict] = None       # gap whose clock step is still to be seen
        self._quiet_until = -1e30                    # C/N0 drop and Doppler check paused
        self._lost_until = -1e30                     # solutions not judged (signal lost)
        self._lost_ms = 0.0                          # signal lost since the last gap clock step
        self._deficit = 0.0                          # live: signal behind the wall clock [s]
        self._deficit_ref = 0.0                      # … at the last gap clock step
        # solutions
        self._pos: deque = deque(maxlen=120)        # (t, ecef, clock_m, pdop)
        self._deviating = 0
        self._clock_deviating = 0
        self._n_sol = 0
        self.space = None            # stage 8: spaceweather.Conditions (context only)
        # stage 13: stationary antenna and second band
        self._first_fix: Optional[float] = None
        self._anchor: Optional[np.ndarray] = None
        self._anchor_pdop = 0.0
        self._track: deque = deque()                # (t, ecef, pdop), filtered positions
        self._moving = 0
        self._motion_hold = -1e30                   # motion not judged until then (data gap)
        self.second_name = ""
        self._regional: Dict[str, object] = {}       # source → newest adsb.Assessment
        self._second_t: List[float] = []            # GPS time of week, ascending
        self._second_x: List[np.ndarray] = []
        self._cross_deviating = 0
        self._pair_deviating = 0

    # ---- space weather (stage 8) --------------------------------------------
    def space_weather(self, t: float, cond) -> None:
        """Context: a storm or a flare explains losses and C/N0 drops without a jammer.
        It never lowers a level – a real jammer can come in a storm too – but the
        texts name it, and the position jump limit grows with the storm (G scale)."""
        old = self.space
        self.space = cond if cond is not None and cond.known else None
        if self.space is not None and (old is None or old.summary() != self.space.summary()):
            if self.space.disturbed:
                self._event(t, f"Space weather: {self.space.summary()}")

    def _space_cause(self) -> str:
        c = self.space
        if c is None or not c.disturbed:
            return ""
        parts = []
        if c.storm:
            parts.append(f"geomagnetic storm G{c.g} (Kp {c.kp:.0f})")
        if c.flare:
            parts.append(f"solar flare {self._xray()} (R{c.r})")
        return " and ".join(parts)

    def _xray(self) -> str:
        from .spaceweather import xray_class
        return xray_class(self.space.xray) if self.space is not None else "–"

    # ---- aircraft (stage 11) ---------------------------------------------------
    def aircraft(self, t: float, z) -> None:
        """Assessment of aircraft data (adsb.Assessment), online or of the own reception
        (stage 20). With both, the more serious one counts."""
        self._regional[z.source] = z
        self._aircraft_levels(t)

    def aircraft_ended(self, t: float, source: str) -> None:
        """No more data from this source: its last assessment does not stay."""
        if self._regional.pop(source, None) is not None:
            self._aircraft_levels(t)

    def _aircraft_levels(self, t: float) -> None:
        for key, kind in (("aircraft", "jam"), ("aircraft_pos", "spoof")):
            all_ = [(getattr(z, kind + "_level"), z.n_adsb, getattr(z, kind + "_text"), z.source)
                    for z in self._regional.values()]
            level, _, text, source = max(all_, default=(0, 0, "reception ended", ""))
            self._set(t, key, level, text + (f" [{source}]" if len(all_) > 1 else ""))

    def operator(self, t: float, findings: List[dict]) -> None:
        """Comparison of the satellite status in the signal with the operators'
        (satstatus.compare): a satellite healthy in its own ephemeris that the
        operator lists as not usable is suspicious – never more, the page may
        lag behind a return to service."""
        bad = [f for f in findings if f["level"] >= 1]
        if bad:
            self._set(t, "operator", 1, "; ".join(f["text"] for f in bad[:3]))
        else:
            self._set(t, "operator", 0, "signal and operators agree" if not findings
                      else f"{len(findings)} note(s): " + findings[0]["text"])

    # ---- second band (stage 13) ---------------------------------------------
    def second_band(self, t_gps: float, ecef, name: str = "") -> None:
        """Position of a second band of the same antenna at GPS time t_gps (s of
        week), e.g. from `gnsslab pos --json` of the L5 recording or a second
        receiver. Positions must come in ascending time."""
        if name:
            self.second_name = name
        self._second_t.append(float(t_gps))
        self._second_x.append(np.asarray(ecef, float))

    def _cross(self, t: float, sol, x: np.ndarray, pdop: float) -> None:
        if not self._second_t:
            return
        from . import position as po
        tg = sol.t_gps
        i = bisect.bisect_left(self._second_t, tg)
        best = min((j for j in (i - 1, i) if 0 <= j < len(self._second_t)),
                   key=lambda j: abs(self._second_t[j] - tg))
        if abs(self._second_t[best] - tg) > self.par.cross_dt_s:
            return                              # no position of the other band now
        la, lo, _ = po.ecef_to_lla(x)
        enu = po.enu_matrix(la, lo) @ (x - self._second_x[best])
        d = float(np.hypot(enu[0], enu[1]))
        limit = max(self.par.cross_m[0], self.par.cross_m_per_pdop * pdop)
        alarm = max(self.par.cross_m[1], 2 * limit)
        name = self.second_name or "second band"
        self._cross_deviating = self._cross_deviating + 1 if d >= limit else 0
        if self._cross_deviating >= self.par.cross_epochs:
            self._set(t, "cross_band", 2 if d >= alarm else 1,
                      f"{d:.0f} m from the {name} position (height {enu[2]:+.0f} m) – "
                      f"only one band moved")
        else:
            self._set(t, "cross_band", 0, f"agrees with the {name}: {d:.0f} m apart")

    # ---- same satellite on two bands (stage 16) ------------------------------
    def band_pair_values(self, sol, channels) -> Dict[int, dict]:
        """Per satellite on two bands (same_satellite): {upper id: {"code_m", "rate_mps", "other"}}."""
        from . import position as po
        res = getattr(sol, "residuals", None) or {}
        by = {k.prn: k for k in channels}
        out: Dict[int, dict] = {}
        for a, b in same_satellite(set(by) | set(res)):
            v: dict = {"other": b}
            if a in res and b in res:
                v["code_m"] = float(res[a] - res[b])
            ka, kb = by.get(a), by.get(b)
            if ka is not None and kb is not None and ka.f_carrier is not None \
                    and kb.f_carrier is not None and len(ka.sample) and len(kb.sample):
                # live, only about 0.25 s of tracking lie beyond the epoch (21 Dec
                # 2026): the rate needs ±0.5 s, so both bands are compared at the
                # same moment a little earlier, where both have the data
                s = min(sol.sample, min(ka.sample[-1], kb.sample[-1]) - 0.55 * self.fs)
                ia = int(np.searchsorted(ka.sample, s))
                ib = int(np.searchsorted(kb.sample, s))
                # 0.1 s of tracking on both sides (1 ms per value for GPS, 4 for E1, 10 for B1C)
                steady = all(0.1 <= i * k.period_s and 0.1 < (len(k.sample) - i) * k.period_s and
                             po._carrier_wander(k, i) <= self.par.pair_wander_hz
                             for k, i in ((ka, ia), (kb, ib)))
                fa = ka.doppler(s, self.fs, 0.5) if steady else None
                fb = kb.doppler(s, self.fs, 0.5) if steady else None
                if fa is not None and fb is not None:
                    v["rate_mps"] = float(-(fa / ka.carrier_hz - fb / kb.carrier_hz) * po.C)
            if len(v) > 1:
                out[a] = v
        rates = [v["rate_mps"] for v in out.values() if "rate_mps" in v]
        if len(rates) >= 3:
            m = float(np.median(rates))
            for v in out.values():
                if "rate_mps" in v:
                    v["rate_mps"] -= m
        return out

    def _band_pairs(self, t: float, sol, channels) -> None:
        from . import position as po
        vals = self.band_pair_values(sol, channels)
        if not vals:
            return
        par = self.par

        def score(v):
            return max(abs(v.get("code_m", 0.0)) / par.pair_code_m[0],
                       abs(v.get("rate_mps", 0.0)) / par.pair_rate_mps[0])
        worst = max(vals, key=lambda a: score(vals[a]))
        w = vals[worst]

        def describe(a, v):
            parts = []
            if "code_m" in v:
                parts.append(f"range {v['code_m']:+.0f} m")
            if "rate_mps" in v:
                parts.append(f"range rate {v['rate_mps']:+.1f} m/s")
            return f"{_upper_label(a)} against {po.sat_label(v['other'])}: " + ", ".join(parts)
        n = len(vals)
        if score(w) >= 1.0:
            self._pair_deviating += 1
        else:
            self._pair_deviating = 0
        if self._pair_deviating >= par.pair_epochs:
            alarm = abs(w.get("code_m", 0.0)) >= par.pair_code_m[1] or \
                abs(w.get("rate_mps", 0.0)) >= par.pair_rate_mps[1]
            others = [a for a in vals if a != worst]
            text = describe(worst, w) + " – one band does not fit the other"
            if others:
                text += f"; {sum(score(vals[a]) >= 1.0 for a in others)} of the other " \
                        f"{len(others)} too"
            self._set(t, "band_pair", 2 if alarm else 1, text)
        else:
            code = [abs(v["code_m"]) for v in vals.values() if "code_m" in v]
            rate = [abs(v["rate_mps"]) for v in vals.values() if "rate_mps" in v]
            text = f"{n} satellite(s) on both bands agree"
            if code:
                text += f": range within {max(code):.0f} m"
            if rate:
                text += f", range rate within {max(rate):.1f} m/s"
            self._set(t, "band_pair", 0, text)

    # ---- stationary antenna (stage 13) ---------------------------------------
    def _motion(self, t: float, x: np.ndarray, pdop: float) -> None:
        """Filtered position x of a fixed antenna: distance from the anchor and speed."""
        if not self.par.stationary:
            return
        from . import position as po
        par = self.par
        if self._first_fix is None:
            self._first_fix = t
        if t - self._first_fix < par.motion_settle_s:
            return
        if pdop > par.motion_max_pdop:
            self._motion_hold = max(self._motion_hold, t + par.motion_gap_settle_s)
            self._track.clear()
            self._moving = 0
            if self._anchor is not None:
                self._set(t, "motion", 0, f"not judged (weak geometry, PDOP {pdop:.0f})")
            return
        if t < max(self._motion_hold, self._lost_until):
            self._track.clear()
            self._moving = 0
            return
        self._track.append((t, x, pdop))
        keep = par.motion_anchor_s if self._anchor is None else par.motion_window_s
        while t - self._track[0][0] > keep:
            self._track.popleft()
        tt = np.array([a for a, _, _ in self._track])
        xx = np.array([b for _, b, _ in self._track])
        full = tt[-1] - tt[0] >= 0.9 * keep and len(tt) >= 20
        # the anchor: the first steady minute; taken anew while all is quiet when the
        # geometry has become clearly better (the early position is metres off)
        q = float(np.median([c for _, _, c in self._track]))
        if full and q <= par.motion_pdop and (self._anchor is None or (
                self._moving == 0 and self.p["motion"].level == 0
                and q <= par.motion_refine * self._anchor_pdop)):
            mid = np.median(xx, axis=0)
            la, lo, _ = po.ecef_to_lla(mid)
            en = ((xx - mid) @ po.enu_matrix(la, lo).T)[:, :2]
            spread = float(np.percentile(np.hypot(en[:, 0], en[:, 1]), 90))
            if spread <= par.motion_anchor_m:
                first = self._anchor is None
                self._anchor, self._anchor_pdop = mid, q
                if first:
                    self._set(t, "motion", 0, "anchor set – the antenna stands still")
                    return
        if self._anchor is None:
            return
        la, lo, _ = po.ecef_to_lla(self._anchor)
        en = ((xx - self._anchor) @ po.enu_matrix(la, lo).T)[:, :2]
        d = float(np.hypot(en[-1, 0], en[-1, 1]))
        # the anchor itself is only as good as its geometry
        limit = max(par.motion_m[0], par.motion_m_per_pdop * max(pdop, self._anchor_pdop))
        level = _level(d, (limit, max(par.motion_m[1], 2 * limit)))
        speed = None
        if full:
            # A real motion shows in both halves of the window in the same direction;
            # a step (change of the satellites) only in one.
            late = tt > t - par.motion_window_s / 2
            if min(late.sum(), (~late).sum()) >= 10:
                a, b = _slope(tt[~late], en[~late]), _slope(tt[late], en[late])
                speed = float(min(np.hypot(*a), np.hypot(*b))) if a @ b > 0 else 0.0
                level = max(level, _level(speed, par.motion_speed))
        self._moving = self._moving + 1 if level else 0
        how = f"{d:.0f} m from the anchor" + (f", {speed:.1f} m/s" if speed is not None else "")
        if self._moving >= par.motion_epochs:
            self._set(t, "motion", level, how + " – the fixed antenna seems to move")
        else:
            self._set(t, "motion", 0, "still (" + how + ")")

    # ---- levels and events -------------------------------------------------
    def _set(self, t: float, key: str, level: int, text: str) -> None:
        p = self.p[key]
        p.active = True
        p.evaluated += 1
        if p.first_t is None:
            p.first_t = t
        if level > 0:
            p._last_high = t
        if level > p.level:
            p.since = t
            if level > p.max_level:
                p.max_level, p.max_text = level, text
            p.level, p.text = level, text
            self._event(t, f"Guard {LEVELS[level]}: {p.name} – {text}")
        elif level == p.level:
            p.text = text
        elif t - p._last_high >= self.par.hold_s:
            old = p.level
            p.level, p.text = level, text
            if old == 2 or level == 0:
                self._event(t, f"Guard: {p.name} {LEVELS[level]} again")

    # ---- data gaps -----------------------------------------------------------
    def data_gap(self, t: float, prns: Sequence[int], how: str = "") -> None:
        """The receiver found a gap in the sample stream: these satellites lost
        their code phase at once and are being re-acquired. Their losses are no
        jamming indication as long as they come back within gap_grace_s."""
        g = self._gap
        if g is not None and t <= g["until"]:
            g["sats"] |= set(prns)
        else:
            g = self._gap = {"t": t, "sats": set(prns), "back": set(), "clock_ms": None,
                             "until": t + self.par.gap_grace_s, "how": how}
            self._motion_hold = t + self.par.motion_gap_max_s
            self.gaps.append(g)
            self._clock_gap = g
            self._event(t, f"Note: data gap – {len(g['sats'])} satellites lost the code "
                           f"phase at once, level unchanged ({how or 'samples missing'}); "
                           f"no finding while they come back within "
                           f"{self.par.gap_grace_s:.0f} s")
        # their losses do not count
        self._losses = deque(((tt, p) for tt, p in self._losses
                              if not (p in g["sats"] and tt >= g["t"] - 6.0)), maxlen=64)
        self._quiet_until = max(self._quiet_until, g["until"] + 5.0)
        if self.p["losses"].level:
            n = sum(1 for tt, _ in self._losses if t - tt <= self.par.losses_s)
            if n < self.par.losses:
                p = self.p["losses"]
                p.level, p.text = 0, "no clustered losses (data gap)"
        # the common C/N0 drop of the last seconds was the gap: the channels fade
        # before the receiver sees the code phases go (2nd 60-min run: alarm 1.2 s
        # before the gap was detected)
        p = self.p["cn0_drop"]
        if p.level and p.since is not None and p.since >= t - 6.0:
            p.level, p.text = 0, "C/N0 drop was a data gap"
            self._event(t, "Note: the common C/N0 drop just before was the data gap")

    def samples_lost(self, t: float, seconds: float) -> None:
        """Live: signal went missing before the receiver (USB or the wideband split
        process fell behind). The measurements of the next seconds are corrupted
        before the satellites visibly lose their code phase: position, clock and
        Doppler are not judged for lost_quiet_s, and the receiver clock may step
        by the lost time with the data gap that follows (60-min live test: steps
        of 75–179 ms after 0.25–0.42 s lost raised clock, Doppler, distance and
        jump alarms)."""
        self._lost_ms += 1000.0 * seconds
        self._lost_until = max(self._lost_until, t + self.par.lost_quiet_s)
        self._quiet_until = max(self._quiet_until, t + self.par.lost_quiet_s)
        self._deviating = 0
        self._clock_deviating = 0
        if self._clock_gap is None:            # the clock step is judged after the quiet time
            self._clock_gap = {"t": t, "clock_ms": None, "lost": True}

    def wall_deficit(self, seconds: float) -> None:
        """Live, every block: how far the signal received is behind the wall clock
        (its maximum so far). Small losses (below the 0.2 s that are reported)
        still step the clock: the step after a gap may be as long as the deficit
        grew since the last one (2nd 60-min run: 108 ms step, nothing reported)."""
        self._deficit = max(self._deficit, seconds)

    def gap_recovered(self, t: float, prn: int) -> None:
        g = self._gap
        if g is not None and prn in g["sats"]:
            g["back"].add(prn)
            if g["back"] >= g["sats"]:
                self._motion_hold = min(self._motion_hold, t + self.par.motion_gap_settle_s)

    def _gap_expired(self, t: float) -> None:
        """At the end of the grace time: satellites that did not come back count as
        normal losses (then it was more than a gap – shadowing or a jammer)."""
        g = self._gap
        if g is None or t <= g["until"]:
            return
        self._gap = None
        missing = sorted(g["sats"] - g["back"])
        if missing:
            for prn in missing:
                self._losses.append((t, prn))
            self._event(t, f"Note: after the data gap at {g['t']:.1f} s, {len(missing)} of "
                           f"{len(g['sats'])} satellites not back within "
                           f"{self.par.gap_grace_s:.0f} s – counted as losses")
        else:
            self._event(t, f"Note: data gap at {g['t']:.1f} s bridged – all "
                           f"{len(g['sats'])} satellites back")

    def _gap_clock(self, t: float, error_m: float) -> bool:
        """First solution after a gap: a clock step up to gap_clock_ms is the gap
        itself (the samples are missing, the receiver time jumps by their
        duration). Returns True if the step is explained."""
        g = self._clock_gap
        if g is None:
            return False
        self._clock_gap = None
        ms = error_m / 299792.458
        allowed = self.par.gap_clock_ms + max(self._lost_ms,
                                              1000.0 * (self._deficit - self._deficit_ref))
        self._lost_ms = 0.0
        self._deficit_ref = self._deficit
        if ms <= allowed:
            g["clock_ms"] = ms
            self._clock_since = t
            what = "the signal lost" if g.get("lost") else "the data gap"
            self._event(t, f"Note: receiver clock stepped by {ms:.3f} ms with {what} "
                           f"at {g['t']:.1f} s – the length of the missing piece")
            return True
        return False

    def _event(self, t: float, text: str) -> None:
        self.events.append(f"{t:7.1f} s  {text}")
        if self._message:
            self._message(t, text)

    # ---- level and spectrum ------------------------------------------------
    def spectrum(self, t: float, iq: np.ndarray) -> None:
        """iq: some ten thousand samples (DC removed) from the recent past."""
        n = self.par.fft
        k = min(self.par.blocks, iq.size // n)
        if k < 4:
            return
        x = iq[: k * n].reshape(k, n)
        level = 10 * math.log10(max(float(np.mean(np.abs(x) ** 2)), 1e-20) / self.full ** 2)
        psd = np.mean(np.abs(np.fft.fftshift(np.fft.fft(x * np.hanning(n), axis=1), axes=1)) ** 2,
                      axis=0)
        mid = n // 2
        psd[mid - 2:mid + 3] = np.median(psd)              # blank out residual DC
        self.psd = psd
        if self.level_ref is None:
            self._psd_startup.append(psd)
            self._level_startup.append(level)
            if t >= self.par.startup_s and len(self._psd_startup) >= 3:
                self.psd_ref = np.median(np.array(self._psd_startup), axis=0)
                self.level_ref = float(np.median(self._level_startup))
                self._psd_startup = []
        med = float(np.median(psd))
        k_abs = int(np.argmax(psd))
        line_abs = 10 * math.log10(psd[k_abs] / med)
        line_new, k_new = 0.0, k_abs
        if self.psd_ref is not None:
            # ratio to the reference spectrum, common rise (level) removed
            v = psd / self.psd_ref
            g = np.convolve(v, np.ones(3) / 3, mode="same")     # smooth over 3 bins
            k_new = int(np.argmax(g))
            line_new = 10 * math.log10(g[k_new] / np.median(v))
            if self.level_ref is not None and level - self.level_ref <= -self.par.level_fall_db:
                # the noise fell (antenna or its supply gone): lines of the receiver itself now
                # stand out; new is only what is stronger than before
                line_new = min(line_new, max(0.0, 10 * math.log10(g[k_new])))
                line_abs = min(line_abs, line_new)
        self.history["t"].append(t)
        self.history["level"].append(level)
        self.history["line"].append(line_new)
        self.fall_db = 0.0 if self.level_ref is None else max(0.0, self.level_ref - level)
        # level
        if self.level_ref is not None:
            d = level - self.level_ref
            self._set(t, "level", _level(d, self.par.level_db),
                      f"{level:.1f} dBFS ({d:+.1f} dB compared to the beginning)")
        else:
            self.p["level"].text = f"{level:.1f} dBFS (determining reference)"
        # spectrum
        st, text = 0, "no new lines"
        if line_new >= self.par.line_db[0]:
            st = _level(line_new, self.par.line_db)
            text = f"new line at {self.freq[k_new] / 1e3:+.1f} kHz, {line_new:.0f} dB"
        elif line_abs >= self.par.line_absolute_db:
            st = 1
            text = f"strong line at {self.freq[k_abs] / 1e3:+.1f} kHz, {line_abs:.0f} dB"
        if self.psd_ref is not None or st:
            self._set(t, "spectrum", st, text)

    @property
    def _fallen(self) -> str:
        """Text if the level fell clearly, else empty."""
        return (f"level fell by {self.fall_db:.0f} dB – antenna, cable or supply of the "
                "preamplifier?") if self.fall_db >= self.par.level_fall_db else ""

    # ---- C/N0 and losses ---------------------------------------------------
    def channels(self, t: float, cn0: Dict[int, float]) -> None:
        """Once per second: current C/N0 [dB-Hz] per tracked satellite."""
        self._gap_expired(t)
        self._decay_doppler(t)
        for prn, c in cn0.items():
            if c is not None and math.isfinite(c):
                self._cn0.setdefault(prn, deque(maxlen=180)).append((t, float(c)))
        current = {}
        drop = []
        for prn in cn0:
            h = self._cn0.get(prn)
            if not h:
                continue
            a = np.array(h)
            now = a[a[:, 0] >= t - 3.0, 1]
            if now.size:
                current[prn] = float(np.median(now))
            before = a[(a[:, 0] >= t - 60.0) & (a[:, 0] < t - 10.0), 1]
            if now.size and before.size >= 10:
                drop.append(float(np.median(before)) - float(np.median(now)))
        mean = float(np.mean(list(current.values()))) if current else float("nan")
        self.history["cn0"].append((t, mean))
        # common drop: with fewer than 3 satellites one fading or lost signal
        # would already look "common" – not judged
        if t <= self._quiet_until:
            pass                     # data gap: the re-acquired channels start afresh
        elif 0 < len(drop) < 3:
            self._set(t, "cn0_drop", 0, f"not judged (only {len(drop)} satellite"
                                        f"{'s' if len(drop) > 1 else ''})")
        elif len(drop) >= 3:
            d = float(np.median(drop))
            st = _level(d, self.par.cn0_drop_db)
            if st and self._fallen:
                # a jammer adds power: with less of it the signal path is the likely cause
                st, text = 1, f"C/N0 dropped by {d:.1f} dB on average, {self._fallen}"
            elif st and self.p["level"].level:
                text = f"C/N0 dropped by {d:.1f} dB on average, level rose – jammer"
            elif st and self.space is not None and self.space.flare:
                text = f"C/N0 dropped by {d:.1f} dB on average ({len(drop)} satellites), " \
                       f"level unchanged – solar radio burst ({self._space_cause()}), " \
                       f"jammer or shadowing"
            elif st:
                text = f"C/N0 dropped by {d:.1f} dB on average ({len(drop)} satellites) – " \
                       f"jammer or shadowing"
            else:
                text = f"change {-d:+.1f} dB ({len(drop)} satellites)"
            self._set(t, "cn0_drop", st, text)
        # pattern
        if len(current) >= 4:
            values = np.array(list(current.values()))
            highest = float(values.max())
            spread = float(values.std())
            if highest > self.par.cn0_max:
                self._set(t, "cn0_pattern", 1, f"C/N0 up to {highest:.0f} dB-Hz – unnaturally "
                                               f"strong for GPS on the ground")
            elif spread < self.par.cn0_equal_db and values.mean() >= self.par.cn0_equal_from:
                self._set(t, "cn0_pattern", 1, f"C/N0 of all {len(values)} satellites almost "
                                               f"equal (spread {spread:.1f} dB) – one transmitter?")
            else:
                self._set(t, "cn0_pattern", 0, f"{values.min():.0f}–{highest:.0f} dB-Hz, "
                                               f"spread {spread:.1f} dB")
        if not self.p["losses"].active or self.p["losses"].level:
            n = sum(1 for x, _ in self._losses if t - x <= self.par.losses_s)
            self._set(t, "losses", 1 if n >= self.par.losses else 0,
                      f"{n} satellites lost within {self.par.losses_s:.0f} s"
                      if n >= self.par.losses else "no clustered losses")

    def loss(self, t: float, prn: int) -> None:
        g = self._gap
        if g is not None and t <= g["until"]:
            g["sats"].add(prn)             # lost during a data gap: part of it
            return
        self._losses.append((t, prn))
        n = sum(1 for x, _ in self._losses if t - x <= self.par.losses_s)
        if n >= self.par.losses:
            space = self._space_cause()
            cause = self._fallen if self._fallen else "level rose – jammer" if self.p["level"].level else \
                (f"level unchanged – {space} or shadowing" if space else
                 "level unchanged – more likely shadowing")
            self._set(t, "losses", 1, f"{n} satellites lost within {self.par.losses_s:.0f} s "
                                      f"({cause})")

    # ---- correlation peaks -------------------------------------------------
    def peaks(self, t: float, res: Sequence[dict]) -> None:
        """Result of peak_job(): main and second peak per PRN."""
        if not res:
            return
        worst = max(res, key=lambda e: (e["z2"] >= self.par.peak_z, -e["separation_db"]))
        if worst["z2"] < self.par.peak_z:
            self._set(t, "peaks", 0, f"one peak each ({len(res)} PRNs checked)")
            return
        e = worst
        st = 2 if e["separation_db"] <= self.par.peak_alarm_db else 1
        text = (f"PRN {e['prn']}: second peak {e['separation_db']:.0f} dB weaker, "
                f"{e['offset_chips']:+.0f} chips, {e['doppler2'] - e['doppler1']:+.0f} Hz")
        if not e["tracking_strongest"]:
            text += " – the weaker one is being tracked"
        n = sum(1 for x in res if x["z2"] >= self.par.peak_z)
        if n > 1:
            text += f" (for {n} PRNs)"
        self._set(t, "peaks", st, text)

    # ---- solutions ---------------------------------------------------------
    def solution(self, t: float, sol, channels=None, gps_expected: Optional[float] = None,
                 filtered=None) -> None:
        """New position solution (position.Solution). gps_expected: GPS second of week
        according to the computer clock for this epoch (None = cannot be checked).
        filtered: the solution of the Kalman filter for the same epoch, used for the
        fixed antenna (None = sol); all other checks see the raw single epoch."""
        from . import position as po
        x = np.asarray(sol.ecef, float)
        self._n_sol += 1
        self._decay_ephemeris(t)
        if t < self._lost_until:
            return                  # signal lost just before: measurements not trustworthy
        # reference location
        if self.reference is not None:
            la, lo, _ = po.ecef_to_lla(x)
            lb, lob, _ = po.ecef_to_lla(self.reference)
            km = po.distance_m(la, lo, lb, lob) / 1e3
            self.history["distance"].append((t, km))
            self._set(t, "position", _level(km, self.par.reference_km),
                      f"{km:.1f} km from the reference location" + (" – unexpectedly far" if
                                                                     km >= self.par.reference_km[0]
                                                                     else ""))
        # jump compared to the last 60 s
        dop = getattr(sol, "dop", None) or {}
        pdop = float(dop.get("pdop", 0.0) or 0.0)
        earlier = [(tt, xx, uu) for tt, xx, uu, _ in self._pos if t - 60 <= tt < t - 2]
        if len(earlier) >= 10:
            ref = np.median(np.array([xx for _, xx, _ in earlier]), axis=0)
            d = float(np.linalg.norm(x - ref))
            # Weak geometry (e.g. the first fix with 4 satellites, PDOP 52) puts the
            # earlier positions hundreds of metres off; the next satellite then
            # "jumps" to the true position. Live test 10 December 2026: 431 m.
            # A spoofer moves the position with good geometry, so the limit only
            # grows with the PDOP of the earlier epochs or of this one.
            pdop_ref = max(float(np.median([q for tt, _, _, q in self._pos
                                            if t - 60 <= tt < t - 2])), pdop)
            limit = max(self.par.jump_m, self.par.jump_m_per_pdop * pdop_ref)
            weak = f", limit {limit:.0f} m at PDOP {pdop_ref:.0f}" if limit > self.par.jump_m else ""
            if self.space is not None and self.space.storm:
                # in a storm the ionosphere changes fast and scintillation makes
                # satellites drop out: the limit grows by a quarter per G step
                limit *= 1 + self.par.jump_storm_factor * min(self.space.g, 4)
                weak += f", limit {limit:.0f} m in the G{self.space.g} storm"
            self._deviating = self._deviating + 1 if d > limit else 0
            if self._deviating >= 3:
                self._set(t, "jump", 2, f"position jumped by {d:.0f} m{weak}")
            else:
                self._set(t, "jump", 0, f"stable (deviation {d:.0f} m{weak})")
        # clock: linear prediction. The first solution after a data gap is compared
        # with the clock before the gap: a step up to gap_clock_ms is the gap itself.
        if self._clock_gap is not None:
            g0 = self._clock_gap["t"]
            # (not from before an earlier gap: that one stepped the clock as well)
            since = max(g0 - 60, self._clock_since)
            pre = [(tt, c) for tt, _, c, _ in self._pos if since <= tt < g0]
            if len(pre) >= 10:
                tt = np.array([a for a, _ in pre])
                uu = np.array([c for _, c in pre])
                k = np.polyfit(tt - t, uu, 1)
                self._gap_clock(t, abs(sol.clock_m - k[1]))
            else:
                self._clock_gap = None             # too little before the gap: start afresh
                self._clock_since = t
        clock = [(tt, c) for tt, _, c in earlier if tt >= self._clock_since]
        if len(clock) >= 10:
            tt = np.array([a for a, _ in clock])
            uu = np.array([c for _, c in clock])
            k = np.polyfit(tt - t, uu, 1)
            error = abs(sol.clock_m - k[1])
            sigma = float(np.std(uu - np.polyval(k, tt - t)))
            limit = max(self.par.clock_jump_m[0], 10 * sigma)
            self._clock_deviating = self._clock_deviating + 1 if error > limit else 0
            if self._clock_deviating >= 2:
                st = 2 if error >= self.par.clock_jump_m[1] else 1
                self._set(t, "clock", st, f"clock error jumps by {error / 299.792458:.1f} µs "
                                          f"({error:.0f} m)")
            else:
                self._set(t, "clock", 0, f"steady (drift {k[0] / 299.792458:+.3f} µs/s)")
        self._pos.append((t, x, float(sol.clock_m), pdop))
        f = sol if filtered is None else filtered
        self._motion(t, np.asarray(f.ecef, float),
                     float((getattr(f, "dop", None) or {}).get("pdop", 0.0) or 0.0))
        self._cross(t, sol, x, pdop)
        if channels:
            self._band_pairs(t, sol, channels)
        # Doppler versus orbit (every 5 solutions; paused after a data gap)
        if channels and self._n_sol % 5 == 1 and t > self._quiet_until:
            dk = po.doppler_check(channels, sol)
            if dk is not None and len(dk["satellites"]) >= 4:
                s = dk["spread_hz"]
                st = _level(s, self.par.doppler_hz)
                text = f"spread {s:.0f} Hz around the crystal offset {dk['crystal_ppm']:+.2f} ppm"
                if st:
                    text += doppler_detail(dk)
                self._set(t, "doppler", st, text)
        # time versus computer clock
        if gps_expected is not None:
            d = (sol.t_gps - gps_expected + 302400.0) % 604800.0 - 302400.0
            st = _level(abs(d), self.par.time_s)
            self._set(t, "time", st, f"GPS time {d:+.1f} s compared to the computer clock")

    def _decay_doppler(self, t: float) -> None:
        """Lower a Doppler finding that was not confirmed for doppler_hold_s."""
        p = self.p["doppler"]
        if p.level and t - p._last_high >= self.par.doppler_hold_s:
            self._set(t, "doppler", 0, f"not confirmed for {self.par.doppler_hold_s:.0f} s "
                                       f"(last: {p.text})")

    def _decay_ephemeris(self, t: float) -> None:
        """Lower an ephemeris finding after ephemeris_hold_s without a new one."""
        p = self.p["ephemeris"]
        if p.level and t - p._last_high >= self.par.ephemeris_hold_s:
            self._set(t, "ephemeris", 0, f"no new finding for {self.par.ephemeris_hold_s:.0f} s "
                                         f"(last: {p.text})")

    # ---- ephemeris ---------------------------------------------------------
    def ephemeris(self, t: float, prn: int, eph: dict, compare: Optional[dict] = None) -> None:
        """Check a new ephemeris: physically plausible? does it match the stored one?"""
        from . import position as po
        name = f"PRN {prn}" if po.system_of(prn) == "gps" else po.sat_label(prn)
        orbit = orbit_kind(eph)
        if orbit is None:
            a, e = semi_major_axis(eph) or 0.0, float(eph.get("e") or 0.0)
            self._set(t, "ephemeris", 2, f"{name}: orbit with semi-major axis {a / 1e3:.0f} km "
                                         f"and eccentricity {e:.3f} – impossible")
            return
        if compare is None:
            if not self.p["ephemeris"].level:
                extra = "" if orbit in ("GPS orbit", "Galileo orbit", "BeiDou MEO orbit") \
                    else f", {orbit}"
                self._set(t, "ephemeris", 0, f"plausible (last {name}{extra})")
            return
        # compare the satellite position from both data sets at the reference time
        tm = eph["toe"]
        d = float(np.linalg.norm(po.satellite_position(eph, tm)
                                 - po.satellite_position(compare, tm)))
        st = _level(d, self.par.orbit_m)
        self._set(t, "ephemeris", st,
                  f"{name}: deviates {d:.0f} m from the cache" if st else
                  f"{name} matches the cache ({d:.0f} m)")

    # ---- OSNMA ---------------------------------------------------------------
    def osnma(self, t: float, status: dict) -> None:
        """Assess the state of the OSNMA receiver (osnma.Receiver.status()).

        A wrong TESLA key or root key signature cannot come from a bad
        reception (every page has passed its CRC): alarm. A single wrong tag
        can also mean that the navigation data changed within the subframe:
        suspicious, alarm only from osnma_tags_alarm failures on."""
        if not status.get("transmitting"):
            return
        c = status["counts"]
        prev = getattr(self, "_osnma_prev", {})
        self._osnma_prev = dict(c)
        new_tags = c["tags_failed"] - prev.get("tags_failed", 0)
        new_keys = c["keys_failed"] + c.get("sig_failed", 0) - \
            prev.get("keys_failed", 0) - prev.get("sig_failed", 0)
        last = (status.get("failures") or ["–"])[-1]
        if new_keys > 0:
            self._set(t, "osnma", 2, f"TESLA key or signature wrong ({last})")
            return
        if new_tags > 0:
            lvl = 2 if c["tags_failed"] >= self.par.osnma_tags_alarm and \
                c["tags_failed"] > c["tags_ok"] else 1
            self._set(t, "osnma", lvl, f"{c['tags_failed']} tag(s) do not match ({last})")
            return
        p = self.p["osnma"]
        if p.level and t - p._last_high < self.par.osnma_hold_s:
            return
        auth = ", ".join(f"E{x:02d}" for x in status.get("authenticated", ())) or "none yet"
        if status.get("root_key") is None:
            text = "OSNMA received, TESLA root key not yet complete"
        else:
            text = (f"{c['tags_ok']} tags ok, root key {status['root_key']}, "
                    f"authenticated: {auth}")
        if p.level:
            text = f"no new failure for {self.par.osnma_hold_s:.0f} s; " + text
        self._set(t, "osnma", 0, text)

    # ---- overall picture ---------------------------------------------------
    def traffic_light(self) -> dict:
        own = {k: p for k, p in self.p.items() if k not in REGIONAL}
        jam = max(p.level for p in own.values() if p.kind == JAMMING)
        onset = min((p.since for p in own.values()
                     if p.kind == JAMMING and p.level and p.since is not None), default=None)
        conseq = {k for k in CONSEQUENCES if onset is not None and self.p[k].level
                  and (self.p[k].since or 0.0) >= onset - 2.0}
        spoof = max([p.level for k, p in own.items() if p.kind == SPOOFING and k not in conseq]
                    or [0])
        # the region (aircraft) raises a quiet own picture to "suspicious" at most
        jam = max(jam, min(self.p["aircraft"].level, 1))
        spoof = max(spoof, min(self.p["aircraft_pos"].level, 1))
        level = max(jam, spoof, 1 if conseq else 0)
        if level == 0:
            text = "normal"
        else:
            parts = []
            if jam == 1 and self._fallen and not any(
                    p.level for k, p in self.p.items() if p.kind == JAMMING
                    and k not in ("cn0_drop", "losses")):
                parts.append("signal weaker (antenna, cable or supply?)")
            elif jam:
                parts.append("jamming")
            if spoof:
                parts.append("spoofing")
            text = (" and ".join(parts)) + (" – alarm" if level == 2 else " – suspicious")
            text = text[0].upper() + text[1:]
            regional = [k for k in REGIONAL if self.p[k].level]
            if regional and level == 1 and not any(
                    p.level for k, p in own.items() if k not in conseq):
                text += " (aircraft in the region)"
            if conseq:
                text += "; measurements corrupted by it"
        return {"level": level, "text": text, "jamming": jam, "spoofing": spoof,
                "consequences": sorted(conseq)}

    def summary_lines(self) -> List[str]:
        """End of a run: the overall light and every check – evaluated how often,
        from when, its level now and the highest it reached. Checks never evaluated
        are named in one line (no data for them, e.g. no second band)."""
        z = self.traffic_light()
        out = [f"Guard at the end: {z['text']}"]
        idle = []
        for k, p in self.p.items():
            if not p.active:
                idle.append(p.name)
                continue
            line = (f"  {p.name}: {LEVELS[p.level]} – {p.text} "
                    f"({p.evaluated}× from {p.first_t:.0f} s")
            if p.max_level:
                line += f"; highest {LEVELS[p.max_level]}: {p.max_text}"
            out.append(line + ")")
        if idle:
            out.append("  not evaluated (no data for them): " + ", ".join(idle))
        return out

    def state(self) -> dict:
        z = self.traffic_light()
        z["checks"] = [dict(p.as_dict(), consequence=k in z["consequences"])
                       for k, p in self.p.items()]
        z["events"] = list(self.events[-50:])
        z["highest"] = max(p.max_level for p in self.p.values())
        z["space_weather"] = self.space.summary() if self.space is not None else None
        z["gaps"] = [{"t": g["t"], "sats": len(g["sats"]), "back": len(g["back"]),
                      "clock_ms": g["clock_ms"], "open": g is self._gap} for g in self.gaps]
        return z


def same_satellite(ids) -> List[tuple]:
    """(id near 1.57 GHz, id on a lower band) of every satellite present on both: GPS L1 with
    L2C or L5, Galileo E1 with E5a or E5b, BeiDou B1C (else B1I) with B2a, B2b or B3I, GLONASS G1 with G2 (by channel)."""
    from . import position as po
    have = set(ids)
    out = []
    for uppers, lowers in (((0,), (po.L2C_ID, po.L5_ID)),
                           ((po.GAL_ID,), (po.E5A_ID, po.E5B_ID)),
                           ((po.BDS_ID, po.B1I_ID), (po.B2A_ID, po.B2B_ID, po.B3I_ID)),
                           ((po.GLO_ID,), (po.G2_ID,))):
        for n in range(1, 64):
            a = next((u + n for u in uppers if u + n in have), None)
            b = next((w + n for w in lowers if w + n in have), None)
            if a is not None and b is not None:
                out.append((a, b))
    return out


def _upper_label(i: int) -> str:
    from . import position as po
    if po.is_b1i(i):
        return f"C{i - po.B1I_ID:02d} B1I"
    band = "E1" if po.is_galileo(i) else "B1C" if po.is_beidou(i) else "G1" if po.is_glonass(i) else "L1"
    return f"{po.sat_label(i)} {band}"


# ---------------------------------------------------------------------------
# Search for double correlation peaks (runs in the background process)
# ---------------------------------------------------------------------------
def peak_job(iq: np.ndarray, start: int, fs: float, channels: Sequence[tuple],
             ms: int = 40, margin_hz: float = 4000.0, step_hz: float = 500.0) -> dict:
    """Correlation surface of the tracked PRNs: is there, apart from the tracked
    signal, a second one with a different code phase?

    channels: (prn, doppler_hz, code_start_sample_absolute) of the tracked satellites.
    Returns per PRN: significance z1/z2 of main and second peak, separation in dB,
    offset in chips and whether the tracker follows the stronger peak.
    """
    import time
    from .acquisition import correlate, samples_per_ms
    from .constants import F_CHIP
    t0 = time.time()
    n = samples_per_ms(fs)
    ms = min(ms, iq.size // n)
    if ms < 5 or not channels:
        return {"results": [], "compute_time": 0.0}
    dop = [d for _, d, _ in channels]
    dopplers = np.arange(min(dop) - margin_hz, max(dop) + margin_hz + 1, step_hz)
    prns = [p for p, _, _ in channels]
    raw = correlate(iq[: ms * n], fs, ms, dopplers, prns, surface_prns=prns)
    chips_per_sample = F_CHIP / fs
    excl = int(math.ceil(1.5 / chips_per_sample))
    out = []
    for prn, d_trk, cs in channels:
        F = raw["surfaces"][prn].astype(np.float64)        # [D, n]
        mask = np.ones(n, dtype=bool)
        cp_trk = (cs - start) % n
        i1 = np.unravel_index(int(np.argmax(F)), F.shape)
        for c in (i1[1], int(round(cp_trk)) % n):
            mask[np.arange(c - excl, c + excl + 1) % n] = False
        rest = F[:, mask]
        mu, sigma = float(rest.mean()), float(rest.std())
        j = np.unravel_index(int(np.argmax(rest)), rest.shape)
        cols = np.nonzero(mask)[0]
        i2 = (j[0], int(cols[j[1]]))
        p1, p2 = float(F[i1]), float(F[i2])
        # the second peak is "second" relative to the stronger of the two: tracked column
        trk_col = int(round(cp_trk)) % n
        di_trk = int(np.argmin(np.abs(dopplers - d_trk)))
        dist = abs(((i1[1] - trk_col + n / 2) % n) - n / 2)
        tracking_strongest = dist <= excl and abs(i1[0] - di_trk) <= 2
        if not tracking_strongest:
            # the main peak is not the tracked one: report the tracked one for comparison
            p2 = float(F[:, max(0, trk_col - 1):trk_col + 2].max())
            i2 = (di_trk, trk_col)
        offset = ((i2[1] - i1[1] + n / 2) % n - n / 2) * chips_per_sample
        out.append({
            "prn": int(prn),
            "z1": (p1 - mu) / sigma if sigma > 0 else 0.0,
            "z2": (p2 - mu) / sigma if sigma > 0 else 0.0,
            "separation_db": 10 * math.log10(max(p1 - mu, 1e-12) / max(p2 - mu, 1e-12)),
            "offset_chips": float(offset),
            "doppler1": float(dopplers[i1[0]]), "doppler2": float(dopplers[i2[0]]),
            "tracking_strongest": bool(tracking_strongest),
        })
    return {"results": out, "compute_time": time.time() - t0, "start": start}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def second_band_positions(path: str):
    """Positions of a second band from `gnsslab pos --json`: (name, [(t_gps, ecef)]).
    The name says which signals were used, e.g. "L5 band (E5a, B2a)"."""
    import json
    from . import position as po
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    epochs = [(float(e["t_gps"]), np.asarray(e["ecef"], float)) for e in d.get("epochs", [])]
    if not epochs:
        raise ValueError(f"{path}: no positions (expected the JSON of 'gnsslab pos --json')")
    ids = {int(i) for e in d["epochs"] for i in e.get("satellites", [])}
    kinds = sorted({po.sat_label(i).split(" ")[1] if " " in po.sat_label(i)
                    else {"G": "GPS", "E": "E1", "C": "B1C", "S": "SBAS", "R": "GLONASS"}
                    .get(po.sat_label(i)[0], "?") for i in ids})
    band = "L1 band" if not ids or min(ids) <= po.L5_ID else \
        "G2 band" if min(ids) > po.G2_ID else "B3 band" if min(ids) > po.B3I_ID else "L2 band" if min(ids) > po.L2C_ID else \
        "E5b band" if min(ids) > po.E5B_ID else "L5 band"
    epochs.sort(key=lambda e: e[0])
    return f"{band} ({', '.join(kinds)})", epochs


def time_from_filename(path: str) -> Optional[float]:
    """Start time from names like gps_live_20261209_182533.bin (local time) – otherwise None."""
    import os
    import re
    import time
    m = re.search(r"(\d{8})_(\d{6})", os.path.basename(path))
    if not m:
        return None
    try:
        return time.mktime(time.strptime(m.group(1) + m.group(2), "%Y%m%d%H%M%S"))
    except ValueError:
        return None


def example_scenario(locator: str, duration: float, fs: float = 2e6, tow: float = 300626.0,
                     week: int = 2448, max_sats: int = 6, jammers: Sequence = (),
                     spoofer: Optional[dict] = None, seed: int = 4, ppm: float = 0.5):
    """Orbit-consistent scenario at `locator`, optionally with jammers and a spoofer.

    spoofer: {"locator": locator of the faked position, "start_s": 0, "cn0": 48,
              "time_offset_s": 0}. The spoofer transmits a separate, self-consistent
    signal for every PRN – like a simulator with one antenna: all equally
    strong, position and time chosen freely.
    The result is for analysis as a file only – never transmit it.
    """
    from . import position as po
    f = po.maidenhead_square(locator)
    sz, rx = po.scenario_from_orbits(f["lat"], f["lon"], 75.0, tow, duration, fs=fs, week=week,
                                     max_sats=max_sats, ppm=ppm, seed=seed)
    sz.jammers = list(jammers)
    if spoofer:
        g = po.maidenhead_square(spoofer["locator"])
        cn0 = float(spoofer.get("cn0", 48.0))
        sp, _ = po.scenario_from_orbits(g["lat"], g["lon"], 75.0,
                                        tow + float(spoofer.get("time_offset_s", 0.0)), duration,
                                        fs=fs, week=week, max_sats=max_sats, ppm=ppm,
                                        seed=seed + 1, cn0=(cn0, cn0))
        for x in sp.sats:
            x.start_s = float(spoofer.get("start_s", 0.0))
        sz.sats += sp.sats
    return sz, rx
