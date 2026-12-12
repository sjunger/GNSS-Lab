"""GNSS frequency bands that GNSS-Lab can record, and which of their signals
it processes.

The HackRF tunes from 1 MHz to 6 GHz, but sees at most 20 MHz at a time. Each
entry below is one recording set-up: centre frequency, sample rate and
baseband filter chosen so that the main lobes of the band's signals fit.
`gnsslab record --band NAME` uses it, `gnsslab bands` lists all of them.

Status of a signal:
  "done"     – acquisition, tracking, navigation message and position exist
  "planned"  – the band can be recorded and checked (gnsslab info); the signal
               processing is a future stage and needs its own release

The 10.23-Mchip/s signals (L5, E5a/b, B2a/b, B3I) have a main lobe of
±10.23 MHz; the HackRF's 20 MS/s keep ±10 MHz of it – a loss of a few tenths
of a dB, but the sharper code edges of the wide signals stay mostly intact.

The antenna used for development covers 1561–1602 MHz: the lower bands
(L2, L5, E5, E6, B2, B3, G2) need a multi-band antenna.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

from .constants import F_L1

ANTENNA_RANGE_HZ = (1561e6, 1602e6)      # antenna used for development


@dataclass(frozen=True)
class Signal:
    name: str                  # e.g. "GPS L5"
    carrier_hz: float          # centre of the signal (GLONASS: channel 0)
    chip_rate_hz: float        # main lobe ±chip rate (BOC: wider, see note)
    status: str                # "done" or "planned"
    note: str = ""


@dataclass(frozen=True)
class Band:
    name: str                  # command line name
    title: str
    fc_hz: float               # centre of the recording
    fs_hz: float               # sample rate
    filter_hz: Optional[float]  # HackRF baseband filter (None: hackrf_transfer's choice)
    signals: Tuple[Signal, ...] = field(default_factory=tuple)
    then: str = ""             # next command for the recording

    @property
    def status(self) -> str:
        return "done" if any(s.status == "done" for s in self.signals) else "planned"

    @property
    def span_hz(self) -> Tuple[float, float]:
        return self.fc_hz - self.fs_hz / 2, self.fc_hz + self.fs_hz / 2

    def mb_per_s(self) -> float:
        return 2 * self.fs_hz / 1e6                       # int8 I + Q

    def in_antenna_range(self, rng: Tuple[float, float] = ANTENNA_RANGE_HZ) -> bool:
        lo, hi = self.fc_hz - 0.4 * self.fs_hz, self.fc_hz + 0.4 * self.fs_hz
        return lo >= rng[0] - 1e6 and hi <= rng[1] + 4e6


G2_BASE, G2_STEP = 1246e6, 437.5e3       # GLONASS L2OF: 1246 MHz + k · 437.5 kHz

BANDS: Dict[str, Band] = {b.name: b for b in (
    Band("l1", "L1 / E1 / B1C (default)", F_L1, 4e6, None, (
        Signal("GPS L1 C/A", F_L1, 1.023e6, "done"),
        Signal("Galileo E1", F_L1, 1.023e6, "done", "BOC(1,1)"),
        Signal("BeiDou B1C", F_L1, 1.023e6, "done", "BOC(1,1) pilot/data"),
        Signal("EGNOS (SBAS) L1", F_L1, 1.023e6, "done"),
    ), "gnsslab pos FILE --system all"),
    Band("wide", "L1 + BeiDou B1I (wideband, then 'gnsslab split')", 1568.259e6, 20e6, 20e6, (
        Signal("GPS L1 C/A, Galileo E1, BeiDou B1C, EGNOS", F_L1, 1.023e6, "done"),
        Signal("BeiDou B1I", 1561.098e6, 2.046e6, "done", "D1, D2 (beta)"),
    ), "gnsslab split FILE"),
    Band("glonass", "GLONASS L1OF (G1)", 1601.71875e6, 10e6, 9e6, (
        Signal("GLONASS L1OF", 1602e6, 0.511e6, "done", "FDMA k = −7 … +6, 562.5 kHz"),
    ), "gnsslab pos FILE --system glonass"),
    Band("l5", "L5 / E5a / B2a", 1176.45e6, 20e6, 20e6, (
        Signal("GPS L5", 1176.45e6, 10.23e6, "done", "stage 10: I5 tracked, CNAV"),
        Signal("Galileo E5a", 1176.45e6, 10.23e6, "done", "stage 10: E5a-I tracked, F/NAV"),
        Signal("BeiDou B2a", 1176.45e6, 10.23e6, "done", "stage 10: B2a_data tracked, B-CNAV2"),
    ), "gnsslab pos FILE --system l5+e5a+b2a"),
    Band("e5b", "E5b / B2b / B2I", 1207.14e6, 20e6, 20e6, (
        Signal("Galileo E5b", 1207.14e6, 10.23e6, "planned", "I/NAV"),
        Signal("BeiDou B2b", 1207.14e6, 10.23e6, "planned", "B-CNAV3, PPP-B2b"),
        Signal("BeiDou B2I", 1207.14e6, 2.046e6, "planned", "BeiDou-2, D1/D2"),
    )),
    Band("l2", "GPS L2C", 1227.6e6, 4e6, None, (
        Signal("GPS L2C", 1227.6e6, 1.023e6, "planned", "CM + CL time-multiplexed, CNAV"),
    )),
    Band("g2", "GLONASS L2OF (G2)", G2_BASE - G2_STEP / 2, 10e6, 9e6, (
        Signal("GLONASS L2OF", G2_BASE, 0.511e6, "planned", "FDMA k = −7 … +6, 437.5 kHz"),
    )),
    Band("b3", "BeiDou B3I", 1268.52e6, 20e6, 20e6, (
        Signal("BeiDou B3I", 1268.52e6, 10.23e6, "planned", "D1/D2"),
    )),
    Band("e6", "Galileo E6", 1278.75e6, 12e6, 10e6, (
        Signal("Galileo E6-B/C", 1278.75e6, 5.115e6, "planned", "HAS corrections (C/NAV)"),
    )),
)}


def get(name: str) -> Band:
    try:
        return BANDS[name]
    except KeyError:
        raise ValueError(f"unknown band '{name}' – known: {', '.join(BANDS)}") from None


def for_frequency(fc_hz: float, tol_hz: float = 1e3) -> Optional[Band]:
    """The band whose centre is fc_hz (to describe a recording), or None."""
    return next((b for b in BANDS.values() if abs(b.fc_hz - fc_hz) <= tol_hz), None)


def table() -> List[List[str]]:
    """Rows for `gnsslab bands`."""
    rows = []
    for b in BANDS.values():
        lo, hi = b.span_hz
        rows.append([b.name, b.title, f"{b.fc_hz / 1e6:.5f}", f"{b.fs_hz / 1e6:g}",
                     f"{b.filter_hz / 1e6:g}" if b.filter_hz else "auto",
                     f"{lo / 1e6:.1f}–{hi / 1e6:.1f}", b.status,
                     "" if b.in_antenna_range() else "multi-band antenna"])
    return rows
