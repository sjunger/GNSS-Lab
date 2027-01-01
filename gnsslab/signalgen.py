"""Synthetic GPS L1 C/A and Galileo E1 signal generator (file only, never transmitted).

Produces complex baseband samples as an SDR would deliver them after mixing
down to 0 Hz – including the typical imperfections of a HackRF One:

  * several satellites with their own Doppler, code phase and C/N0
  * code Doppler (the code is compressed/stretched with the carrier, factor 1/1540)
  * 50 bit/s navigation bits (synchronous to the code periods) – random or
    as a real navigation message with parity, TOW and example ephemerides
  * receiver crystal offset in ppm – affects mixing frequency AND sample rate
  * white Gaussian noise, level in dBFS, int8 quantisation, DC offset
  * Galileo E1 satellites (stage 6B): E1-B data and E1-C pilot with BOC(1,1)
    subcarrier and secondary code; I/NAV message (stage 6B step 3) or random symbols
  * jammers (continuous wave or noise, time-limited) and time-limited
    satellite signals – for re-creating jamming and spoofing scenarios for
    the guard (stage 6) as files

Crystal offset model ε (= ppm·1e-6): the receiver counts samples at rate
fs·(1+ε) and mixes with f_L1·(1+ε). For sample n the true time is
τ = n / (fs·(1+ε)). In baseband every satellite therefore appears at about
f_doppler − ε·f_L1; the common part −ε·f_L1 is the "crystal offset" that
the acquisition estimates.

Code phase convention: `code_phase` [chips] is the delay of the code – the
code start (chip 0) lies at sample code_phase·fs/f_chip. The acquisition
returns exactly this value as `code_phase_chips`.

Transmitting generated signals is neither intended nor permitted.
"""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field
from typing import Dict, Optional, Sequence

import numpy as np

from .cacode import ca_code
from .constants import BITRATE, CODE_LEN, CODES_PER_BIT, F_CHIP, F_L1
from .iq import get_format, write_iq


@dataclass
class SatSignal:
    """Parameters of a simulated satellite signal."""
    prn: int
    doppler: float = 0.0           # satellite Doppler [Hz] (without crystal offset)
    doppler_rate: float = 0.0      # change of the Doppler [Hz/s] (real up to about ±1 Hz/s)
    code_phase: float = 0.0        # code delay at the first sample [chips]
    cn0: float = 45.0              # carrier-to-noise density [dB-Hz]
    carrier_phase: float = 0.0     # initial carrier phase [rad]
    nav_bits: Optional[Sequence[int]] = None   # ±1 sequence; None = message or random
    nav_tow_s: Optional[float] = None          # navigation message: transmit time (second of
                                               # GPS week) at the start of bit 0; None = random bits
    nav_week: int = 2448                       # GPS week of the navigation message
    bit_offset_ms: int = 0         # how many ms the first bit has already been running (0–19)
    seed: Optional[int] = None     # for random navigation bits
    start_s: float = 0.0           # signal only from this time on [s] (e.g. spoofer)
    end_s: Optional[float] = None  # signal only until this time [s]
    slot: Optional[int] = None     # GLONASS: orbital slot 1–24 (prn = channel k + 8)
    system: str = "gps"            # "gps" (C/A) or "galileo" (E1-B/C, BOC(1,1), stage 6B);
                                   # Galileo: code_phase in chips of the 4092-chip code,
                                   # E1-B symbols (250/s): I/NAV from nav_tow_s (second
                                   # of week, GST) or random; pilot with secondary code;
                                   # "beidou" (B1C, stage 7): code_phase in chips of the
                                   # 10230-chip code, B-CNAV1 from nav_tow_s (GPS second of
                                   # week, frame start) or random symbols (100/s);
                                   # "b1i" (BeiDou B1I, 1561.098 MHz, stage 7 step 7):
                                   # code_phase in chips of the 2046-chip code, D1 from
                                   # nav_tow_s (GPS second of week) or random bits, NH code;
                                   # "l5" (GPS L5, 1176.45 MHz, stage 10): code_phase in chips
                                   # of the 10230-chip code, I5 with CNAV symbols from
                                   # nav_tow_s or random symbols and NH10, Q5 pilot with NH20;
                                   # "e5a" (Galileo E5a, 1176.45 MHz, stage 10): E5a-I with
                                   # F/NAV symbols (nav_tow_s = GST) and CS20, E5a-Q with CS100;
                                   # "b2a" (BeiDou B2a, 1176.45 MHz, stage 10): B2a_data with
                                   # 5-ms B-CNAV2 symbols (nav_tow_s = GPS time) and 00010,
                                   # B2a_pilot with its 100-chip Weil secondary code;
                                   # "e5b" (Galileo E5b, 1207.14 MHz, stage 14): E5b-I with
                                   # I/NAV (nav_tow_s = GST) and CS4, E5b-Q with CS100;
                                   # "b2b" (BeiDou B2b, 1207.14 MHz, stage 14): B2b_I with
                                   # 1-ms B-CNAV3 symbols (nav_tow_s = GPS time);
                                   # "l2c" (GPS L2C, 1227.60 MHz, stage 15): code_phase in
                                   # slots of 1/1.023 µs, CM with CNAV symbols of 20 ms
                                   # (nav_tow_s = GPS time) and the pilot CL in turns;
                                   # "e6" (Galileo E6, 1278.75 MHz, stage 17): E6-B with
                                   # 1-ms C/NAV symbols carrying HAS pages (nav_tow_s = GST)
                                   # and E6-C with CS100, s = (e_B − e_C)/√2;
                                   # "b3i" (BeiDou B3I, 1268.52 MHz, stage 19): as "b1i"
                                   # "b2i" (BeiDou B2I, 1207.14 MHz, stage 22): as "b1i"
                                   # with the 10230-chip code at 10.23 Mcps


@dataclass
class Jammer:
    """Interference signal (for synthetic files only).

    kind "cw": unmodulated carrier at `frequency` (baseband) – narrow line
    kind "noise": white noise over the whole band – level rises
    js_db: power relative to the receiver noise power [dB]
    """
    kind: str = "cw"
    js_db: float = 20.0
    frequency: float = 0.0
    start_s: float = 0.0
    end_s: Optional[float] = None


@dataclass
class Scenario:
    """Complete description of a synthetic recording."""
    fs: float = 4e6
    ppm: float = 0.0               # receiver crystal offset [ppm]
    level_dbfs: float = -31.5      # total level (noise + signals) [dBFS]
    dc: complex = 0j               # DC offset [LSB]
    seed: Optional[int] = None
    sats: list = field(default_factory=list)
    jammers: list = field(default_factory=list)
    fc: float = F_L1               # centre frequency of the receiver [Hz] (wideband: 1568.259 MHz)
    # BeiDou D2 of the GEOs (beta): corrections in subframes 2–5, as d2nav.correction_infos
    d2_corr: Optional[dict] = None
    gps_config: Optional[Dict[int, int]] = None    # GPS: subframe 4, page 25 (4 bits per PRN)
    d1_hea: Optional[Dict[int, int]] = None        # D1: health words by satellite (almanac)

    def measured_doppler(self, sat: SatSignal) -> float:
        """Frequency at which the satellite appears in baseband [Hz]."""
        eps = self.ppm * 1e-6
        return (sat.doppler + carrier_of(sat.system, sat.prn) - self.fc - eps * self.fc) / (1 + eps)

    def offset_hz(self) -> float:
        """Common frequency offset caused by the crystal [Hz]."""
        eps = self.ppm * 1e-6
        return -eps * self.fc / (1 + eps)


def carrier_of(system: str, prn: int = 0) -> float:
    if system == "e6":
        from .e6 import F_E6
        return F_E6
    if system == "l2c":
        from .l2c import F_L2
        return F_L2
    if system in ("e5b", "b2b", "b2i"):
        from .e5b import F_E5B
        return F_E5B
    if system in ("l5", "e5a", "b2a"):
        from .l5 import F_L5
        return F_L5
    if system == "glonass":                       # FDMA: prn = channel id k + 8
        from .glonass import carrier
        return carrier(prn)
    if system == "g2":                            # stage 21
        from .g2 import carrier
        return carrier(prn)
    if system == "b1i":
        from .b1i import F_CARRIER
        return F_CARRIER
    if system == "b3i":
        from .b3i import F_B3I
        return F_B3I
    return F_L1


def chip_rate_of(system: str) -> float:
    if system == "e6":
        from .e6 import F_CHIP as F_E6_CHIP
        return F_E6_CHIP
    if system in ("l5", "e5a", "b2a", "e5b", "b2b", "b3i"):
        from .l5 import F_CHIP as F_L5_CHIP
        return F_L5_CHIP
    if system in ("glonass", "g2"):
        from .glonass import F_CHIP as F_GLO_CHIP
        return F_GLO_CHIP
    if system in ("b1i", "b2i"):
        from .b1i import F_CHIP as F_B1I_CHIP
        return F_B1I_CHIP
    return F_CHIP


class Generator:
    """Produces the samples of a scenario block by block with continuous phase."""

    def __init__(self, sz: Scenario, n_total: int):
        self.sz = sz
        self.rng = np.random.default_rng(sz.seed)
        eps = sz.ppm * 1e-6
        self.dt = 1.0 / (sz.fs * (1 + eps))         # true time per sample
        # noise with variance 1 (complex), signal amplitudes relative to it:
        # C/N0 = A² / N0 with N0 = σ²/fs  ->  A = sqrt(10^(cn0/10) / fs)
        self.amp = [np.sqrt(10 ** (s.cn0 / 10) / sz.fs) for s in sz.sats]
        p_total = 1.0 + sum(a * a for a in self.amp)
        self.scale = 128.0 * 10 ** (sz.level_dbfs / 20) / np.sqrt(p_total)
        # prepare navigation bits (random if not given)
        duration = n_total * self.dt
        n_bits = int(np.ceil(duration * BITRATE * 1.01)) + 3
        self.bits = []
        self.frame_lead = []      # BeiDou: code periods since the last frame start at sample 0
        for s in sz.sats:
            lead = 0
            if s.system in ("b1i", "b3i", "b2i"):
                from . import d1nav
                r = np.random.default_rng(s.seed if s.seed is not None else
                                          (None if sz.seed is None else sz.seed * 100 + s.prn))
                from .b1i import is_geo
                if is_geo(s.prn):                          # D2: 500 bit/s, no NH (beta)
                    from . import d2nav
                    n_d2 = int(np.ceil(duration * d2nav.BIT_RATE * 1.01)) + 3
                    if s.nav_bits is not None:
                        b = np.asarray(s.nav_bits, dtype=np.float32)
                    elif s.nav_tow_s is not None:
                        from .navigation import toe_for
                        sow = (s.nav_tow_s - d1nav.BDT_GPS_S) % 604800.0
                        fr = int(np.floor(sow / 3.0) * 3)
                        lead = int(round((sow - fr) * 1000))       # ms since the frame start
                        wk = s.nav_week - d1nav.BDT_WEEK_OFFSET
                        eph = d2nav.example_ephemeris(s.prn, toe_for(fr), wk)
                        nb = d2nav.encode_bits(eph, fr, n_d2 + lead // 2 + 2,
                                               corr=sz.d2_corr)
                        b = (1.0 - 2.0 * nb).astype(np.float32)
                    else:
                        b = r.choice(np.array([-1.0, 1.0], dtype=np.float32), n_d2)
                    self.bits.append(b)
                    self.frame_lead.append(lead)
                    continue
                if s.nav_bits is not None:
                    b = np.asarray(s.nav_bits, dtype=np.float32)
                elif s.nav_tow_s is not None:
                    from .navigation import toe_for
                    sow = (s.nav_tow_s - d1nav.BDT_GPS_S) % 604800.0
                    sf = int(np.floor(sow / 6.0) * 6)
                    lead = int(round((sow - sf) * 1000))           # ms since the subframe start
                    wk = s.nav_week - d1nav.BDT_WEEK_OFFSET
                    eph = d1nav.example_ephemeris(s.prn, toe_for(sf), wk)
                    nb = d1nav.encode_bits(eph, s.prn, sf, n_bits + lead // 20 + 2, sz.d1_hea)
                    b = (1.0 - 2.0 * nb).astype(np.float32)
                else:
                    b = r.choice(np.array([-1.0, 1.0], dtype=np.float32), n_bits)
                self.bits.append(b)
                self.frame_lead.append(lead)
                continue
            if s.system == "l5":                          # 10-ms CNAV symbols (stage 10)
                from . import cnav
                n_sym = int(np.ceil(duration * 100 * 1.01)) + 3
                if s.nav_bits is not None:
                    b = np.asarray(s.nav_bits, dtype=np.float32)
                elif s.nav_tow_s is not None:
                    # lead: ms since the start of the message at sample 0
                    b, lead = cnav.encode_symbols(s.prn, s.nav_week, s.nav_tow_s, n_sym)
                else:
                    r = np.random.default_rng(None if sz.seed is None else sz.seed * 100 + s.prn)
                    b = r.choice(np.array([-1.0, 1.0], dtype=np.float32), n_sym)
                self.bits.append(b)
                self.frame_lead.append(lead)
                continue
            if s.system == "l2c":                         # 20-ms CNAV symbols (stage 15)
                from . import cnav
                n_sym = int(np.ceil(duration * 50 * 1.01)) + 3
                if s.nav_bits is not None:
                    b = np.asarray(s.nav_bits, dtype=np.float32)
                elif s.nav_tow_s is not None:
                    b, lead = cnav.encode_symbols(s.prn, s.nav_week, s.nav_tow_s, n_sym, "l2c")
                else:
                    r = np.random.default_rng(None if sz.seed is None else sz.seed * 100 + s.prn)
                    b = r.choice(np.array([-1.0, 1.0], dtype=np.float32), n_sym)
                self.bits.append(b)
                self.frame_lead.append(lead)
                continue
            if s.system == "e5a":                         # 20-ms F/NAV symbols (stage 10)
                from . import fnav
                n_sym = int(np.ceil(duration * 50 * 1.01)) + 3
                if s.nav_bits is not None:
                    b = np.asarray(s.nav_bits, dtype=np.float32)
                elif s.nav_tow_s is not None:
                    # lead: ms since the start of the page at sample 0
                    b, lead = fnav.encode_symbols(s.prn, s.nav_week, s.nav_tow_s, n_sym)
                else:
                    r = np.random.default_rng(None if sz.seed is None else sz.seed * 100 + s.prn)
                    b = r.choice(np.array([-1.0, 1.0], dtype=np.float32), n_sym)
                self.bits.append(b)
                self.frame_lead.append(lead)
                continue
            if s.system == "b2a":                         # 5-ms B-CNAV2 symbols (stage 10)
                from . import bcnav2
                n_sym = int(np.ceil(duration * 200 * 1.01)) + 3
                if s.nav_bits is not None:
                    b = np.asarray(s.nav_bits, dtype=np.float32)
                elif s.nav_tow_s is not None:
                    # lead: ms since the start of the frame at sample 0
                    b, lead = bcnav2.encode_symbols(s.prn, s.nav_week, s.nav_tow_s, n_sym)
                else:
                    r = np.random.default_rng(None if sz.seed is None else sz.seed * 100 + s.prn)
                    b = r.choice(np.array([-1.0, 1.0], dtype=np.float32), n_sym)
                self.bits.append(b)
                self.frame_lead.append(lead)
                continue
            if s.system == "e6":                          # C/NAV 1 ms (stage 17)
                from . import has
                n_sym = int(np.ceil(duration * 1000 * 1.01)) + 3
                if s.nav_bits is not None:
                    b = np.asarray(s.nav_bits, dtype=np.float32)
                elif s.nav_tow_s is not None:
                    # lead: ms since the start of the page at sample 0
                    b, lead = has.encode_symbols(s.prn, s.nav_tow_s, n_sym)
                else:
                    r = np.random.default_rng(None if sz.seed is None else sz.seed * 100 + s.prn)
                    b = r.choice(np.array([-1.0, 1.0], dtype=np.float32), n_sym)
                self.bits.append(b)
                self.frame_lead.append(lead)
                continue
            if s.system in ("e5b", "b2b"):                # I/NAV 4 ms, B-CNAV3 1 ms (stage 14)
                rate = 250 if s.system == "e5b" else 1000
                n_sym = int(np.ceil(duration * rate * 1.01)) + 3
                if s.nav_bits is not None:
                    b = np.asarray(s.nav_bits, dtype=np.float32)
                elif s.nav_tow_s is not None:
                    # lead: ms since the start of the page or frame at sample 0
                    if s.system == "e5b":
                        from .inav import encode_symbols_e5b as enc
                    else:
                        from .bcnav3 import encode_symbols as enc
                    b, lead = enc(s.prn, s.nav_week, s.nav_tow_s, n_sym)
                else:
                    r = np.random.default_rng(None if sz.seed is None else sz.seed * 100 + s.prn)
                    b = r.choice(np.array([-1.0, 1.0], dtype=np.float32), n_sym)
                self.bits.append(b)
                self.frame_lead.append(lead)
                continue
            if s.system in ("glonass", "g2"):                     # 10-ms symbols (stage 9)
                from . import gnav
                n_sym = int(np.ceil(duration * 100 * 1.01)) + 3
                if s.nav_bits is not None:
                    b = np.asarray(s.nav_bits, dtype=np.float32)
                elif s.nav_tow_s is not None:
                    eph = gnav.example_for(s.prn, s.nav_week, s.nav_tow_s, s.slot)
                    b, lead = gnav.encode_symbols(eph, s.nav_week, s.nav_tow_s, n_sym)
                else:
                    r = np.random.default_rng(None if sz.seed is None else sz.seed * 100 + s.prn)
                    b = np.repeat(r.choice(np.array([-1.0, 1.0], dtype=np.float32),
                                           n_sym // 2 + 2), 2) * np.tile([1.0, -1.0], n_sym // 2 + 2)
                self.bits.append(b)
                self.frame_lead.append(lead)
                continue
            if s.system == "beidou":
                from . import bcnav1
                r = np.random.default_rng(s.seed if s.seed is not None else
                                          (None if sz.seed is None else sz.seed * 100 + s.prn))
                n_sym = int(np.ceil(duration * 100 * 1.01)) + 3
                if s.nav_bits is not None:
                    b = np.asarray(s.nav_bits, dtype=np.float32)
                elif s.nav_tow_s is not None:
                    from .navigation import toe_for
                    sow = (s.nav_tow_s - bcnav1.BDT_GPS_S) % 604800.0
                    frame = np.floor(sow / 18.0) * 18.0      # frames start at multiples of 18 s
                    lead = int(round((sow - frame) * 100))
                    wk = s.nav_week - bcnav1.BDT_WEEK_OFFSET
                    eph = bcnav1.example_ephemeris(s.prn, toe_for(frame), wk)
                    b = bcnav1.encode_symbols(eph, s.prn, frame, n_sym + lead)[lead:]
                else:
                    b = r.choice(np.array([-1.0, 1.0], dtype=np.float32), n_sym)
                self.bits.append(b)
                self.frame_lead.append(lead)
                continue
            self.frame_lead.append(0)
            if s.system == "galileo":
                from .galileo import SYMBOL_RATE
                r = np.random.default_rng(s.seed if s.seed is not None else
                                          (None if sz.seed is None else sz.seed * 100 + s.prn))
                n_sym = int(np.ceil(duration * SYMBOL_RATE * 1.01)) + 3
                if s.nav_bits is not None:
                    b = np.asarray(s.nav_bits, dtype=np.float32)
                elif s.nav_tow_s is not None:
                    from . import inav
                    from .navigation import toe_for
                    wk = s.nav_week - inav.GST_WEEK_OFFSET
                    eph = inav.example_ephemeris(s.prn, toe_for(s.nav_tow_s), wk)
                    b = inav.encode_symbols(eph, s.nav_tow_s, n_sym, wk)
                else:
                    b = r.choice(np.array([-1.0, 1.0], dtype=np.float32), n_sym)
                self.bits.append(b)
                continue
            if s.nav_bits is not None:
                b = np.asarray(s.nav_bits, dtype=np.float32)
            elif s.nav_tow_s is not None:
                from .navigation import encode_message
                nb = encode_message(s.prn, s.nav_tow_s, n_bits, s.nav_week, config=sz.gps_config)
                b = (1.0 - 2.0 * nb).astype(np.float32)      # bit 0 -> +1, bit 1 -> −1
            else:
                r = np.random.default_rng(s.seed if s.seed is not None else
                                          (None if sz.seed is None else sz.seed * 100 + s.prn))
                b = r.choice(np.array([-1.0, 1.0], dtype=np.float32), n_bits)
            self.bits.append(b)
        self.codes = []
        for s in sz.sats:
            if s.system == "galileo":
                from .galileo import e1_code
                self.codes.append((e1_code(s.prn, "B"), e1_code(s.prn, "C")))
            elif s.system == "beidou":
                from .beidou import b1c_code
                self.codes.append((b1c_code(s.prn, "data"), b1c_code(s.prn, "pilot"),
                                   b1c_code(s.prn, "secondary")))
            elif s.system == "gps":
                self.codes.append(ca_code(s.prn))
            elif s.system in ("b1i", "b2i"):
                from .b1i import b1i_code
                self.codes.append(b1i_code(s.prn))
            elif s.system == "b3i":
                from .b3i import code as b3i_code
                self.codes.append(b3i_code(s.prn))
            elif s.system in ("glonass", "g2"):
                from .glonass import code as glo_code
                self.codes.append(glo_code())
            elif s.system == "l5":
                from .l5 import code as l5_code
                self.codes.append((l5_code(s.prn, "I"), l5_code(s.prn, "Q")))
            elif s.system == "l2c":
                from .l2c import code as l2c_code
                self.codes.append((l2c_code(s.prn, "CM"), l2c_code(s.prn, "CL")))
            elif s.system == "e5a":
                from .e5a import code as e5a_code, secondary_q
                self.codes.append((e5a_code(s.prn, "I"), e5a_code(s.prn, "Q"), secondary_q(s.prn)))
            elif s.system == "b2a":
                from .b2a import code as b2a_code, secondary_pilot
                self.codes.append((b2a_code(s.prn, "data"), b2a_code(s.prn, "pilot"),
                                   secondary_pilot(s.prn)))
            elif s.system == "e5b":
                from .e5b import code as e5b_code, secondary_q as e5b_secondary
                self.codes.append((e5b_code(s.prn, "I"), e5b_code(s.prn, "Q"),
                                   e5b_secondary(s.prn)))
            elif s.system == "b2b":
                from .b2b import code as b2b_code
                self.codes.append(b2b_code(s.prn))
            elif s.system == "e6":
                from .e6 import code as e6_code, secondary_c
                self.codes.append((e6_code(s.prn, "B"), e6_code(s.prn, "C"), secondary_c(s.prn)))
            else:
                raise ValueError(f"unknown system {s.system!r} "
                                 "(gps, galileo, beidou, b1i, glonass, l5, e5a, b2a, e5b, b2b, "
                                 "l2c, e6, b3i, g2, b2i)")
        # jammers: own random generator so that the base noise stays unchanged
        self.rng_jam = np.random.default_rng(None if sz.seed is None else sz.seed + 7919)

    def _doppler_cycles(self, i: int, tau):
        s = self.sz.sats[i]
        return s.doppler * tau + 0.5 * s.doppler_rate * tau * tau

    def _chips(self, i: int, tau):
        """Received code phase [chips] at true time tau (code grows with the Doppler)."""
        s = self.sz.sats[i]
        return chip_rate_of(s.system) * (tau + self._doppler_cycles(i, tau)
                                         / carrier_of(s.system, s.prn)) - s.code_phase

    def _carrier_cycles(self, i: int, tau):
        s = self.sz.sats[i]
        return (self._doppler_cycles(i, tau) + (carrier_of(s.system, s.prn) - self.sz.fc) * tau
                - self.sz.ppm * 1e-6 * self.sz.fc * tau)

    # --- expected values for tests (index i = position in sz.sats) ---
    def expected_chips(self, i: int, sample) -> np.ndarray:
        """Code phase [chips, continuous] at (fractional) sample positions."""
        return self._chips(i, np.asarray(sample, dtype=np.float64) * self.dt)

    def expected_doppler(self, i: int, sample) -> np.ndarray:
        """Frequency measured in baseband [Hz, per nominal second] at sample positions."""
        s = self.sz.sats[i]
        tau = np.asarray(sample, dtype=np.float64) * self.dt
        eps = self.sz.ppm * 1e-6
        return (s.doppler + s.doppler_rate * tau + carrier_of(s.system, s.prn) - self.sz.fc
                - eps * self.sz.fc) / (1 + eps)

    def expected_bit(self, i: int, sample) -> np.ndarray:
        """Navigation bit (±1) transmitted at the sample positions."""
        s = self.sz.sats[i]
        idx = np.floor(self.expected_chips(i, sample)).astype(np.int64)
        b = self.bits[i]
        if s.system in ("b1i", "b3i", "b2i"):
            from . import b1i, b3i
            b1 = b3i if s.system == "b3i" else b1i
            ms = np.floor_divide(idx, b1.CODE_LEN) + self.frame_lead[i]
            return b[np.floor_divide(ms, 2 if b1.is_geo(s.prn) else 20) % len(b)]
        period = np.floor_divide(idx, CODE_LEN) + s.bit_offset_ms
        return b[np.floor_divide(period, CODES_PER_BIT) % len(b)]

    def block(self, start: int, n: int) -> np.ndarray:
        """Samples [start, start+n) as complex64 in LSB (not yet quantised)."""
        sz = self.sz
        tau = (start + np.arange(n, dtype=np.float64)) * self.dt
        sig = np.zeros(n, dtype=np.complex128)
        for i, (s, a, code, bits) in enumerate(zip(sz.sats, self.amp, self.codes, self.bits)):
            # code: chip rate including code Doppler
            chips = self._chips(i, tau)
            code_idx = np.floor(chips).astype(np.int64)
            if s.system == "beidou":
                from . import beidou as bds
                period = np.floor_divide(code_idx, bds.CODE_LEN)
                ci = code_idx % bds.CODE_LEN
                d_ = code[0][ci] * bits[period % len(bits)]
                p_ = code[1][ci] * code[2][(period + self.frame_lead[i]) % bds.SEC_LEN]
                env = (np.sqrt(bds.P_DATA) * d_ + 1j * np.sqrt(bds.P_PILOT_A) * p_) \
                    * bds.subcarrier(chips) / np.sqrt(bds.P_DATA + bds.P_PILOT_A)
                cycles = np.mod(self._carrier_cycles(i, tau), 1.0)
                part = a * env * np.exp(1j * (2 * np.pi * cycles + s.carrier_phase))
                sig += part * _window(tau, s.start_s, s.end_s)
                continue
            if s.system == "l5":
                from . import l5 as l5m
                ms = np.floor_divide(code_idx, l5m.CODE_LEN) + self.frame_lead[i]
                ci = code_idx % l5m.CODE_LEN
                i5 = code[0][ci] * l5m.NH10_SIGN[ms % 10] * bits[np.floor_divide(ms, 10) % len(bits)]
                q5 = code[1][ci] * l5m.NH20_SIGN[ms % 20]
                env = (i5 + 1j * q5) / np.sqrt(2)
                cycles = np.mod(self._carrier_cycles(i, tau), 1.0)
                part = a * env * np.exp(1j * (2 * np.pi * cycles + s.carrier_phase))
                sig += part * _window(tau, s.start_s, s.end_s)
                continue
            if s.system == "l2c":
                from . import l2c
                # slots since a message start (12 s = 600 CM = 8 CL periods)
                slot = code_idx + self.frame_lead[i] * l2c.SLOTS_MS
                cm, cl = code
                env = cm[slot % cm.size] * bits[np.floor_divide(slot, cm.size) % len(bits)] \
                    + cl[slot % cl.size]
                cycles = np.mod(self._carrier_cycles(i, tau), 1.0)
                part = a * env * np.exp(1j * (2 * np.pi * cycles + s.carrier_phase))
                sig += part * _window(tau, s.start_s, s.end_s)
                continue
            if s.system == "e5a":
                from . import e5a as e5
                ms = np.floor_divide(code_idx, e5.CODE_LEN) + self.frame_lead[i]
                ci = code_idx % e5.CODE_LEN
                ei = code[0][ci] * e5.CS20_SIGN[ms % 20] * bits[np.floor_divide(ms, 20) % len(bits)]
                eq = code[1][ci] * code[2][ms % 100]
                env = (ei + 1j * eq) / np.sqrt(2)
                cycles = np.mod(self._carrier_cycles(i, tau), 1.0)
                part = a * env * np.exp(1j * (2 * np.pi * cycles + s.carrier_phase))
                sig += part * _window(tau, s.start_s, s.end_s)
                continue
            if s.system == "b2a":
                from . import b2a as b2
                ms = np.floor_divide(code_idx, b2.CODE_LEN) + self.frame_lead[i]
                ci = code_idx % b2.CODE_LEN
                bd = code[0][ci] * b2.SEC_DATA_SIGN[ms % 5] * bits[np.floor_divide(ms, 5) % len(bits)]
                bp = code[1][ci] * code[2][ms % 100]
                env = (bd + 1j * bp) / np.sqrt(2)
                cycles = np.mod(self._carrier_cycles(i, tau), 1.0)
                part = a * env * np.exp(1j * (2 * np.pi * cycles + s.carrier_phase))
                sig += part * _window(tau, s.start_s, s.end_s)
                continue
            if s.system == "e6":
                from . import e6 as e6m
                ms = np.floor_divide(code_idx, e6m.CODE_LEN) + self.frame_lead[i]
                ci = code_idx % e6m.CODE_LEN
                env = (code[0][ci] * bits[ms % len(bits)] - code[1][ci] * code[2][ms % 100]) \
                    / np.sqrt(2)
                cycles = np.mod(self._carrier_cycles(i, tau), 1.0)
                part = a * env * np.exp(1j * (2 * np.pi * cycles + s.carrier_phase))
                sig += part * _window(tau, s.start_s, s.end_s)
                continue
            if s.system in ("e5b", "b2b"):
                from . import e5b as eb
                ms = np.floor_divide(code_idx, eb.CODE_LEN) + self.frame_lead[i]
                ci = code_idx % eb.CODE_LEN
                if s.system == "e5b":
                    ei = code[0][ci] * eb.CS4_SIGN[ms % 4] * bits[np.floor_divide(ms, 4) % len(bits)]
                    env = (ei + 1j * code[1][ci] * code[2][ms % 100]) / np.sqrt(2)
                else:
                    env = code[ci] * bits[ms % len(bits)]
                cycles = np.mod(self._carrier_cycles(i, tau), 1.0)
                part = a * env * np.exp(1j * (2 * np.pi * cycles + s.carrier_phase))
                sig += part * _window(tau, s.start_s, s.end_s)
                continue
            if s.system in ("glonass", "g2"):
                from . import glonass as gl
                ms = np.floor_divide(code_idx, gl.CODE_LEN) + self.frame_lead[i]
                env = code[code_idx % gl.CODE_LEN] * bits[np.floor_divide(ms, 10) % len(bits)]
                cycles = np.mod(self._carrier_cycles(i, tau), 1.0)
                part = a * env * np.exp(1j * (2 * np.pi * cycles + s.carrier_phase))
                sig += part * _window(tau, s.start_s, s.end_s)
                continue
            if s.system in ("b1i", "b3i", "b2i"):
                from . import b1i, b3i
                b1 = b3i if s.system == "b3i" else b1i
                ms = np.floor_divide(code_idx, b1.CODE_LEN) + self.frame_lead[i]
                if b1.is_geo(s.prn):                     # D2: 2-ms bits, no NH code
                    env = code[code_idx % b1.CODE_LEN] * bits[np.floor_divide(ms, 2) % len(bits)]
                else:
                    env = code[code_idx % b1.CODE_LEN] * b1.NH_SIGN[ms % 20] * \
                        bits[np.floor_divide(ms, 20) % len(bits)]
                cycles = np.mod(self._carrier_cycles(i, tau), 1.0)
                part = a * env * np.exp(1j * (2 * np.pi * cycles + s.carrier_phase))
                sig += part * _window(tau, s.start_s, s.end_s)
                continue
            if s.system == "galileo":
                from . import galileo as gal
                period = np.floor_divide(code_idx, gal.CODE_LEN)
                e_b = code[0][code_idx % gal.CODE_LEN] * bits[period % len(bits)]
                e_c = code[1][code_idx % gal.CODE_LEN] * gal.SECONDARY_E1C[period % 25]
                env = (e_b - e_c) * gal.subcarrier(chips) / np.sqrt(2)
                cycles = np.mod(self._carrier_cycles(i, tau), 1.0)
                part = a * env * np.exp(1j * (2 * np.pi * cycles + s.carrier_phase))
                sig += part * _window(tau, s.start_s, s.end_s)
                continue
            c = code[code_idx % CODE_LEN]
            # navigation bit: changes only at code period boundaries
            period = np.floor_divide(code_idx, CODE_LEN) + s.bit_offset_ms
            bit_idx = np.floor_divide(period, CODES_PER_BIT)
            d = bits[bit_idx % len(bits)]
            # carrier: baseband phase = Doppler phase − crystal offset (in cycles, modulo 1)
            cycles = np.mod(self._carrier_cycles(i, tau), 1.0)
            part = a * c * d * np.exp(1j * (2 * np.pi * cycles + s.carrier_phase))
            sig += part * _window(tau, s.start_s, s.end_s)
        for jm in sz.jammers:
            on = _window(tau, jm.start_s, jm.end_s)
            if not np.any(on):
                continue
            amp = 10 ** (jm.js_db / 20)
            if jm.kind == "cw":
                sig += on * amp * np.exp(2j * np.pi * np.mod(jm.frequency * tau, 1.0))
            elif jm.kind == "noise":
                w = self.rng_jam.standard_normal((n, 2))
                sig += on * amp * (w[:, 0] + 1j * w[:, 1]) / np.sqrt(2)
            else:
                raise ValueError(f"unknown jammer kind {jm.kind!r} (cw or noise)")
        # draw I and Q interleaved: result independent of the block size
        w = self.rng.standard_normal((n, 2))
        noise = (w[:, 0] + 1j * w[:, 1]) / np.sqrt(2)
        out = (sig + noise) * self.scale + sz.dc
        return out.astype(np.complex64)


def _window(tau: np.ndarray, start: float, end: Optional[float]):
    """1 within [start, end), otherwise 0 (as float array)."""
    on = tau >= start
    if end is not None:
        on &= tau < end
    return on.astype(np.float64)


def generate(sz: Scenario, n: int, start: int = 0) -> np.ndarray:
    """Produces n samples (complex64, LSB scale, not quantised)."""
    return Generator(sz, start + n).block(start, n)


def quantize_int8(iq: np.ndarray) -> np.ndarray:
    """Rounds to int8 like the HackRF (range −128 … 127), returns complex64."""
    i = np.clip(np.round(iq.real), -128, 127)
    q = np.clip(np.round(iq.imag), -128, 127)
    return (i + 1j * q).astype(np.complex64)


def generate_file(path: str, sz: Scenario, duration: float, fmt: str = "int8",
                  block: int = 1 << 20, meta: bool = True) -> int:
    """Writes a synthetic recording to a file block by block.

    For formats other than float32 the level is scaled to LSB of the target
    format. Returns the number of samples written. Optionally a JSON file
    with all scenario parameters is written next to it (expected values for
    tests).
    """
    f = get_format(fmt)
    n_total = int(round(duration * sz.fs))
    gen = Generator(sz, n_total)
    factor = f.full_scale / 128.0
    pos = 0
    while pos < n_total:
        n = min(block, n_total - pos)
        write_iq(path, gen.block(pos, n) * factor, fmt, append=pos > 0)
        pos += n
    if meta:
        with open(path + ".json", "w", encoding="utf-8") as fh:
            json.dump(scenario_as_dict(sz, duration, fmt), fh, indent=2, ensure_ascii=False)
    return n_total


def scenario_as_dict(sz: Scenario, duration: float, fmt: str) -> dict:
    sats = []
    for s in sz.sats:
        d = asdict(s)
        d["nav_bits"] = None if s.nav_bits is None else [int(b) for b in s.nav_bits]
        d["measured_doppler"] = sz.measured_doppler(s)
        sats.append(d)
    return {
        "note": "Synthetic GNSS recording from gnsslab – for analysis only, never transmit.",
        "fs": sz.fs, "fc": sz.fc, "duration_s": duration, "format": fmt, "ppm": sz.ppm,
        "offset_hz": sz.offset_hz(), "level_dbfs": sz.level_dbfs,
        "dc": [sz.dc.real, sz.dc.imag], "seed": sz.seed, "satellites": sats,
        "jammers": [asdict(jm) for jm in sz.jammers],
    }


def random_scenario(count: int = 8, fs: float = 4e6, ppm: float = 0.0,
                    cn0_range=(38.0, 50.0), seed: Optional[int] = None,
                    level_dbfs: float = -31.5, nav_tow_s: Optional[float] = None,
                    nav_week: int = 2448) -> Scenario:
    """Random, realistic satellite constellation (Doppler ±4.5 kHz).

    nav_tow_s: transmit time for real navigation messages (common to all
    satellites); None = random bits.
    """
    rng = np.random.default_rng(seed)
    prns = sorted(rng.choice(np.arange(1, 33), count, replace=False).tolist())
    sats = [SatSignal(prn=int(p),
                      doppler=float(rng.uniform(-4500, 4500)),
                      code_phase=float(rng.uniform(0, CODE_LEN)),
                      cn0=float(rng.uniform(*cn0_range)),
                      carrier_phase=float(rng.uniform(0, 2 * np.pi)),
                      bit_offset_ms=int(rng.integers(0, CODES_PER_BIT)),
                      nav_tow_s=nav_tow_s, nav_week=nav_week)
            for p in prns]
    return Scenario(fs=fs, ppm=ppm, level_dbfs=level_dbfs, seed=seed, sats=sats)


def random_beidou(count: int, cn0_range=(36.0, 44.0), seed: Optional[int] = None) -> list:
    """Random BeiDou-3 B1C satellites (stage 7) to add to a scenario."""
    from .beidou import CODE_LEN as BDS_LEN, PRNS as BDS_PRNS
    rng = np.random.default_rng(None if seed is None else seed + 7013)
    prns = sorted(rng.choice(np.array(BDS_PRNS), count, replace=False).tolist())
    return [SatSignal(prn=int(p), system="beidou",
                      doppler=float(rng.uniform(-4000, 4000)),
                      code_phase=float(rng.uniform(0, BDS_LEN)),
                      cn0=float(rng.uniform(*cn0_range)),
                      carrier_phase=float(rng.uniform(0, 2 * np.pi)))
            for p in prns]


def random_galileo(count: int, cn0_range=(36.0, 46.0), seed: Optional[int] = None) -> list:
    """Random Galileo E1 satellites (stage 6B) to add to a scenario."""
    from .galileo import CODE_LEN as GAL_LEN, PRNS as GAL_PRNS
    rng = np.random.default_rng(None if seed is None else seed + 6007)
    prns = sorted(rng.choice(np.array(GAL_PRNS), count, replace=False).tolist())
    return [SatSignal(prn=int(p), system="galileo",
                      doppler=float(rng.uniform(-4000, 4000)),
                      code_phase=float(rng.uniform(0, GAL_LEN)),
                      cn0=float(rng.uniform(*cn0_range)),
                      carrier_phase=float(rng.uniform(0, 2 * np.pi)))
            for p in prns]
