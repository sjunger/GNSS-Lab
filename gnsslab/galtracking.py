"""Stage 6B, step 2 – tracking of Galileo E1.

The structure follows the GPS tracking (stage 2), with three differences
that come from the signal:

Pilot instead of Costas
-----------------------
E1-C carries no data, only the known 25-chip secondary code (one chip per
4 ms code period). Once its position is known, it can be removed. The
remaining pilot signal has a constant phase, so the PLL can use the
four-quadrant discriminator atan2(Q, I): no 180° ambiguity, pull-in range
±180° instead of ±90°, and coherent integration over several code periods
(default 5 = 20 ms) without waiting for symbol boundaries.

Synchronisation to the secondary code (instead of the bit sync of GPS):
after the FLL has settled, each of the 25 possible alignments is tried:
remove the secondary code, sum 5 periods (20 ms) coherently, add the powers.
Only the true alignment adds the periods in phase; it stands out after a
few hundred milliseconds.

BOC-aware code loop
-------------------
The BOC(1,1) correlation function is R(τ) = 1 − 3|τ| near the peak, zero at
±⅓ chip and negative beyond. Early and late therefore sit only ±0.1 chip
from the prompt (spacing 0.2 chip instead of 1 chip). With a wide spacing
the DLL would see the side lobes and could lock 0.5 chip off. The
discriminator (|E| − |L|)/(|E| + |L|) gives the code error
τ = D · (2 − 3d)/6 for spacing d.

FLL
---
During pull-in the FLL compares the phase from one 4 ms period to the next,
for pilot and data together. Both may flip sign between periods (secondary
code chip, data symbol), so the products are squared first: the signs drop
out, the range is ±62.5 Hz, enough for the acquisition's ±30 Hz. (Each
period is also correlated in two halves, which would give ±250 Hz, but at
2 ms per half the estimate is too noisy for weak signals.) In PLL mode the
frequency assist comes from consecutive 20 ms pilot sums.

Data
----
The data prompt (E1-B) is correlated in every period with the same NCOs.
With the PLL locked to the pilot, its real part carries the I/NAV symbols:
symbol = −sign(I_data) (the pilot enters the signal with a minus sign).
The symbols are decoded in step 3.

Stored per code period (4 ms): the GPS fields from the pilot
(prompt with the secondary code removed once it is known) plus "id"/"qd"
(data prompt). "cn0" is the total C/N0 of data + pilot (pilot + 3 dB).
"""

from __future__ import annotations

import numpy as np

from . import galileo as gal
from .constants import F_CHIP, F_L1
from .tracking import (FIELDS, MODE_FLL, MODE_PLL, ChannelTracker, DataLost, _cn0_moments,
                       CodeReplica, carrier)

GAL_FIELDS = FIELDS + ("id", "qd")


def secondary_alignment(prompts: np.ndarray, k_first: int, group: int = 5) -> np.ndarray:
    """Score of the 25 secondary code alignments.

    prompts[j]: pilot prompt of code period k = k_first + j. Alignment a means:
    period k carries secondary chip (k − a) mod 25. For each alignment the
    secondary code is removed, `group` periods (20 ms) are summed coherently
    and the powers of these sums are added. Only the true alignment makes the
    periods add up in phase. 20 ms are short enough for the residual
    frequency error of the FLL (a few Hz).
    """
    cs = gal.SECONDARY_E1C
    n = prompts.size // group * group
    k = k_first + np.arange(n)
    idx = (k[None, :] - np.arange(25)[:, None]) % 25            # [25, n]
    wiped = prompts[None, :n] * cs[idx]
    sums = wiped.reshape(25, -1, group).sum(axis=2)
    return (np.abs(sums) ** 2).sum(axis=1)


def _half_chip_replica(prn: int, component: str, margin: int, code_fn=gal.e1_code) -> np.ndarray:
    """Code × BOC subcarrier on a half-chip grid, with margin at both ends."""
    c = code_fn(prn, component)
    r = np.repeat(c, 2) * np.tile(np.array([1.0, -1.0], dtype=np.float32), c.size)
    n = r.size
    return r[np.arange(-margin, n + margin) % n].astype(np.float32)


class GalileoTracker(ChannelTracker):
    """Galileo E1 channel: pilot PLL + BOC DLL, data prompt alongside."""

    FIELDS = GAL_FIELDS
    SYSTEM = "galileo"
    SYNC_PERIOD = 25

    # defaults that differ from GPS (TrackParams stays shared)
    SPACING = 0.2           # early–late spacing [chips]
    COH_PERIODS = 5         # coherent pilot integration in PLL mode [periods] (20 ms)
    SYNC_MIN = 75           # periods of statistics before deciding (300 ms)
    SYNC_MAX = 750          # give up after this (3 s)
    SYNC_RATIO = 1.5        # best alignment ≥ this × second best
    pull_in_halves = False  # half-period FLL (±250 Hz) during settling – noisy, off
    PERIOD_S = gal.PERIOD_S
    PILOT, DATA = "C", "B"  # code components
    PILOT_SHARE = 0.5       # pilot power / total power (C/N0 of the whole signal)

    def _code(self, prn: int, component: str) -> np.ndarray:
        return gal.e1_code(prn, component)

    def _secondary(self) -> np.ndarray:
        return gal.SECONDARY_E1C

    def _sync(self, diffs: np.ndarray, k_first: int):
        """Secondary code alignment from the pilot prompts, or None (not yet sure)."""
        score = secondary_alignment(diffs, k_first)
        order = np.argsort(score)[::-1]
        if score[order[0]] >= self.SYNC_RATIO * score[order[1]]:
            return int(order[0])
        return None

    def _loop(self, source):  # noqa: C901
        par, start = self.par, self.start
        fs = par.fs
        end = yield
        margin = 8                                   # half chips
        rep_c = _half_chip_replica(start.prn, self.PILOT, margin, self._code)
        rep_b = _half_chip_replica(start.prn, self.DATA, margin, self._code)
        L = rep_c.size // 2 - margin
        d = self.SPACING
        half = d / 2
        dll_gain = (2 - 3 * d) / 6
        out = self.data
        cs = self._secondary()
        n_sec = cs.size
        T1 = self.PERIOD_S
        per_ms = int(round(T1 * 1000))

        f_carrier = start.doppler
        vel = start.doppler
        f_code = F_CHIP * (1 + f_carrier / F_L1)
        pos = int(np.ceil(start.code_start_sample))
        rem_code = (pos - start.code_start_sample) * f_code / fs
        rem_carrier = 0.0
        carrier_acc = 0.0
        rep_c, rep_b = rep_c.astype(np.complex64), rep_b.astype(np.complex64)

        def make(ph):                                # early, prompt, late, data prompt
            hp = 2 * ph + margin                     # half chips incl. margin
            ip_ = hp.astype(np.int64)
            return [rep_c[(hp + 2 * half).astype(np.int64)], rep_c[ip_],
                    rep_c[(hp - 2 * half).astype(np.int64)], rep_b[ip_]]
        replica = CodeReplica(L, make)
        acc_off = 0.0                                # replica ahead of the code NCO [chips]
        a2 = np.sqrt(2.0)
        w0p = par.bn_pll / 0.53

        mode = MODE_FLL
        diffs = []                                   # pilot prompts for the sync
        k_diff0 = None
        align = None
        coh = self.COH_PERIODS
        acc_e = acc_p = acc_l = 0j
        acc_f = 0j                                   # Σ second half · conj(first half)
        acc_prev = None                              # last coherent pilot sum
        prev_pc = prev_pd = None                     # last pilot / data prompt (FLL)
        n_acc = 0
        t_start = start.code_start_sample / fs
        weak_ms = 0
        k = 0

        while True:
            step = f_code / fs
            blk = int(np.ceil((L - rem_code) / step))
            while pos + blk > end:
                end = yield
                if end is None:
                    return
            try:
                x = source.get(pos, blk)
            except DataLost:
                self.status = "lost (data skipped – computer too slow?)"
                return
            if k - self.k0 >= self.cap:
                self._make_room()
            i = k - self.k0
            bb = x * carrier(rem_carrier, f_carrier / fs, blk)
            (c_e, c_p, c_l, c_d), code_off = replica.get(rem_code, step, blk)
            m = blk // 2
            p1 = complex(np.dot(bb[:m], c_p[:m]))
            p2 = complex(np.dot(bb[m:], c_p[m:blk]))
            p = p1 + p2
            e = complex(np.dot(bb, c_e[:blk]))
            l_ = complex(np.dot(bb, c_l[:blk]))
            pd = complex(np.dot(bb, c_d[:blk]))
            # half-period frequency measurement (same symbol, same secondary chip)
            hf = p2 * p1.conjugate()

            # remove the secondary code once its position is known
            sgn = 1.0
            if align is not None:
                sgn = float(cs[(k - align) % n_sec])
            t_ms = out["sample"][i] = pos - rem_code / step
            t_run = t_ms / fs - t_start
            out["ie"][i], out["qe"][i] = sgn * e.real, sgn * e.imag
            out["ip"][i], out["qp"][i] = sgn * p.real, sgn * p.imag
            out["il"][i], out["ql"][i] = sgn * l_.real, sgn * l_.imag
            out["id"][i], out["qd"][i] = pd.real, pd.imag
            out["f_carrier"][i] = f_carrier
            out["f_code"][i] = f_code
            out["carrier_phase"][i] = carrier_acc + rem_carrier
            out["mode"][i] = mode

            Tb = blk / fs
            dphi = f_carrier * Tb
            carrier_acc += np.floor(rem_carrier + dphi)
            rem_carrier = (rem_carrier + dphi) % 1.0
            rem_code = rem_code + blk * step - L
            pos += blk

            if mode == MODE_FLL:
                # period-to-period phase step of pilot and data, squared so that the
                # unknown signs (secondary chip, data symbol) drop out: unambiguous
                # over ±1/(4T) = ±62.5 Hz, much less noisy than half periods
                e_fll = 0.0
                if prev_pd is not None:
                    z = (p * prev_pc.conjugate()) ** 2 + (pd * prev_pd.conjugate()) ** 2
                    if z != 0:
                        e_fll = float(np.angle(z)) / (2 * 2 * np.pi * Tb)
                    if self.pull_in_halves and t_run < par.settle_time and hf != 0:
                        e_fll = float(np.angle(hf)) / (2 * np.pi * Tb / 2)
                prev_pc, prev_pd = p, pd
                ae, al = abs(e), abs(l_)
                e_dll = (ae - al) / (ae + al) * dll_gain if ae + al else 0.0
                e_dll += code_off
                bn_fll = par.bn_fll_start if t_run < par.settle_time else par.bn_fll_bitsync
                vel += Tb * (bn_fll / 0.25) * e_fll
                f_carrier = vel
                f_code = F_CHIP * (1 + vel / F_L1) + 4 * par.bn_dll_start * e_dll
                out["e_fll"][i], out["e_dll"][i] = e_fll, e_dll
                if t_run >= par.settle_time:
                    if k_diff0 is None:
                        k_diff0 = k
                    diffs.append(p)
                if len(diffs) >= self.SYNC_MIN and len(diffs) % 25 == 0:
                    a_ = self._sync(np.array(diffs), k_diff0)
                    if a_ is not None:
                        align = a_
                        self.bit_boundary = align % n_sec
                        mode = MODE_PLL
                        self.pll_from = t_run
                        acc_e = acc_p = acc_l = acc_f = 0j
                        n_acc = 0
                    elif len(diffs) >= self.SYNC_MAX:
                        self.status = (f"lost after {t_run:.1f} s "
                                       "(no secondary code sync – no signal?)")
                        self.k = k + 1
                        return
            else:
                acc_e += sgn * e
                acc_p += sgn * p
                acc_l += sgn * l_
                acc_f += hf
                acc_off += code_off
                n_acc += 1
                if n_acc == coh:
                    T = coh * T1
                    e_pll = float(np.angle(acc_p)) / (2 * np.pi)        # four quadrants
                    # FLL assist from consecutive coherent blocks (pilot: no data, so
                    # unambiguous over ±1/(2T) = ±25 Hz – far less noisy than half periods)
                    e_fll = 0.0
                    if acc_prev is not None and acc_p and acc_prev:
                        e_fll = float(np.angle(acc_p * acc_prev.conjugate())) / (2 * np.pi * T)
                    acc_prev = acc_p
                    ae, al = abs(acc_e), abs(acc_l)
                    e_dll = (ae - al) / (ae + al) * dll_gain if ae + al else 0.0
                    e_dll += acc_off / coh
                    vel += T * (w0p * w0p * e_pll + (par.bn_fll / 0.25) * e_fll)
                    f_carrier = vel + a2 * w0p * e_pll
                    f_code = F_CHIP * (1 + vel / F_L1) + 4 * par.bn_dll * e_dll
                    sl = slice(i + 1 - coh, i + 1)
                    out["e_pll"][sl], out["e_fll"][sl], out["e_dll"][sl] = e_pll, e_fll, e_dll
                    acc_e = acc_p = acc_l = acc_f = 0j
                    acc_off = 0.0
                    n_acc = 0

            # lock indicator over coherent pilot sums, C/N0 from the pilot (+3 dB)
            lw = max(coh, par.lock_window_ms // per_ms // coh * coh)
            if (k + 1) % lw == 0 and mode == MODE_PLL and i + 1 >= lw \
                    and out["mode"][i + 1 - lw] == MODE_PLL:
                seg_i = out["ip"][i + 1 - lw:i + 1].reshape(-1, coh).sum(axis=1)
                seg_q = out["qp"][i + 1 - lw:i + 1].reshape(-1, coh).sum(axis=1)
                a, b = np.abs(seg_i).sum(), np.abs(seg_q).sum()
                q = a * a + b * b                      # 0 while samples are missing: no value
                out["lock"][i + 1 - lw:i + 1] = (a * a - b * b) / q if q else np.nan
            cw = max(25, par.cn0_window_ms // 2)          # 100 periods = 400 ms at 200 ms
            if (k + 1) % cw == 0 and i + 1 >= cw:
                seg = out["ip"][i + 1 - cw:i + 1] + 1j * out["qp"][i + 1 - cw:i + 1]
                cn0 = _cn0_moments(seg, T1) - 10 * np.log10(self.PILOT_SHARE)
                out["cn0"][i + 1 - cw:i + 1] = cn0
                lock_now = out["lock"][i]
                weak = (not np.isfinite(cn0) or cn0 < par.loss_cn0 or
                        (mode == MODE_PLL and np.isfinite(lock_now)
                         and lock_now < par.loss_lock))
                ms = cw * per_ms
                weak_ms = weak_ms + ms if weak else max(0, weak_ms - 2 * ms)
                if weak_ms >= par.loss_duration * 1000 and t_run > par.settle_time:
                    self.status = f"lost after {t_run:.1f} s"
                    self.k = k + 1
                    return
            k += 1
            self.k = k


def symbols(track) -> np.ndarray:
    """E1-B symbols (±1) per code period in PLL mode (NaN elsewhere)."""
    s = -np.sign(track.data["id"]).astype(np.float32)
    s[track.data["mode"] != MODE_PLL] = np.nan
    return s
