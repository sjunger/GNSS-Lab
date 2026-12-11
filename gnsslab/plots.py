"""Visualisations (matplotlib is optional and only loaded when needed)."""

from __future__ import annotations

import sys
from typing import Optional

import numpy as np

from .constants import F_CHIP


def _plt(show: bool):
    try:
        import matplotlib
        if not show:
            matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        sys.exit("matplotlib missing: pip install matplotlib")
    return plt


def _output(plt, fig, path: Optional[str], show: bool):
    if path:
        fig.savefig(path, dpi=120)
        print(f"Plot saved: {path}")
    if show:
        plt.show()
    plt.close(fig)


def acquisition(res, surface_prn: int, path: Optional[str] = None, show: bool = True):
    """Overview: bar per PRN, correlation surface, cuts through the peak."""
    plt = _plt(show)
    p = res.params
    fig, ax = plt.subplots(2, 2, figsize=(14, 9))

    # 1) bar chart of all PRNs
    chans = sorted(res.channels, key=lambda k: k.prn)
    colors = ["tab:green" if k.ok else ("tab:orange" if k.detected else "tab:gray") for k in chans]
    ax[0, 0].bar([k.prn for k in chans], [k.significance for k in chans], color=colors)
    ax[0, 0].axhline(p.z_threshold, color="tab:red", ls="--",
                     label=f"threshold {p.z_threshold:g} σ")
    ax[0, 0].set_xticks(range(1, 33))
    ax[0, 0].tick_params(axis="x", labelsize=7)
    ax[0, 0].set_xlabel("PRN")
    ax[0, 0].set_ylabel("significance [σ above noise]")
    title = f"Acquisition – {len(res.found())} satellites found"
    if res.offset_hz is not None:
        title += f", offset {res.offset_hz:+.0f} Hz ({res.offset_ppm:+.2f} ppm)"
    ax[0, 0].set_title(title)
    ax[0, 0].legend()

    # 2) correlation surface Doppler × code phase
    s = res.surfaces.get(surface_prn)
    k = res.channel(surface_prn)
    if s is not None:
        n = s.shape[1]
        chips = np.arange(n) * F_CHIP / p.fs
        d = res.dopplers if s.shape[0] == len(res.dopplers) else p.dopplers()
        # For display, compress the code phase by maximum to ~512 columns,
        # otherwise the peak, only a few samples wide, is invisible.
        g = max(1, n // 512)
        m = (n // g) * g
        s_small = s[:, :m].reshape(s.shape[0], -1, g).max(axis=2)
        im = ax[0, 1].imshow(10 * np.log10(s_small / np.mean(s)), aspect="auto", origin="lower",
                             cmap="viridis", vmin=0,
                             extent=[chips[0], chips[m - 1], d[0] / 1000, d[-1] / 1000])
        ax[0, 1].set_xlabel("code phase [chips]")
        ax[0, 1].set_ylabel("Doppler [kHz]")
        ax[0, 1].set_title(f"Correlation surface PRN {surface_prn} [dB above mean]")
        fig.colorbar(im, ax=ax[0, 1])

        # 3) cut along the code phase at the best Doppler
        di = int(np.argmin(np.abs(d - k.doppler)))
        ax[1, 0].plot(chips, s[di] / np.mean(s), lw=0.7)
        ax[1, 0].set_xlabel("code phase [chips]")
        ax[1, 0].set_ylabel("correlation / mean")
        ax[1, 0].set_title(f"PRN {surface_prn}: cut at {d[di]:+.0f} Hz, "
                           f"peak at {k.code_phase_chips:.1f} chips")
    # 4) Doppler profile
    prof = res.doppler_profile.get(surface_prn)
    if prof is not None:
        d = res.dopplers if len(prof) == len(res.dopplers) else p.dopplers()
        ax[1, 1].plot(d / 1000, prof / np.median(prof), marker=".", lw=0.8)
        ax[1, 1].axvline(k.doppler / 1000, color="tab:red", ls=":")
        if res.offset_hz is not None:
            ax[1, 1].axvline(res.offset_hz / 1000, color="tab:gray", ls="--",
                             label="estimated crystal offset")
            ax[1, 1].legend()
        ax[1, 1].set_xlabel("Doppler [kHz]")
        ax[1, 1].set_ylabel("peak per Doppler / median")
        ax[1, 1].set_title(f"PRN {surface_prn}: Doppler profile, peak at {k.doppler:+.0f} Hz")
    fig.tight_layout()
    _output(plt, fig, path, show)


def info(freq, psd, level_t, level_db, fs: float, path: Optional[str] = None,
         show: bool = True):
    """Spectrum and level over time of a recording."""
    plt = _plt(show)
    fig, ax = plt.subplots(1, 2, figsize=(14, 5))
    ax[0].plot(freq / 1e6, psd, lw=0.7)
    ax[0].set_xlabel("frequency relative to centre [MHz]")
    ax[0].set_ylabel("power density [dB, relative]")
    ax[0].set_title("Spectrum (averaged)")
    ax[0].grid(alpha=0.3)
    ax[1].plot(level_t, level_db, marker=".", lw=0.8)
    ax[1].set_xlabel("time [s]")
    ax[1].set_ylabel("level [dBFS]")
    ax[1].set_title("Level over time")
    ax[1].grid(alpha=0.3)
    fig.tight_layout()
    _output(plt, fig, path, show)


def tracking_overview(tracks, path: Optional[str] = None, show: bool = True):
    """All channels: prompt I (navigation bits), C/N0, Doppler, lock indicator."""
    plt = _plt(show)
    fig, ax = plt.subplots(2, 2, figsize=(14, 9), sharex=True)
    for i, tr in enumerate(tracks):
        if len(tr) == 0:
            continue
        t = tr.t
        d = tr.data
        # prompt I, normalised and stacked with an offset
        ip = d["ip"]
        norm = np.percentile(np.abs(ip), 90) or 1.0
        ax[0, 0].plot(t, ip / norm / 2.5 + i, lw=0.4)
        ax[0, 1].plot(t, d["cn0"], lw=1, label=f"{tr.name}")
        f = d["f_carrier"]
        ax[1, 0].plot(t, f - np.median(f), lw=1, label=f"{tr.name} ({np.median(f):+.0f} Hz)")
        ax[1, 1].plot(t, d["lock"], lw=1, label=f"{tr.name}")
    ax[0, 0].set_yticks(range(len(tracks)))
    ax[0, 0].set_yticklabels([f"{tr.name}" for tr in tracks])
    ax[0, 0].set_title("Prompt I (GPS: sign = navigation bits; Galileo: pilot)")
    ax[0, 1].set_ylabel("C/N0 [dB-Hz]")
    ax[0, 1].set_title("Signal strength")
    ax[0, 1].legend(fontsize=8)
    ax[1, 0].set_ylabel("deviation [Hz]")
    ax[1, 0].set_xlabel("time [s]")
    ax[1, 0].set_title("Doppler relative to the mean (legend)")
    ax[1, 0].set_ylim(-30, 30)
    ax[1, 0].legend(fontsize=8)
    ax[1, 1].set_ylabel("cos(2Δφ)")
    ax[1, 1].set_xlabel("time [s]")
    ax[1, 1].set_ylim(-0.2, 1.05)
    ax[1, 1].set_title("PLL lock indicator (1 = locked)")
    for a in ax.flat:
        a.grid(alpha=0.3)
    fig.tight_layout()
    _output(plt, fig, path, show)


def tracking_channel(tr, path: Optional[str] = None, show: bool = True):
    """Detailed view of one channel."""
    plt = _plt(show)
    d = tr.data
    t = tr.t
    fig, ax = plt.subplots(3, 2, figsize=(14, 11))
    pll = d["mode"] == 1
    # 1) I/Q constellation (PLL mode, 1 ms)
    ax[0, 0].plot(d["ip"][~pll], d["qp"][~pll], ".", ms=1, alpha=0.3, color="tab:gray",
                  label="FLL phase")
    ax[0, 0].plot(d["ip"][pll], d["qp"][pll], ".", ms=1, alpha=0.4, label="PLL mode")
    ax[0, 0].set_aspect("equal", "datalim")
    ax[0, 0].set_xlabel("I")
    ax[0, 0].set_ylabel("Q")
    ax[0, 0].set_title(f"{tr.name}: prompt I/Q (locked: on the I axis)")
    ax[0, 0].legend(fontsize=8, markerscale=8)
    # 2) prompt I and Q over time
    ax[0, 1].plot(t, d["ip"], lw=0.4, label="I")
    ax[0, 1].plot(t, d["qp"], lw=0.4, label="Q", alpha=0.7)
    ax[0, 1].set_title("Prompt I/Q over time")
    ax[0, 1].legend(fontsize=8)

    # 3) early/prompt/late magnitudes (moving average)
    def smooth(x, n=50):
        return np.convolve(x, np.ones(n) / n, mode="same")
    for key_i, key_q, name in (("ie", "qe", "Early"), ("ip", "qp", "Prompt"), ("il", "ql", "Late")):
        ax[1, 0].plot(t, smooth(np.hypot(d[key_i], d[key_q])), lw=1, label=name)
    ax[1, 0].set_title("Correlator magnitudes |E|, |P|, |L| (50 ms average)")
    ax[1, 0].legend(fontsize=8)
    # 4) Doppler
    ax[1, 1].plot(t, d["f_carrier"], lw=1)
    ax[1, 1].set_title("Carrier frequency [Hz]")
    # 5) discriminators
    ax[2, 0].plot(t, d["e_dll"], lw=0.6, label="DLL [chips]")
    ax[2, 0].plot(t, d["e_pll"], lw=0.6, label="PLL [cycles]", alpha=0.8)
    ax[2, 0].set_ylim(-0.3, 0.3)
    ax[2, 0].set_title("Discriminators")
    ax[2, 0].legend(fontsize=8)
    ax[2, 0].set_xlabel("time [s]")
    # 6) C/N0 and lock
    ax[2, 1].plot(t, d["cn0"], lw=1, label="C/N0 [dB-Hz]")
    ax2 = ax[2, 1].twinx()
    ax2.plot(t, d["lock"], lw=1, color="tab:orange", label="Lock")
    ax2.set_ylim(-0.2, 1.05)
    ax[2, 1].set_title("C/N0 (blue) and PLL lock (orange)")
    ax[2, 1].set_xlabel("time [s]")
    for a in ax.flat:
        a.grid(alpha=0.3)
    fig.tight_layout()
    _output(plt, fig, path, show)


SUBFRAME_COLORS = {1: "#4c9be8", 2: "#59c07a", 3: "#e8b04c", 4: "#b07ad8", 5: "#9aa4ad"}


def navigation(channels, fs: float, path: Optional[str] = None, show: bool = True):
    """Bit stream per channel with detected subframes and parity errors."""
    plt = _plt(show)
    from .navigation import BITS_PER_WORD
    fig, ax = plt.subplots(figsize=(14, 1.6 + 1.2 * max(1, len(channels))))
    for i, k in enumerate(channels):
        st = k.stream
        if len(st) == 0:
            continue
        t = st.sample / fs
        norm = np.percentile(np.abs(st.soft), 90) or 1.0
        y = np.clip(st.soft / norm, -1.5, 1.5) * 0.3 + i
        for sf in k.subframes:
            end = min(sf.bit + BITS_PER_WORD * len(sf.parity), len(st)) - 1
            ax.fill_between([t[sf.bit], t[end]], i - 0.45, i + 0.45,
                            color=SUBFRAME_COLORS[sf.id], alpha=0.25, lw=0)
            ax.text(t[sf.bit], i + 0.47, f"SF {sf.id}  TOW {sf.tow_s:.0f}", fontsize=7,
                    va="bottom")
            for w, ok in enumerate(sf.parity):
                if not ok:
                    a = sf.bit + w * BITS_PER_WORD
                    b = min(a + BITS_PER_WORD, len(st)) - 1
                    ax.fill_between([t[a], t[b]], i - 0.45, i + 0.45, color="red", alpha=0.35, lw=0)
        ax.plot(t, y, ".", ms=2, color="black")
    ax.set_yticks(range(len(channels)))
    ax.set_yticklabels([f"PRN {k.prn}" for k in channels])
    ax.set_ylim(-0.7, len(channels) - 0.2)
    ax.set_xlabel("time [s]")
    ax.set_title("Navigation bits (dots) and detected subframes (colour = number, red = parity error)")
    ax.grid(alpha=0.3, axis="x")
    fig.tight_layout()
    _output(plt, fig, path, show)


def position(solutions, summ: dict, fs: float, reference: Optional[str] = None,
             path: Optional[str] = None, show: bool = True):
    """Position cloud, sky view, DOP/satellites and residuals."""
    plt = _plt(show)
    from .position import enu_matrix, lla_to_ecef, maidenhead_square
    fig = plt.figure(figsize=(14, 10))
    mean = np.array(summ["ecef"])
    r = enu_matrix(summ["lat"], summ["lon"])
    enu = np.array([r @ (l.ecef - mean) for l in solutions])
    t = np.array([l.sample / fs for l in solutions])

    ax = fig.add_subplot(2, 2, 1)
    sc = ax.scatter(enu[:, 0], enu[:, 1], c=t, s=12, cmap="viridis")
    fig.colorbar(sc, ax=ax, label="time [s]")
    ax.plot(0, 0, "r+", ms=14, mew=2, label="mean")
    extent = max(30.0, 1.3 * float(np.abs(enu[:, :2]).max()))
    if reference:
        f = maidenhead_square(reference)
        centre = r @ (lla_to_ecef(f["lat"], f["lon"], summ["height"]) - mean)
        d = float(np.hypot(centre[0], centre[1]))
        bearing = np.degrees(np.arctan2(centre[0], centre[1])) % 360
        if d < extent:
            ax.plot(centre[0], centre[1], "kx", ms=10, label=f"centre {reference}")
        else:
            ax.annotate("", xy=(0.9 * extent * centre[0] / d, 0.9 * extent * centre[1] / d),
                        xytext=(0, 0), arrowprops=dict(arrowstyle="->", color="0.4"))
        ax.text(0.02, 0.02, f"centre {reference}: {d:.0f} m at bearing {bearing:.0f}°",
                transform=ax.transAxes, fontsize=8, color="0.3")
    ax.set_xlim(-extent, extent)
    ax.set_ylim(-extent, extent)
    ax.set_aspect("equal")
    ax.set_xlabel("east [m]")
    ax.set_ylabel("north [m]")
    ax.set_title(f"Positions per epoch – mean {summ['lat']:.5f}° {summ['lon']:.5f}° "
                 f"({summ['locator']})", fontsize=10)
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    ax = fig.add_subplot(2, 2, 2, projection="polar")
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    middle = solutions[len(solutions) // 2]
    for p, (az, el) in middle.az_el.items():
        color = "tab:blue" if p in middle.sats else "tab:red"
        ax.plot(np.radians(az), 90 - el, "o", ms=12, color=color)
        ax.annotate(str(p), (np.radians(az), 90 - el), color="white", ha="center", va="center",
                    fontsize=8, weight="bold")
    ax.set_rlim(0, 90)
    ax.set_rticks([0, 30, 60, 90])
    ax.set_yticklabels(["90°", "60°", "30°", "0°"])
    ax.set_title("Sky view (centre = zenith, red = rejected)", fontsize=10)

    ax = fig.add_subplot(2, 2, 3)
    for k in ("pdop", "hdop", "vdop"):
        ax.plot(t, [l.dop[k] for l in solutions], label=k.upper())
    ax2 = ax.twinx()
    ax2.step(t, [len(l.sats) for l in solutions], "k:", where="mid", label="satellites")
    ax2.set_ylabel("satellites")
    ax2.set_ylim(0, max(len(l.sats) for l in solutions) + 2)
    ax.set_xlabel("time [s]")
    ax.set_title("Geometry (DOP) and number of satellites", fontsize=10)
    ax.legend(fontsize=8, loc="upper left")
    ax.grid(alpha=0.3)

    ax = fig.add_subplot(2, 2, 4)
    prns = sorted({p for l in solutions for p in l.residuals})
    for p in prns:
        tt = [l.sample / fs for l in solutions if p in l.residuals]
        ax.plot(tt, [l.residuals[p] for l in solutions if p in l.residuals], ".-", ms=3, lw=0.8,
                label=f"PRN {p}")
    ax.set_xlabel("time [s]")
    ax.set_ylabel("m")
    ax.set_title("Residuals (measured − computed)", fontsize=10)
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    _output(plt, fig, path, show)


def guard(g, path: Optional[str] = None, show: bool = True):
    """History of the guard: level, new spectral lines, mean C/N0, distance to the reference."""
    plt = _plt(show)
    v = g.history
    fig, ax = plt.subplots(4, 1, figsize=(10, 9), sharex=True)
    t = np.array(v["t"])
    ax[0].plot(t, v["level"], color="tab:blue")
    if g.level_ref is not None:
        for d, color in zip(g.par.level_db, ("orange", "red")):
            ax[0].axhline(g.level_ref + d, color=color, ls="--", lw=0.8)
    ax[0].set_ylabel("level [dBFS]")
    ax[1].plot(t, v["line"], color="tab:purple")
    for d, color in zip(g.par.line_db, ("orange", "red")):
        ax[1].axhline(d, color=color, ls="--", lw=0.8)
    ax[1].set_ylabel("new line [dB]")
    if v["cn0"]:
        c = np.array(v["cn0"])
        ax[2].plot(c[:, 0], c[:, 1], color="tab:green")
    ax[2].set_ylabel("mean C/N0 [dB-Hz]")
    if v["distance"]:
        a = np.array(v["distance"])
        ax[3].plot(a[:, 0], a[:, 1], ".", ms=3, color="tab:red")
        for d, color in zip(g.par.reference_km, ("orange", "red")):
            ax[3].axhline(d, color=color, ls="--", lw=0.8)
        ax[3].set_yscale("log")
    ax[3].set_ylabel("distance to reference [km]")
    ax[3].set_xlabel("signal time [s]")
    for line in g.events:
        try:
            ts = float(line.split(" s ")[0])
        except ValueError:
            continue
        color = "red" if "alarm:" in line else "orange" if "suspicious:" in line else "grey"
        for a_ in ax:
            a_.axvline(ts, color=color, lw=1.0, alpha=0.8, zorder=0)
    for a_ in ax:
        a_.grid(alpha=0.3)
    tl = g.traffic_light()
    fig.suptitle(f"Guard: {tl['text']}\n"
                 "vertical lines: events (red = alarm, orange = suspicious)")
    fig.tight_layout()
    _output(plt, fig, path, show)


def ionosphere(cmc: dict, s4: dict, path: Optional[str] = None, show: bool = True):
    """Stage 8: ΔTEC from code minus carrier and S4 per satellite over time."""
    from .position import sat_label
    plt = _plt(show)
    fig, ax = plt.subplots(2, 1, figsize=(12, 8), sharex=True)
    for sid, r in sorted(cmc.items()):
        ax[0].plot(r.t, r.dtec, lw=1, label=sat_label(sid))
    ax[0].set_ylabel("ΔTEC [TECU]")
    ax[0].set_title("TEC change from code minus carrier (common trend removed)")
    ax[0].grid(alpha=0.3)
    if cmc:
        ax[0].legend(ncol=6, fontsize=8)
    for sid, r in sorted(s4.items()):
        if len(r.t):
            ax[1].plot(r.t, r.s4_corr, "o-", ms=3, lw=1, label=sat_label(sid))
    ax[1].set_ylabel("S4 (noise-corrected)")
    ax[1].set_xlabel("time in the recording [s]")
    ax[1].grid(alpha=0.3)
    fig.tight_layout()
    _output(plt, fig, path, show)
