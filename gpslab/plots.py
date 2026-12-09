"""Visualisierungen (matplotlib ist optional und wird erst bei Bedarf geladen)."""

from __future__ import annotations

import sys
from typing import Optional

import numpy as np

from .konstanten import F_CHIP


def _plt(anzeigen: bool):
    try:
        import matplotlib
        if not anzeigen:
            matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        sys.exit("matplotlib fehlt: pip install matplotlib")
    return plt


def _ausgeben(plt, fig, datei: Optional[str], anzeigen: bool):
    if datei:
        fig.savefig(datei, dpi=120)
        print(f"Grafik gespeichert: {datei}")
    if anzeigen:
        plt.show()
    plt.close(fig)


def acquisition(erg, prn_flaeche: int, datei: Optional[str] = None, anzeigen: bool = True):
    """Übersicht: Balken je PRN, Korrelationsfläche, Schnitte durch den Peak."""
    plt = _plt(anzeigen)
    p = erg.parameter
    fig, ax = plt.subplots(2, 2, figsize=(14, 9))

    # 1) Balkendiagramm aller PRNs
    kan = sorted(erg.kanaele, key=lambda k: k.prn)
    farben = ["tab:green" if k.ok else ("tab:orange" if k.gefunden else "tab:gray") for k in kan]
    ax[0, 0].bar([k.prn for k in kan], [k.signifikanz for k in kan], color=farben)
    ax[0, 0].axhline(p.z_schwelle, color="tab:red", ls="--", label=f"Schwelle {p.z_schwelle:g} σ")
    ax[0, 0].set_xticks(range(1, 33))
    ax[0, 0].tick_params(axis="x", labelsize=7)
    ax[0, 0].set_xlabel("PRN")
    ax[0, 0].set_ylabel("Signifikanz [σ über Rauschen]")
    titel = f"Acquisition – {len(erg.gefunden())} Satelliten gefunden"
    if erg.versatz_hz is not None:
        titel += f", Versatz {erg.versatz_hz:+.0f} Hz ({erg.versatz_ppm:+.2f} ppm)"
    ax[0, 0].set_title(titel)
    ax[0, 0].legend()

    # 2) Korrelationsfläche Doppler × Codephase
    s = erg.flaechen.get(prn_flaeche)
    k = erg.kanal(prn_flaeche)
    if s is not None:
        n = s.shape[1]
        chips = np.arange(n) * F_CHIP / p.fs
        d = erg.dopplers if s.shape[0] == len(erg.dopplers) else p.dopplers()
        # Für die Darstellung Codephase per Maximum auf ~512 Spalten verdichten,
        # sonst ist der nur wenige Samples breite Peak unsichtbar.
        g = max(1, n // 512)
        m = (n // g) * g
        s_kl = s[:, :m].reshape(s.shape[0], -1, g).max(axis=2)
        im = ax[0, 1].imshow(10 * np.log10(s_kl / np.mean(s)), aspect="auto", origin="lower",
                             cmap="viridis", vmin=0,
                             extent=[chips[0], chips[m - 1], d[0] / 1000, d[-1] / 1000])
        ax[0, 1].set_xlabel("Codephase [Chips]")
        ax[0, 1].set_ylabel("Doppler [kHz]")
        ax[0, 1].set_title(f"Korrelationsfläche PRN {prn_flaeche} [dB über Mittel]")
        fig.colorbar(im, ax=ax[0, 1])

        # 3) Schnitt entlang der Codephase beim besten Doppler
        di = int(np.argmin(np.abs(d - k.doppler)))
        ax[1, 0].plot(chips, s[di] / np.mean(s), lw=0.7)
        ax[1, 0].set_xlabel("Codephase [Chips]")
        ax[1, 0].set_ylabel("Korrelation / Mittel")
        ax[1, 0].set_title(f"PRN {prn_flaeche}: Schnitt bei {d[di]:+.0f} Hz, "
                           f"Peak bei {k.code_phase_chips:.1f} Chips")
    # 4) Doppler-Profil
    prof = erg.doppler_profil.get(prn_flaeche)
    if prof is not None:
        d = erg.dopplers if len(prof) == len(erg.dopplers) else p.dopplers()
        ax[1, 1].plot(d / 1000, prof / np.median(prof), marker=".", lw=0.8)
        ax[1, 1].axvline(k.doppler / 1000, color="tab:red", ls=":")
        if erg.versatz_hz is not None:
            ax[1, 1].axvline(erg.versatz_hz / 1000, color="tab:gray", ls="--",
                             label="geschätzter Quarzversatz")
            ax[1, 1].legend()
        ax[1, 1].set_xlabel("Doppler [kHz]")
        ax[1, 1].set_ylabel("Peak je Doppler / Median")
        ax[1, 1].set_title(f"PRN {prn_flaeche}: Doppler-Profil, Peak bei {k.doppler:+.0f} Hz")
    fig.tight_layout()
    _ausgeben(plt, fig, datei, anzeigen)


def info(freq, psd, pegel_t, pegel_db, fs: float, datei: Optional[str] = None,
         anzeigen: bool = True):
    """Spektrum und Pegelverlauf einer Aufnahme."""
    plt = _plt(anzeigen)
    fig, ax = plt.subplots(1, 2, figsize=(14, 5))
    ax[0].plot(freq / 1e6, psd, lw=0.7)
    ax[0].set_xlabel("Frequenz relativ zur Mitte [MHz]")
    ax[0].set_ylabel("Leistungsdichte [dB, relativ]")
    ax[0].set_title("Spektrum (gemittelt)")
    ax[0].grid(alpha=0.3)
    ax[1].plot(pegel_t, pegel_db, marker=".", lw=0.8)
    ax[1].set_xlabel("Zeit [s]")
    ax[1].set_ylabel("Pegel [dBFS]")
    ax[1].set_title("Pegelverlauf")
    ax[1].grid(alpha=0.3)
    fig.tight_layout()
    _ausgeben(plt, fig, datei, anzeigen)
