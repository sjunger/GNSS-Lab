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


def tracking_uebersicht(spuren, datei: Optional[str] = None, anzeigen: bool = True):
    """Alle Kanäle: Prompt-I (Navigationsbits), C/N0, Doppler, Lock-Indikator."""
    plt = _plt(anzeigen)
    fig, ax = plt.subplots(2, 2, figsize=(14, 9), sharex=True)
    for i, sp in enumerate(spuren):
        if len(sp) == 0:
            continue
        t = sp.t
        d = sp.daten
        # Prompt-I über 20 ms gemittelt, normiert und versetzt gestapelt
        ip = d["ip"]
        norm = np.percentile(np.abs(ip), 90) or 1.0
        ax[0, 0].plot(t, ip / norm / 2.5 + i, lw=0.4)
        ax[0, 1].plot(t, d["cn0"], lw=1, label=f"PRN {sp.prn}")
        f = d["f_traeger"]
        ax[1, 0].plot(t, f - np.median(f), lw=1, label=f"PRN {sp.prn} ({np.median(f):+.0f} Hz)")
        ax[1, 1].plot(t, d["lock"], lw=1, label=f"PRN {sp.prn}")
    ax[0, 0].set_yticks(range(len(spuren)))
    ax[0, 0].set_yticklabels([f"PRN {sp.prn}" for sp in spuren])
    ax[0, 0].set_title("Prompt I (Vorzeichen = Navigationsbits)")
    ax[0, 1].set_ylabel("C/N0 [dB-Hz]")
    ax[0, 1].set_title("Signalstärke")
    ax[0, 1].legend(fontsize=8)
    ax[1, 0].set_ylabel("Abweichung [Hz]")
    ax[1, 0].set_xlabel("Zeit [s]")
    ax[1, 0].set_title("Doppler-Verlauf relativ zum Mittelwert (Legende)")
    ax[1, 0].set_ylim(-30, 30)
    ax[1, 0].legend(fontsize=8)
    ax[1, 1].set_ylabel("cos(2Δφ)")
    ax[1, 1].set_xlabel("Zeit [s]")
    ax[1, 1].set_ylim(-0.2, 1.05)
    ax[1, 1].set_title("PLL-Lock-Indikator (1 = eingerastet)")
    for a in ax.flat:
        a.grid(alpha=0.3)
    fig.tight_layout()
    _ausgeben(plt, fig, datei, anzeigen)


def tracking_kanal(sp, datei: Optional[str] = None, anzeigen: bool = True):
    """Detailansicht eines Kanals."""
    plt = _plt(anzeigen)
    d = sp.daten
    t = sp.t
    fig, ax = plt.subplots(3, 2, figsize=(14, 11))
    pll = d["modus"] == 1
    # 1) I/Q-Konstellation (PLL-Betrieb, 1 ms)
    ax[0, 0].plot(d["ip"][~pll], d["qp"][~pll], ".", ms=1, alpha=0.3, color="tab:gray",
                  label="FLL-Phase")
    ax[0, 0].plot(d["ip"][pll], d["qp"][pll], ".", ms=1, alpha=0.4, label="PLL-Betrieb")
    ax[0, 0].set_aspect("equal", "datalim")
    ax[0, 0].set_xlabel("I")
    ax[0, 0].set_ylabel("Q")
    ax[0, 0].set_title(f"PRN {sp.prn}: Prompt I/Q (eingerastet: zwei Punktwolken auf der I-Achse)")
    ax[0, 0].legend(fontsize=8, markerscale=8)
    # 2) Prompt I und Q über die Zeit
    ax[0, 1].plot(t, d["ip"], lw=0.4, label="I")
    ax[0, 1].plot(t, d["qp"], lw=0.4, label="Q", alpha=0.7)
    ax[0, 1].set_title("Prompt I/Q über die Zeit")
    ax[0, 1].legend(fontsize=8)
    # 3) Early/Prompt/Late-Beträge (gleitend gemittelt)
    def glatt(x, n=50):
        return np.convolve(x, np.ones(n) / n, mode="same")
    for key_i, key_q, name in (("ie", "qe", "Early"), ("ip", "qp", "Prompt"), ("il", "ql", "Late")):
        ax[1, 0].plot(t, glatt(np.hypot(d[key_i], d[key_q])), lw=1, label=name)
    ax[1, 0].set_title("Korrelatorbeträge |E|, |P|, |L| (50 ms gemittelt)")
    ax[1, 0].legend(fontsize=8)
    # 4) Doppler
    ax[1, 1].plot(t, d["f_traeger"], lw=1)
    ax[1, 1].set_title("Trägerfrequenz [Hz]")
    # 5) Diskriminatoren
    ax[2, 0].plot(t, d["e_dll"], lw=0.6, label="DLL [Chips]")
    ax[2, 0].plot(t, d["e_pll"], lw=0.6, label="PLL [Zyklen]", alpha=0.8)
    ax[2, 0].set_ylim(-0.3, 0.3)
    ax[2, 0].set_title("Diskriminatoren")
    ax[2, 0].legend(fontsize=8)
    ax[2, 0].set_xlabel("Zeit [s]")
    # 6) C/N0 und Lock
    ax[2, 1].plot(t, d["cn0"], lw=1, label="C/N0 [dB-Hz]")
    ax2 = ax[2, 1].twinx()
    ax2.plot(t, d["lock"], lw=1, color="tab:orange", label="Lock")
    ax2.set_ylim(-0.2, 1.05)
    ax[2, 1].set_title("C/N0 (blau) und PLL-Lock (orange)")
    ax[2, 1].set_xlabel("Zeit [s]")
    for a in ax.flat:
        a.grid(alpha=0.3)
    fig.tight_layout()
    _ausgeben(plt, fig, datei, anzeigen)


SUBFRAME_FARBEN = {1: "#4c9be8", 2: "#59c07a", 3: "#e8b04c", 4: "#b07ad8", 5: "#9aa4ad"}


def navigation(kanaele, fs: float, datei: Optional[str] = None, anzeigen: bool = True):
    """Bitstrom je Kanal mit erkannten Subframes und Paritätsfehlern."""
    plt = _plt(anzeigen)
    from .navigation import BITS_PRO_WORT
    fig, ax = plt.subplots(figsize=(14, 1.6 + 1.2 * max(1, len(kanaele))))
    for i, k in enumerate(kanaele):
        st = k.strom
        if len(st) == 0:
            continue
        t = st.sample / fs
        norm = np.percentile(np.abs(st.weich), 90) or 1.0
        y = np.clip(st.weich / norm, -1.5, 1.5) * 0.3 + i
        for sf in k.subframes:
            ende = min(sf.bit + BITS_PRO_WORT * len(sf.paritaet), len(st)) - 1
            ax.fill_between([t[sf.bit], t[ende]], i - 0.45, i + 0.45,
                            color=SUBFRAME_FARBEN[sf.id], alpha=0.25, lw=0)
            ax.text(t[sf.bit], i + 0.47, f"SF {sf.id}  TOW {sf.tow_s:.0f}", fontsize=7,
                    va="bottom")
            for w, ok in enumerate(sf.paritaet):
                if not ok:
                    a = sf.bit + w * BITS_PRO_WORT
                    b = min(a + BITS_PRO_WORT, len(st)) - 1
                    ax.fill_between([t[a], t[b]], i - 0.45, i + 0.45, color="red", alpha=0.35, lw=0)
        ax.plot(t, y, ".", ms=2, color="black")
    ax.set_yticks(range(len(kanaele)))
    ax.set_yticklabels([f"PRN {k.prn}" for k in kanaele])
    ax.set_ylim(-0.7, len(kanaele) - 0.2)
    ax.set_xlabel("Zeit [s]")
    ax.set_title("Navigationsbits (Punkte) und erkannte Subframes (Farbe = Nummer, rot = Paritätsfehler)")
    ax.grid(alpha=0.3, axis="x")
    fig.tight_layout()
    _ausgeben(plt, fig, datei, anzeigen)
