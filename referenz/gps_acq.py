#!/usr/bin/env python3
"""
gps_acq.py – GPS-L1-C/A-Acquisition für HackRF-Aufnahmen (hackrf_transfer, int8-IQ)

Sucht in einer IQ-Aufnahme nach allen 32 GPS-Satelliten (PRN 1–32), indem
für jede Doppler-Hypothese die Aufnahme heruntergemischt und per FFT mit den
bekannten C/A-Codes korreliert wird (Parallel Code Phase Search).

Der Doppler-Suchbereich ist bewusst breit (Standard ±40 kHz), weil der
HackRF-Quarz (±20 ppm) bei 1575 MHz bis zu ~±30 kHz Versatz verursacht.
Da dieser Versatz für alle Satelliten gleich ist, schätzt das Skript ihn
am Ende aus den gefundenen Satelliten und rechnet ihn heraus.

Aufnahme z. B.:
  hackrf_transfer -r gps_l1.bin -f 1575420000 -s 4000000 \
    -a 0 -l 32 -g 30 -p 1 -n 40000000

Aufruf:
  python3 gps_acq.py gps_l1.bin
  python3 gps_acq.py gps_l1.bin --fs 4e6 --ms 20 --doppler 40000 --plot
"""

import argparse
import sys
import time

import numpy as np

F_L1 = 1575.42e6          # Trägerfrequenz GPS L1 [Hz]
F_CHIP = 1.023e6          # C/A-Chiprate [chip/s]
CODE_LEN = 1023           # Chips pro Codeperiode (= 1 ms)

# G2-Abgriffe (Phase Selector) für PRN 1–32 laut IS-GPS-200
G2_TAPS = {
    1: (2, 6),   2: (3, 7),   3: (4, 8),   4: (5, 9),   5: (1, 9),
    6: (2, 10),  7: (1, 8),   8: (2, 9),   9: (3, 10), 10: (2, 3),
    11: (3, 4),  12: (5, 6),  13: (6, 7),  14: (7, 8),  15: (8, 9),
    16: (9, 10), 17: (1, 4),  18: (2, 5),  19: (3, 6),  20: (4, 7),
    21: (5, 8),  22: (6, 9),  23: (1, 3),  24: (4, 6),  25: (5, 7),
    26: (6, 8),  27: (7, 9),  28: (8, 10), 29: (1, 6),  30: (2, 7),
    31: (3, 8),  32: (4, 9),
}


def ca_code(prn: int) -> np.ndarray:
    """Erzeugt den C/A-Code (1023 Chips) als ±1-Folge."""
    g1 = [1] * 10
    g2 = [1] * 10
    t1, t2 = G2_TAPS[prn]
    code = np.empty(CODE_LEN, dtype=np.int8)
    for i in range(CODE_LEN):
        g1_out = g1[9]
        g2_out = g2[t1 - 1] ^ g2[t2 - 1]
        code[i] = g1_out ^ g2_out
        # Rückkopplungen: G1 = 1 + x^3 + x^10, G2 = 1 + x^2+x^3+x^6+x^8+x^9+x^10
        fb1 = g1[2] ^ g1[9]
        fb2 = g2[1] ^ g2[2] ^ g2[5] ^ g2[7] ^ g2[8] ^ g2[9]
        g1 = [fb1] + g1[:9]
        g2 = [fb2] + g2[:9]
    return 1 - 2 * code.astype(np.float32)   # 0 -> +1, 1 -> -1


def sampled_code(prn: int, fs: float, n: int) -> np.ndarray:
    """C/A-Code mit Abtastrate fs auf n Samples (1 ms) abgetastet."""
    code = ca_code(prn)
    idx = (np.floor(np.arange(n) * F_CHIP / fs).astype(np.int64)) % CODE_LEN
    return code[idx]


def load_iq(path: str, fs: float, ms: int, skip_ms: int) -> np.ndarray:
    """Liest int8-IQ (I,Q,I,Q,…) von hackrf_transfer ein."""
    n_per_ms = int(round(fs / 1000))
    count = 2 * n_per_ms * (ms + skip_ms)
    raw = np.fromfile(path, dtype=np.int8, count=count)
    if raw.size < count:
        sys.exit(f"Datei zu kurz: {raw.size // 2} Samples, benötigt {count // 2}.")
    iq = raw[0::2].astype(np.float32) + 1j * raw[1::2].astype(np.float32)
    iq = iq[skip_ms * n_per_ms:]
    iq -= iq.mean()                      # DC-Spike des HackRF entfernen
    return iq.astype(np.complex64)


def acquire(iq, fs, ms, doppler_max, doppler_step, prns):
    """
    Nicht-kohärente Summation über `ms` Blöcke à 1 ms.
    Rückgabe: Korrelationsflächen [prn, doppler, codephase] (nur das Maximum
    wird gespeichert, um Speicher zu sparen) sowie Kennwerte je PRN.
    """
    n = int(round(fs / 1000))
    blocks = iq[: n * ms].reshape(ms, n)
    t = np.arange(n * ms, dtype=np.float64).reshape(ms, n) / fs

    # FFT der Codes vorberechnen (konjugiert) – Form [prn, n]
    codes_f = np.conj(np.fft.fft(
        np.stack([sampled_code(p, fs, n) for p in prns]), axis=1)
    ).astype(np.complex64)

    dopplers = np.arange(-doppler_max, doppler_max + doppler_step / 2, doppler_step)
    # Ergebnis: für jede PRN und jeden Doppler die nichtkohärente Summe über Codephase
    surf = np.zeros((len(prns), len(dopplers), n), dtype=np.float32)

    for di, fd in enumerate(dopplers):
        mix = np.exp(-2j * np.pi * fd * t).astype(np.complex64)
        sig_f = np.fft.fft(blocks * mix, axis=1)          # [ms, n]
        # Korrelation für alle PRNs gleichzeitig: [prn, ms, n]
        corr = np.fft.ifft(sig_f[None, :, :] * codes_f[:, None, :], axis=2)
        surf[:, di, :] = (np.abs(corr) ** 2).sum(axis=1)

    results = []
    chips_per_sample = F_CHIP / fs
    excl = int(np.ceil(1.5 / chips_per_sample))          # ±1,5 Chips um den Peak
    for pi, prn in enumerate(prns):
        s = surf[pi]
        di, ci = np.unravel_index(np.argmax(s), s.shape)
        peak = s[di, ci]
        # Zweitgrößter Peak in derselben Dopplerzeile, außerhalb ±1,5 Chips
        row = s[di].copy()
        lo, hi = ci - excl, ci + excl + 1
        idx = np.arange(lo, hi) % n
        row[idx] = 0
        second = row.max()
        noise = np.median(s)
        results.append({
            "prn": prn,
            "doppler": float(dopplers[di]),
            "code_phase_chips": (ci * chips_per_sample) % CODE_LEN,
            "code_phase_samples": int(ci),
            "ratio": float(peak / second),            # Peak / Nebenpeak
            "snr_db": float(10 * np.log10(peak / noise)),
            "doppler_idx": int(di),
        })
    return dopplers, surf, results


def main():
    ap = argparse.ArgumentParser(description="GPS-L1-C/A-Acquisition für HackRF-IQ (int8)")
    ap.add_argument("datei", help="IQ-Datei von hackrf_transfer (int8, interleaved)")
    ap.add_argument("--fs", type=float, default=4e6, help="Abtastrate [Hz] (Standard 4e6)")
    ap.add_argument("--ms", type=int, default=20,
                    help="Anzahl 1-ms-Blöcke für nichtkohärente Summation (Standard 20)")
    ap.add_argument("--skip", type=int, default=100,
                    help="Am Anfang überspringen [ms], Einschwingen (Standard 100)")
    ap.add_argument("--doppler", type=float, default=40000,
                    help="Doppler-Suchbereich ± [Hz] (Standard 40000 wegen Quarzversatz)")
    ap.add_argument("--step", type=float, default=250, help="Doppler-Schrittweite [Hz] (Standard 250)")
    ap.add_argument("--schwelle", type=float, default=2.0,
                    help="Mindestverhältnis Peak/Nebenpeak für 'gefunden' (Standard 2.0)")
    ap.add_argument("--plot", action="store_true", help="Grafiken anzeigen (benötigt matplotlib)")
    args = ap.parse_args()

    prns = list(range(1, 33))
    print(f"Lese {args.datei} …")
    iq = load_iq(args.datei, args.fs, args.ms, args.skip)
    rms = np.sqrt(np.mean(np.abs(iq) ** 2))
    print(f"  {len(iq)} Samples, RMS {rms:.1f} LSB ({20*np.log10(rms/128):.1f} dBFS)")

    n_dop = int(2 * args.doppler / args.step) + 1
    print(f"Suche PRN 1–32, Doppler ±{args.doppler/1000:.0f} kHz in {args.step:.0f}-Hz-Schritten "
          f"({n_dop} Bins), {args.ms} ms nichtkohärent …")
    t0 = time.time()
    dopplers, surf, res = acquire(iq, args.fs, args.ms, args.doppler, args.step, prns)
    print(f"  fertig in {time.time() - t0:.1f} s\n")

    found = [r for r in res if r["ratio"] >= args.schwelle]

    # Gemeinsamen Frequenzversatz (Quarz) schätzen: Median der Doppler aller Funde
    offset = float(np.median([r["doppler"] for r in found])) if found else 0.0

    print(" PRN  Peak/Neben  SNR[dB]  Doppler gemessen  Sat-Doppler*  Codephase[Chips]  Status")
    print(" ---  ----------  -------  ----------------  ------------  ----------------  ------")
    for r in sorted(res, key=lambda r: -r["ratio"]):
        ok = r["ratio"] >= args.schwelle
        sat_dop = r["doppler"] - offset
        print(f" {r['prn']:3d}  {r['ratio']:10.2f}  {r['snr_db']:7.1f}  "
              f"{r['doppler']:+12.0f} Hz  "
              f"{(f'{sat_dop:+8.0f} Hz') if ok else '           -'}  "
              f"{r['code_phase_chips']:16.1f}  {'GEFUNDEN' if ok else ''}")

    print()
    if found:
        ppm = offset / F_L1 * 1e6
        print(f"Gefunden: {len(found)} Satelliten: "
              f"{', '.join(str(r['prn']) for r in sorted(found, key=lambda r: r['prn']))}")
        print(f"Gemeinsamer Frequenzversatz (Quarz HackRF): {offset:+.0f} Hz ≈ {ppm:+.1f} ppm")
        print("* Sat-Doppler = gemessener Doppler minus gemeinsamer Versatz; "
              "realistisch sind etwa ±5 kHz.")
        weird = [r["prn"] for r in found if abs(r["doppler"] - offset) > 6000]
        if weird:
            print(f"Hinweis: PRN {weird} liegt >6 kHz neben dem Versatz – evtl. Fehldetektion.")
    else:
        print("Keine Satelliten über der Schwelle gefunden.")
        print("Tipps: Antenne mit freier Sicht zum Himmel, --ms 50 probieren, "
              "Verstärkung erhöhen (-g 40 bzw. -a 1).")

    if args.plot:
        try:
            import matplotlib.pyplot as plt
        except ImportError:
            sys.exit("matplotlib fehlt: pip3 install matplotlib")
        fig, ax = plt.subplots(1, 2, figsize=(14, 5))
        colors = ["tab:green" if r["ratio"] >= args.schwelle else "tab:gray" for r in res]
        ax[0].bar([r["prn"] for r in res], [r["ratio"] for r in res], color=colors)
        ax[0].axhline(args.schwelle, color="tab:red", ls="--", label="Schwelle")
        ax[0].set_xlabel("PRN")
        ax[0].set_ylabel("Peak / Nebenpeak")
        ax[0].set_title("GPS-Acquisition – Ergebnis je Satellit")
        ax[0].legend()

        best = max(res, key=lambda r: r["ratio"])
        s = surf[best["prn"] - 1]
        chips = np.arange(s.shape[1]) * F_CHIP / args.fs
        im = ax[1].imshow(s, aspect="auto", origin="lower",
                          extent=[chips[0], chips[-1], dopplers[0] / 1000, dopplers[-1] / 1000])
        ax[1].set_xlabel("Codephase [Chips]")
        ax[1].set_ylabel("Doppler [kHz]")
        ax[1].set_title(f"Korrelationsfläche PRN {best['prn']}")
        fig.colorbar(im, ax=ax[1])
        plt.tight_layout()
        plt.show()


if __name__ == "__main__":
    main()
