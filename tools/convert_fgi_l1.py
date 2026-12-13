"""Convert the L1/E1 recording of FGI-SpoofRepo to a GNSS-Lab int8 IQ file.

FGI-SpoofRepo (Finnish Geospatial Research Institute, CC BY 4.0,
https://etsin.fairdata.fi/dataset/367379a8-7d78-4b08-91f0-8027ce7a621b):
the *_L1_E1.dat files hold real 8-bit samples at 26 MS/s around 1569.03 MHz
(4.2 MHz bandwidth, NSL stereo front-end). GPS L1 and Galileo E1 at
1575.42 MHz lie at +6.39 MHz in the sampled band. The tool mixes them to
zero, low-pass filters, takes every fourth sample (6.5 MS/s complex,
centred on 1575.42 MHz) and keeps the first SECONDS, reading the file as a
stream:

    python -I tools/convert_fgi_l1.py TGS_L1_E1.dat fgi_l1.bin 120
    gnsslab pos fgi_l1.bin --system both --no-stored-drift

The L5/E5a file of the same front-end has a mirrored spectrum; whether the
real L1 samples are mirrored too (the signal then sits at −6.39 MHz, i.e.
the conjugate) is chosen with --mirrored.
"""

import argparse
import json
import sys

import numpy as np
from scipy import signal

FS = 26e6               # input sample rate (real)
FC_IN = 1569.03e6       # centre frequency of the recording
F_L1 = 1575.42e6
DEC = 4                 # 26 MS/s → 6.5 MS/s complex
BLOCK = 2_600_000       # input bytes per step (0.1 s)


def convert(src: str, dst: str, seconds: float, mirrored: bool = False,
            signed: bool = None) -> None:
    f_if = (F_L1 - FC_IN) * (-1 if mirrored else 1)
    h = signal.firwin(127, 2.6e6, fs=FS).astype(np.float32)
    fin = sys.stdin.buffer if src == "-" else open(src, "rb")
    want = int(seconds * FS)
    tail = np.zeros(len(h) - 1, np.complex64)
    done, scale = 0, None
    with open(dst, "wb") as out:
        while done < want:
            buf = fin.read(min(BLOCK, want - done))
            if not buf:
                break
            b = np.frombuffer(buf, np.uint8)
            if signed is None:
                near_mid = np.mean((b > 64) & (b < 192))
                signed = near_mid <= 0.5
                s = b.view(np.int8).astype(np.float32) if signed else b - 127.5
                print(f"first block: {'signed' if signed else 'offset binary'} "
                      f"({100 * near_mid:.0f} % of the bytes within 64…192), rms "
                      f"{np.std(s):.1f}", flush=True)
            s = b.view(np.int8).astype(np.float32) if signed else b.astype(np.float32) - 127.5
            n = np.arange(done, done + s.size)
            x = (s * np.exp(-2j * np.pi * f_if / FS * n)).astype(np.complex64)
            y = signal.oaconvolve(np.concatenate([tail, x]), h, mode="valid")
            tail = np.concatenate([tail, x])[-(len(h) - 1):]
            y = y[(-done) % DEC::DEC]
            if scale is None:
                scale = 25.0 / np.sqrt(np.mean(np.abs(y) ** 2) / 2)
            np.clip(np.round(np.column_stack([y.real, y.imag]) * scale), -127, 127) \
                .astype(np.int8).tofile(out)
            done += s.size
            if done % int(10 * FS) < s.size:
                print(f"  {done / FS:.0f} s", flush=True)
    with open(dst + ".json", "w", encoding="utf-8") as fh:
        json.dump({"fs": FS / DEC, "fc": F_L1, "format": "int8",
                   "source": "FGI-SpoofRepo (Finnish Geospatial Research Institute, CC BY 4.0), "
                             f"L1/E1 file, first {done / FS:.1f} s"
                             + (", mirrored spectrum" if mirrored else "")}, fh, indent=1)
    print(f"written: {dst} ({done / FS:.1f} s, {FS / DEC / 1e6:g} MS/s, 1575.42 MHz)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("src", help="*_L1_E1.dat file, or - for stdin")
    ap.add_argument("dst", help="output int8 IQ file (6.5 MS/s) – a .json goes next to it")
    ap.add_argument("seconds", nargs="?", type=float, default=120.0,
                    help="seconds to keep from the start (default 120)")
    ap.add_argument("--mirrored", action="store_true",
                    help="the band is mirrored: take L1 at −6.39 MHz")
    a = ap.parse_args()
    convert(a.src, a.dst, a.seconds, mirrored=a.mirrored)
