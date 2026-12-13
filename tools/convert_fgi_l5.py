"""Convert the L5/E5a recording of FGI-SpoofRepo to a GNSS-Lab int8 IQ file.

FGI-SpoofRepo (Finnish Geospatial Research Institute, CC BY 4.0,
https://etsin.fairdata.fi/dataset/367379a8-7d78-4b08-91f0-8027ce7a621b):
the *_L5_E5a.dat files hold complex samples, 8-bit I and 8-bit Q
interleaved, 26 MS/s at 1176.45 MHz, 10.09 MHz bandwidth (NSL stereo
front-end). One file is about 20 GB; this tool reads it as a stream (a file
or '-' for stdin, e.g. from curl), low-pass filters it, halves the rate to
13 MS/s, keeps the first SECONDS and stops – the raw file never has to be on
disk:

    curl -sS URL | python -I tools/convert_fgi_l5.py - fgi_l5.bin 150
    gnsslab pos fgi_l5.bin --system l5+e5a+b2a --fs 13e6 --fc 1176.45e6

The spectrum of the file is mirrored (I and Q of the front-end swapped):
the search finds the satellites at the negated Doppler either way, but the
tracking only locks on the conjugated signal (13 December 2026: G30 L5
lost after 3.4 s with 6 % lock as recorded, 52.9 dB-Hz and 100 % lock
conjugated). The tool therefore conjugates; --no-conjugate keeps the
samples as they are.

Whether the bytes are signed or offset binary is not documented; the tool
decides from the share of bytes near 128 in the first block and says so
(TGS_L5_E5a.dat: signed, values within ±7).
"""

import argparse
import json
import sys

import numpy as np
from scipy import signal

FS = 26e6           # input sample rate
DEC = 2             # 26 MS/s → 13 MS/s
FC = 1176.45e6
BLOCK = 2 * 2_600_000   # input bytes per step (0.1 s)


def convert(src: str, dst: str, seconds: float, conjugate: bool = True) -> None:
    h = signal.firwin(95, 5.6e6, fs=FS).astype(np.float32)
    fin = sys.stdin.buffer if src == "-" else open(src, "rb")
    want = int(seconds * FS)                 # input samples to use
    tail = np.zeros(len(h) - 1, np.complex64)
    done, scale, offset, rest = 0, None, None, b""
    with open(dst, "wb") as out:
        while done < want:
            buf = rest + fin.read(BLOCK)
            if len(buf) < 2:
                break
            n = len(buf) // 2 * 2
            rest = buf[n:]
            b = np.frombuffer(buf[:n], np.uint8)
            if offset is None:
                near_mid = np.mean((b > 64) & (b < 192))      # offset binary sits near 128
                offset = 127.5 if near_mid > 0.5 else None
                kind = "offset binary" if offset is not None else "signed"
                mean_u = near_mid
                s = b.astype(np.float32) - 127.5 if offset is not None else b.view(np.int8)
                s = np.asarray(s, np.float32)
                print(f"first block: {kind} ({100 * mean_u:.0f} % of the bytes within 64…192), "
                      f"I rms {s[0::2].std():.1f}, Q rms {s[1::2].std():.1f}", flush=True)
                offset = offset or 0.0
            s = (b.astype(np.float32) - offset) if offset else b.view(np.int8).astype(np.float32)
            x = (s[0::2] + (-1j if conjugate else 1j) * s[1::2]).astype(np.complex64)
            x = x[:want - done]
            y = signal.oaconvolve(np.concatenate([tail, x]), h, mode="valid")
            tail = np.concatenate([tail, x])[-(len(h) - 1):]
            first = (-done) % DEC                    # one global grid across blocks
            y = y[first::DEC]
            if scale is None:
                scale = 25.0 / np.sqrt(np.mean(np.abs(y) ** 2) / 2)
            np.clip(np.round(np.column_stack([y.real, y.imag]) * scale), -127, 127) \
                .astype(np.int8).tofile(out)
            done += x.size
            if done % int(10 * FS) < x.size:
                print(f"  {done / FS:.0f} s", flush=True)
    with open(dst + ".json", "w", encoding="utf-8") as fh:
        json.dump({"fs": FS / DEC, "fc": FC, "format": "int8",
                   "source": "FGI-SpoofRepo (Finnish Geospatial Research Institute, CC BY 4.0), "
                             f"L5/E5a file, first {done / FS:.1f} s"
                             + (", conjugated (mirrored spectrum)" if conjugate else "")},
                  fh, indent=1)
    print(f"written: {dst} ({done / FS:.1f} s, {FS / DEC / 1e6:g} MS/s, 1176.45 MHz)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("src", help="*_L5_E5a.dat file, or - for stdin")
    ap.add_argument("dst", help="output int8 IQ file (13 MS/s) – a .json goes next to it")
    ap.add_argument("seconds", nargs="?", type=float, default=150.0,
                    help="seconds to keep from the start (default 150)")
    ap.add_argument("--no-conjugate", action="store_true",
                    help="keep the mirrored spectrum as recorded")
    a = ap.parse_args()
    convert(a.src, a.dst, a.seconds, conjugate=not a.no_conjugate)
