"""Convert the BeiDou B1 recording of the ION GNSS SDR sample data into a
GNSS-Lab B1I band file (complex int8, 5 MS/s, centred on 1561.098 MHz).

Source: https://sdr.ion.org/api-sample-data.html, data set "SJTU",
SJTU_Beidou2-B1.dat (750 MB, 60 s, Shanghai, 28 August 2017). Download it
yourself; it is not part of GNSS-Lab.

Format, as found by acquisition (the .sdrx metadata describe two streams per
byte, but the file holds one): a real IF stream at 25 MS/s, 4-bit two's
complement ("adjusted": levels ±0.5 … ±7.5), two consecutive samples per
byte with the low nibble first, IF 6.25 MHz = fs/4 without spectral inversion.

    python tools/convert_sjtu_b1.py SJTU_Beidou2-B1.dat sjtu_b1i.bin
    gnsslab nav sjtu_b1i.bin --system b1i --fs 5e6
    gnsslab pos sjtu_b1i.bin --system b1i --fs 5e6
"""

import json
import sys

import numpy as np
from scipy import signal

FS = 25e6          # input sample rate
DEC = 5            # 25 MS/s → 5 MS/s
CHUNK = 2_500_000  # input bytes per step (0.2 s)


def convert(src: str, dst: str) -> None:
    h = signal.firwin(161, 2.3e6, fs=FS).astype(np.float32)
    lut = np.array([(v - 16 if v >= 8 else v) + 0.5 for v in range(16)], np.float32)
    raw = np.memmap(src, np.uint8, mode="r")
    pad, scale = len(h), None
    with open(dst, "wb") as out:
        pos = 0
        while pos < raw.size:
            a = max(0, pos - pad)
            r = np.asarray(raw[a:min(raw.size, pos + CHUNK + pad)])
            x = np.empty(2 * r.size, np.float32)
            x[0::2], x[1::2] = lut[r & 15], lut[r >> 4]          # low nibble first
            n0 = 2 * a
            ph = (0.25 * np.arange(n0, n0 + x.size)) % 1.0       # IF = fs/4
            y = signal.oaconvolve(x * np.exp(-2j * np.pi * ph).astype(np.complex64), h,
                                  mode="same")
            lo = 2 * (pos - a)
            hi = lo + 2 * (min(raw.size, pos + CHUNK) - pos)
            first = (-(n0 + lo)) % DEC                           # keep one global grid
            y = y[lo + first:hi:DEC]
            if scale is None:
                scale = 25.0 / np.sqrt(np.mean(np.abs(y) ** 2) / 2)
            np.clip(np.round(np.column_stack([y.real, y.imag]) * scale), -127, 127) \
                .astype(np.int8).tofile(out)
            pos += CHUNK
    with open(dst + ".json", "w", encoding="utf-8") as fh:
        json.dump({"fs": FS / DEC, "fc": 1561.098e6, "format": "int8",
                   "source": "ION GNSS SDR sample data, SJTU_Beidou2-B1.dat "
                             "(Shanghai, 28 August 2017)"}, fh, indent=1)
    print(f"written: {dst} ({FS / DEC / 1e6:g} MS/s, 1561.098 MHz)")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    convert(sys.argv[1], sys.argv[2])
