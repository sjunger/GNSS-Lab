"""Check the OSNMA of a run again from its page log.

`gnsslab live --osnma-log pages.jsonl` (or `nav --osnma-log`) writes every
Galileo page with a correct CRC: PRN, GST, the 40-bit OSNMA field and the
128-bit word. This tool feeds the log to a fresh OSNMA receiver with the key
files of the OSNMA folder and prints what it finds. With --words PRN it also
lists the words 1–5 (the data of ADKD 0) of that satellite, to compare the
data behind tags that do not match:

    python -I tools/osnma_replay.py pages.jsonl
    python -I tools/osnma_replay.py pages.jsonl --words 14
"""

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

from gnsslab import osnma  # noqa: E402


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("log", help="page log (JSON lines)")
    ap.add_argument("--dir", help="OSNMA folder with the GSC files (default: the usual one)")
    ap.add_argument("--words", type=int, metavar="PRN",
                    help="list words 1–5 of this Galileo PRN (plain number, e.g. 14)")
    ap.add_argument("--all", action="store_true", help="print every message, not only "
                    "root key, key and tag findings")
    a = ap.parse_args(argv)
    mat, notes = osnma.load_material(a.dir)
    for n in notes:
        print("  " + n)
    rx, msgs = osnma.replay_log(a.log, **mat)
    keys = ("root key", "signature", "NOT", "wrong", "authenticated", "ALERT")
    for m in msgs:
        if a.all or any(k in m for k in keys):
            print(m)
    print(f"\nkeys {rx.n['keys_ok']} ok / {rx.n['keys_failed']} wrong; "
          f"tags {rx.n['tags_ok']} ok / {rx.n['tags_failed']} wrong; "
          f"authenticated: {', '.join(f'E{p:02d}' for p in sorted(rx.authenticated)) or '–'}"
          + (f"; {rx.n['tags_unhealthy']} tags of satellites out of service do not match"
             if rx.n["tags_unhealthy"] else ""))
    if a.words is not None:
        print(f"\nE{a.words:02d}: words 1–5 (GST, type, IODnav, bits 6… as hex)")
        with open(a.log, encoding="utf-8") as fh:
            for line in fh:
                p = json.loads(line)
                w = p.get("word")
                if p["prn"] != a.words or not w:
                    continue
                wt = int(w[:6], 2)
                if wt in (1, 2, 3, 4, 5):
                    iod = int(w[6:16], 2) if wt <= 4 else None
                    body = w[6:]
                    print(f"  {p['gst']:>9}  {wt}  {'' if iod is None else iod:>4}  "
                          f"{int(body, 2):0{(len(body) + 3) // 4}x}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
