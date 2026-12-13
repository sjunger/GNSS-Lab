"""Stage 6B, step 6 – OSNMA: authenticated Galileo navigation data.

Galileo E1-B carries, next to the navigation words, 40 bits per page of
"Open Service Navigation Message Authentication". With them a receiver can
check that the ephemeris and clock data really come from the Galileo system:
a spoofer can copy the data, but it cannot produce the matching tags before
the key is published.

How it works (TESLA – timed efficient stream loss-tolerant authentication):

1. **Key chain.** The system builds a long chain of keys
   K_I = trunc(hash(K_{I+1} ‖ GST_I ‖ α)). The chain is used backwards: the
   root key K_0 comes first, then K_1, K_2, … one per 30 s subframe. Each new
   key can be checked against an older one by hashing it back – but nobody
   can compute the next key from the old ones.
2. **Root key.** K_0 is sent in a digital signature message (DSM-KROOT),
   signed with ECDSA P-256. The public key comes from the European GNSS
   Service Centre (GSC) or from the DSM-PKR message, which is checked
   against a Merkle tree root from the GSC.
3. **Tags.** In each subframe every satellite sends short MACs ("tags") over
   navigation data of the previous subframe – its own (self-authentication)
   or another satellite's (cross-authentication). The key for these tags is
   published only one subframe later (slow MAC: eleven subframes later).
   Whoever receives the tag before the key cannot have forged it; the
   receiver only has to know the time to within 15 s.

Per page, the 40 OSNMA bits are 8 bits HKROOT (NMA header, DSM header and
DSM blocks) and 32 bits MACK (tags, tag info and key). 15 pages make one
subframe: 120 bits HKROOT, 480 bits MACK.

Layout and checks follow the Galileo OSNMA SIS ICD, issue 1.1, and the
OSNMA Receiver Guidelines, issue 1.3. The test vectors of the guidelines,
annex A, are part of the unit tests.

Everything is computed with the Python standard library (hashlib, hmac) and
a small ECDSA P-256 verification below. CMAC-AES and P-521 are not
supported; they are not used by the operational service so far.
"""

from __future__ import annotations

import base64
import hashlib
import hmac
import json
import re
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

WEEK_S = 604800
SUBFRAME_S = 30
PAGES = 15

NMAS = {0: "reserved", 1: "test", 2: "operational", 3: "don't use"}
CPKS = {0: "reserved", 1: "nominal", 2: "end of chain", 3: "chain revoked",
        4: "new public key", 5: "public key revoked", 6: "new Merkle tree",
        7: "alert message"}
HF = {0: "SHA-256", 2: "SHA3-256"}
MF = {0: "HMAC-SHA-256", 1: "CMAC-AES"}
KEY_SIZES = (96, 104, 112, 120, 128, 160, 192, 224, 256)
TAG_SIZES = {5: 20, 6: 24, 7: 28, 8: 32, 9: 40}
NPKT = {1: "ECDSA P-256", 3: "ECDSA P-521", 4: "alert message"}
NPK_BITS = {1: 264, 3: 536}

# MAC look-up table (ICD annex C): per MACLT two sequences, for the MACK in
# the first and in the second half of a GST minute.
MACLT: Dict[int, Tuple[Tuple[str, ...], Tuple[str, ...]]] = {
    27: (("00S", "00E", "00E", "00E", "12S", "00E"), ("00S", "00E", "00E", "04S", "12S", "00E")),
    28: (("00S", "00E", "00E", "00E", "00S", "00E", "00E", "12S", "00E", "00E"),
         ("00S", "00E", "00E", "00S", "00E", "00E", "04S", "12S", "00E", "00E")),
    31: (("00S", "00E", "00E", "12S", "00E"), ("00S", "00E", "00E", "12S", "04S")),
    33: (("00S", "00E", "04S", "00E", "12S", "00E"), ("00S", "00E", "00E", "12S", "00E", "12E")),
    34: (("00S", "FLX", "04S", "FLX", "12S", "00E"), ("00S", "FLX", "00E", "12S", "00E", "12E")),
    35: (("00S", "FLX", "04S", "FLX", "12S", "FLX"), ("00S", "FLX", "FLX", "12S", "FLX", "FLX")),
    36: (("00S", "FLX", "04S", "FLX", "12S"), ("00S", "FLX", "00E", "12S", "12E")),
    37: (("00S", "00E", "04S", "00E", "12S"), ("00S", "00E", "00E", "12S", "12E")),
    38: (("00S", "FLX", "04S", "FLX", "12S"), ("00S", "FLX", "FLX", "12S", "FLX")),
    39: (("00S", "FLX", "04S", "FLX"), ("00S", "FLX", "00E", "12S")),
    40: (("00S", "00E", "04S", "12S"), ("00S", "00E", "00E", "12E")),
    41: (("00S", "FLX", "04S", "FLX"), ("00S", "FLX", "FLX", "12S")),
}

# navigation data per ADKD: (word type, first bit, number of bits) of the
# 128-bit I/NAV words (ICD annex B)
ADKD_WORDS = {
    0: ((1, 6, 120), (2, 6, 120), (3, 6, 122), (4, 6, 120), (5, 6, 67)),   # 549 bits
    4: ((6, 6, 99), (10, 86, 42)),                                         # 141 bits
}
ADKD_WORDS[12] = ADKD_WORDS[0]


# ---------------------------------------------------------------------------
# bit strings ('0'/'1') ↔ bytes
# ---------------------------------------------------------------------------
def ibits(value: int, n: int) -> str:
    return format(value, f"0{n}b") if n else ""


def to_bytes(bits: str) -> bytes:
    """Bit string to bytes, zero-padded at the end (MSB first)."""
    if not bits:
        return b""
    bits = bits + "0" * (-len(bits) % 8)
    return int(bits, 2).to_bytes(len(bits) // 8, "big")


def from_bytes(data: bytes, n: Optional[int] = None) -> str:
    s = "".join(format(b, "08b") for b in data)
    return s if n is None else s[:n]


def trunc(n: int, data: bytes) -> str:
    """The n most significant bits."""
    return from_bytes(data, n)


def gst32(gst: int) -> str:
    """GST in seconds since the GST origin → WN (12 bits) ‖ TOW (20 bits)."""
    return ibits((gst // WEEK_S) % 4096, 12) + ibits(gst % WEEK_S, 20)


def gst_text(gst: int) -> str:
    return f"WN {gst // WEEK_S} TOW {gst % WEEK_S}"


# ---------------------------------------------------------------------------
# headers and DSM messages
# ---------------------------------------------------------------------------
def nma_header(byte: int) -> dict:
    return {"nmas": byte >> 6, "cid": (byte >> 4) & 3, "cpks": (byte >> 1) & 7,
            "nmas_text": NMAS[byte >> 6], "cpks_text": CPKS[(byte >> 1) & 7]}


def dsm_blocks(first_block: bytes, dsm_id: int) -> Optional[int]:
    """Number of blocks of a DSM, from the first 4 bits of block 0."""
    nb = first_block[0] >> 4
    if dsm_id < 12:
        return nb + 6 if 1 <= nb <= 8 else None
    return nb + 6 if 7 <= nb <= 10 else None


def parse_kroot(dsm: bytes, header: int) -> dict:
    """DSM-KROOT fields, the signed message M and the PDK check."""
    b = from_bytes(dsm)
    f = {"nbdk": int(b[0:4], 2), "pkid": int(b[4:8], 2), "cidkr": int(b[8:10], 2),
         "hf": int(b[12:14], 2), "mf": int(b[14:16], 2), "ks": int(b[16:20], 2),
         "ts": int(b[20:24], 2), "maclt": int(b[24:32], 2), "wn_k": int(b[36:48], 2),
         "towh_k": int(b[48:56], 2), "alpha": int(b[56:104], 2)}
    f["key_bits"] = KEY_SIZES[f["ks"]] if f["ks"] < len(KEY_SIZES) else None
    f["tag_bits"] = TAG_SIZES.get(f["ts"])
    f["gst0"] = f["wn_k"] * WEEK_S + f["towh_k"] * 3600
    lk = f["key_bits"] or 0
    f["kroot"] = to_bytes(b[104:104 + lk])
    sig_bits = 512                                   # ECDSA P-256 (P-521: 1056)
    f["signature"] = to_bytes(b[104 + lk:104 + lk + sig_bits])
    pdk = b[104 + lk + sig_bits:]
    f["message"] = to_bytes(ibits(header, 8) + b[8:104] + b[104:104 + lk])
    f["pdk_ok"] = bool(pdk) and \
        trunc(len(pdk), hashlib.sha256(f["message"] + f["signature"]).digest()) == pdk
    return f


def parse_pkr(dsm: bytes) -> dict:
    """DSM-PKR fields: Merkle tree nodes and the new public key."""
    b = from_bytes(dsm)
    f = {"nbdp": int(b[0:4], 2), "mid": int(b[4:8], 2),
         "itn": [to_bytes(b[8 + 256 * i:8 + 256 * (i + 1)]) for i in range(4)],
         "npkt": int(b[1032:1036], 2), "npkid": int(b[1036:1040], 2)}
    n = NPK_BITS.get(f["npkt"], 0)
    f["npk"] = to_bytes(b[1040:1040 + n])
    f["leaf"] = to_bytes(b[1032:1040 + n])
    f["pdp"] = b[1040 + n:]
    return f


def merkle_root(pkr: dict) -> bytes:
    node = hashlib.sha256(pkr["leaf"]).digest()
    for j, sib in enumerate(pkr["itn"]):
        node = hashlib.sha256(node + sib if not (pkr["mid"] >> j) & 1 else sib + node).digest()
    return node


def pdp_ok(pkr: dict, root: bytes) -> bool:
    p = pkr["pdp"]
    return bool(p) and trunc(len(p), hashlib.sha256(root + pkr["leaf"]).digest()) == p


# ---------------------------------------------------------------------------
# ECDSA P-256 verification (public data only – no secrets are handled)
# ---------------------------------------------------------------------------
_P = 2 ** 256 - 2 ** 224 + 2 ** 192 + 2 ** 96 - 1
_A = _P - 3
_B = 0x5AC635D8AA3A93E7B3EBBD55769886BC651D06B0CC53B0F63BCE3C3E27D2604B
_N = 0xFFFFFFFF00000000FFFFFFFFFFFFFFFFBCE6FAADA7179E84F3B9CAC2FC632551
_G = (0x6B17D1F2E12C4247F8BCE6E563A440F277037D812DEB33A0F4A13945D898C296,
      0x4FE342E2FE1A7F9B8EE7EB4A7C0F9E162BCE33576B315ECECBB6406837BF51F5)


def _add(p, q):
    if p is None:
        return q
    if q is None:
        return p
    if p[0] == q[0]:
        if (p[1] + q[1]) % _P == 0:
            return None
        lam = (3 * p[0] * p[0] + _A) * pow(2 * p[1], -1, _P) % _P
    else:
        lam = (q[1] - p[1]) * pow(q[0] - p[0], -1, _P) % _P
    x = (lam * lam - p[0] - q[0]) % _P
    return x, (lam * (p[0] - x) - p[1]) % _P


def _mul(k, p):
    r = None
    while k:
        if k & 1:
            r = _add(r, p)
        p = _add(p, p)
        k >>= 1
    return r


def p256_point(key: bytes) -> Optional[Tuple[int, int]]:
    """Public key point from the compressed (33 bytes) or uncompressed (65) form."""
    if len(key) == 65 and key[0] == 4:
        pt = int.from_bytes(key[1:33], "big"), int.from_bytes(key[33:], "big")
    elif len(key) == 33 and key[0] in (2, 3):
        x = int.from_bytes(key[1:], "big")
        y = pow((x ** 3 + _A * x + _B) % _P, (_P + 1) // 4, _P)
        if (y & 1) != (key[0] & 1):
            y = _P - y
        pt = x, y
    else:
        return None
    if (pt[1] ** 2 - pt[0] ** 3 - _A * pt[0] - _B) % _P:
        return None
    return pt


def ecdsa_p256_verify(key: bytes, message: bytes, signature: bytes) -> bool:
    q = p256_point(key)
    if q is None or len(signature) != 64:
        return False
    r, s = int.from_bytes(signature[:32], "big"), int.from_bytes(signature[32:], "big")
    if not (0 < r < _N and 0 < s < _N):
        return False
    e = int.from_bytes(hashlib.sha256(message).digest(), "big")
    w = pow(s, -1, _N)
    pt = _add(_mul(e * w % _N, _G), _mul(r * w % _N, q))
    return pt is not None and pt[0] % _N == r


_SPKI_P256 = bytes.fromhex("06082a8648ce3d030107034200")


def load_public_key(path: str) -> Tuple[Optional[int], bytes]:
    """(PKID or None, key) from a PEM certificate, a GSC XML file or a text
    file "PKID HEX". The key is searched for as an ECDSA P-256 point."""
    text = open(path, encoding="utf-8", errors="replace").read()
    pkid = None
    m = re.search(r"<PKID>\s*(\d+)\s*</PKID>", text) or re.search(r"PKID[_ ]?(\d+)", path)
    if m:
        pkid = int(m.group(1))
    for pem in re.findall(r"-----BEGIN CERTIFICATE-----(.*?)-----END CERTIFICATE-----",
                          text, re.S):
        der = base64.b64decode("".join(pem.split()))
        i = der.find(_SPKI_P256)
        if i >= 0:
            return pkid, der[i + len(_SPKI_P256):i + len(_SPKI_P256) + 65]
    m = re.search(r"<point>\s*([0-9A-Fa-f]{66}|[0-9A-Fa-f]{130})\s*</point>", text)
    hexes = [m.group(1)] if m else re.findall(r"\b(?:0x)?([0-9A-Fa-f]{130}|0[23][0-9A-Fa-f]{64})\b",
                                              text)
    parts = text.split()
    if pkid is None and len(parts) == 2 and parts[0].isdigit():
        pkid = int(parts[0])
    for h in hexes:
        key = bytes.fromhex(h)
        if p256_point(key):
            return pkid, key
    raise ValueError(f"no ECDSA P-256 public key found in {path}")


def load_merkle_root(path: str) -> bytes:
    """Merkle tree root (32 bytes) from a text file (hex) or the GSC XML file
    (the node with j = 4, i = 0)."""
    text = open(path, encoding="utf-8", errors="replace").read()
    m = re.search(r"<j>\s*4\s*</j>\s*<i>\s*0\s*</i>.*?([0-9A-Fa-f]{64})", text, re.S)
    if not m:
        m = re.search(r"\b(?:0x)?([0-9A-Fa-f]{64})\b", text)
    if not m:
        raise ValueError(f"no Merkle tree root found in {path}")
    return bytes.fromhex(m.group(1))


# ---------------------------------------------------------------------------
# TESLA chain, MACK, tags
# ---------------------------------------------------------------------------
def _hash(hf: int, data: bytes) -> bytes:
    return (hashlib.sha3_256 if hf == 2 else hashlib.sha256)(data).digest()


def mac(mf: int, key: bytes, message: bytes) -> bytes:
    if mf != 0:
        raise NotImplementedError("CMAC-AES is not supported")
    return hmac.new(key, message, hashlib.sha256).digest()


@dataclass
class Chain:
    """A TESLA chain from a DSM-KROOT."""
    params: dict
    signed: Optional[bool] = None      # None: no public key to check the signature
    keys: Dict[int, bytes] = field(default_factory=dict)    # verified, by index

    def __post_init__(self):
        self.keys.setdefault(0, self.params["kroot"])

    @property
    def lk(self) -> int:
        return self.params["key_bits"]

    @property
    def lt(self) -> int:
        return self.params["tag_bits"]

    def index(self, gst_sf: int) -> int:
        """Index of the key sent in the subframe starting at gst_sf."""
        return (gst_sf - self.params["gst0"]) // SUBFRAME_S + 1

    def gst_of(self, i: int) -> int:
        return self.params["gst0"] + SUBFRAME_S * (i - 1)

    def step(self, key: bytes, i: int) -> bytes:
        """K_{i-1} from K_i."""
        msg = key + to_bytes(gst32(self.gst_of(i - 1)) + ibits(self.params["alpha"], 48))
        return to_bytes(trunc(self.lk, _hash(self.params["hf"], msg)))

    def verify_key(self, key: bytes, i: int, max_steps: int = 20000) -> bool:
        """Check K_i against the nearest verified older key; remember it."""
        if i in self.keys:
            return self.keys[i] == key
        older = [j for j in self.keys if j < i]
        if not older or i - max(older) > max_steps:
            return False
        j = max(older)
        k = key
        for n in range(i, j, -1):
            k = self.step(k, n)
        if k != self.keys[j]:
            return False
        self.keys[i] = key
        return True


def parse_mack(bits: str, lk: int, lt: int) -> dict:
    nt = (480 - lk) // (lt + 16)
    tags = [(bits[:lt], None, 0, int(bits[lt + 12:lt + 16], 2))]   # Tag0: ADKD 0, PRND = PRNA
    p = lt + 16
    for _ in range(nt - 1):
        info = bits[p + lt:p + lt + 16]
        tags.append((bits[p:p + lt], int(info[:8], 2), int(info[8:12], 2), int(info[12:], 2)))
        p += lt + 16
    return {"tags": tags, "macseq": bits[lt:lt + 12], "key": to_bytes(bits[p:p + lk]),
            "infos": [bits[lt + 16 + j * (lt + 16) + lt:lt + 16 + j * (lt + 16) + lt + 16]
                      for j in range(nt - 1)]}


def navdata(adkd: int, words: Dict[int, str]) -> Optional[str]:
    """Navigation data bits of an ADKD from 128-bit words (as bit strings)."""
    out = ""
    for wt, start, n in ADKD_WORDS.get(adkd, ()):
        w = words.get(wt)
        if w is None:
            return None
        out += w[start:start + n]
    return out or None


def tag_message(prnd: Optional[int], prna: int, gst_sf: int, ctr: int, nmas: int,
                nav: str) -> bytes:
    head = "" if prnd is None else ibits(prnd, 8)
    return to_bytes(head + ibits(prna, 8) + gst32(gst_sf) + ibits(ctr, 8) + ibits(nmas, 2) + nav)


def tag_ok(chain: Chain, key: bytes, tag: str, prnd: Optional[int], prna: int, gst_sf: int,
           ctr: int, nmas: int, nav: str) -> bool:
    m = tag_message(prnd, prna, gst_sf, ctr, nmas, nav)
    return trunc(len(tag), mac(chain.params["mf"], key, m)) == tag


def macseq_ok(chain: Chain, key: bytes, mack: dict, prna: int, gst_sf: int,
              seq: Sequence[str]) -> bool:
    flex = "".join(mack["infos"][j - 1] for j, s in enumerate(seq) if s == "FLX" and j > 0)
    m = to_bytes(ibits(prna, 8) + gst32(gst_sf) + flex)
    return trunc(12, mac(chain.params["mf"], key, m)) == mack["macseq"]


# ---------------------------------------------------------------------------
# receiver: collects pages, checks keys and tags
# ---------------------------------------------------------------------------
@dataclass
class _Sub:
    osnma: List[Optional[int]] = field(default_factory=lambda: [None] * PAGES)
    done: bool = False


class Receiver:
    """Collects the OSNMA field and the words of every Galileo page and
    checks the TESLA keys and tags as soon as they are complete.

    add_page() takes the GST of the start of the page (even part) in seconds
    since the GST origin (week × 604800 + TOW). process() returns a list of
    messages; counters are in status().
    """

    KEEP_S = 900                       # words and pending tags kept for 15 minutes

    def __init__(self, public_keys: Optional[Dict[Optional[int], bytes]] = None,
                 merkle_root: Optional[bytes] = None, store: Optional[str] = None,
                 log: Optional[str] = None):
        """log: file to append every new page to (JSON lines: prn, gst, osnma,
        word) – to check the tags of a run again afterwards (replay_log)."""
        self.public_keys = dict(public_keys or {})
        self._log = open(log, "a", encoding="utf-8") if log else None
        self.merkle_root = merkle_root
        self.store = store                                  # JSON file for root keys
        self._kroot_raw: Dict[int, Tuple[int, bytes]] = {}  # cid → (NMA header, DSM)
        self._pkr_raw: Dict[int, bytes] = {}                # npkid → verified DSM-PKR
        self.alert = False                  # verified OSNMA alert message: do not use
        self._dirty = False
        self.subs: Dict[Tuple[int, int], _Sub] = {}         # (prn, gst_sf)
        self.words: Dict[Tuple[int, int], List[Tuple[int, str]]] = {}   # (prn, wt) → (gst, bits)
        self.blocks: Dict[int, Dict[int, bytes]] = {}       # DSM id → {bid: 13 bytes}
        self.dsm_done: Dict[int, bytes] = {}
        self.chains: Dict[int, Chain] = {}                  # by chain id
        self.raw_keys: Dict[Tuple[int, int], bytes] = {}    # (cid, gst_sf) → key, unverified
        self.pending: List[dict] = []
        self.header: Optional[dict] = None
        self.transmitting: set = set()
        self.n = {"tags_ok": 0, "tags_failed": 0, "keys_ok": 0, "keys_failed": 0,
                  "macseq_failed": 0, "sequence_failed": 0, "no_data": 0,
                  "sig_failed": 0, "tags_unhealthy": 0}
        self.authenticated: Dict[int, int] = {}             # prn → GST of the last ADKD0 tag ok
        self.tag_failed: Dict[int, int] = {}                # prn → GST of the last wrong tag
        self.tag_unhealthy: Dict[int, int] = {}             # … of a satellite out of service
        self.failures: List[str] = []
        self.latest = 0
        self.seen: Dict[int, int] = {}                      # prn → pages with CRC ok
        self._last_page: Dict[int, int] = {}
        self.notes: List[str] = self.load_chains() if store else []

    # -- input -------------------------------------------------------------
    def add_page(self, prn: int, gst: int, osnma: int, word: Optional[str],
                 crc_ok: bool) -> None:
        if not crc_ok:
            return
        gst = int(round(gst))
        self.latest = max(self.latest, gst)
        if gst > self._last_page.get(prn, -1):           # live mode feeds pages again
            self._last_page[prn] = gst
            self.seen[prn] = self.seen.get(prn, 0) + 1
            if self._log is not None:
                self._log.write(json.dumps({"prn": prn, "gst": gst, "osnma": int(osnma),
                                            "word": word}) + "\n")
                self._log.flush()
        if word is not None:
            wt = int(word[:6], 2)
            if wt in (1, 2, 3, 4, 5, 6, 10):
                lst = self.words.setdefault((prn, wt), [])
                if not lst or lst[-1][0] < gst:
                    lst.append((gst, word))
                while lst and lst[0][0] < gst - self.KEEP_S:
                    lst.pop(0)
        sf = (gst - 1) // SUBFRAME_S * SUBFRAME_S       # E1 pages begin at odd seconds
        k = (gst - 1 - sf) // 2
        sub = self.subs.setdefault((prn, sf), _Sub())
        if not sub.done:
            sub.osnma[k] = osnma

    # -- processing --------------------------------------------------------
    def process(self) -> List[str]:
        msgs: List[str] = []
        for key in sorted(self.subs, key=lambda x: (x[1], x[0])):
            sub = self.subs[key]
            if sub.done:
                continue
            if None in sub.osnma:
                if key[1] + 2 * SUBFRAME_S < self.latest:   # will not be completed
                    sub.done = True
                continue
            sub.done = True
            msgs += self._subframe(key[0], key[1], sub.osnma)
        msgs += self._check_pending()
        msgs += self._check_pending()       # MACKs held back until the root key arrived
        for key in [k for k in self.subs if k[1] < self.latest - self.KEEP_S]:
            del self.subs[key]
        if self.notes:                      # stored root keys: reported once
            msgs = self.notes + msgs
            self.notes = []
        if self._dirty and (self.latest - getattr(self, "_saved_at", -10 ** 9) >= 60
                            or any(m.startswith("TESLA root key") for m in msgs)):
            self.save_chains()
            self._saved_at = self.latest
        return msgs

    def _subframe(self, prn: int, sf: int, fields: List[int]) -> List[str]:
        msgs: List[str] = []
        hk = "".join(ibits(f >> 32, 8) for f in fields)
        mk = "".join(ibits(f & 0xFFFFFFFF, 32) for f in fields)
        if not int(hk[:8], 2):
            return msgs                                  # no OSNMA from this satellite
        h = nma_header(int(hk[:8], 2))
        if prn not in self.transmitting:
            self.transmitting.add(prn)
            msgs.append(f"E{prn:02d} transmits OSNMA ({h['nmas_text']}, chain {h['cid']}, "
                        f"{h['cpks_text']})")
        self.header = h
        dsm_id, bid = int(hk[8:12], 2), int(hk[12:16], 2)
        self.blocks.setdefault(dsm_id, {})[bid] = to_bytes(hk[16:120])
        msgs += self._dsm(dsm_id, int(hk[:8], 2))
        if h["nmas"] == 3:
            return msgs + [f"E{prn:02d}: NMA status \"don't use\" – OSNMA data ignored"]
        chain = self.chains.get(h["cid"])
        if chain is None:
            self.pending.append({"prn": prn, "sf": sf, "mack": mk, "cid": h["cid"],
                                 "nmas": h["nmas"], "parsed": False})
            return msgs
        msgs += self._mack(prn, sf, mk, chain, h)
        return msgs

    def _dsm(self, dsm_id: int, header: int) -> List[str]:
        blocks = self.blocks[dsm_id]
        if 0 not in blocks:
            return []
        nb = dsm_blocks(blocks[0], dsm_id)
        if nb is None or any(i not in blocks for i in range(nb)):
            return []
        data = b"".join(blocks[i] for i in range(nb))
        del self.blocks[dsm_id]
        if self.dsm_done.get(dsm_id) == data:
            return []
        self.dsm_done[dsm_id] = data
        if dsm_id >= 12:
            return self._pkr(data)
        f = parse_kroot(data, header)
        txt = (f"TESLA root key received (DSM-KROOT {dsm_id}, chain {f['cidkr']}, "
               f"{HF.get(f['hf'], '?')}, {MF.get(f['mf'], '?')}, key {f['key_bits']} bits, "
               f"tag {f['tag_bits']} bits, MACLT {f['maclt']}, from {gst_text(f['gst0'])})")
        if not f["pdk_ok"]:
            return [txt + " – padding check failed, discarded"]
        if f["mf"] != 0 or f["key_bits"] is None or f["tag_bits"] is None:
            return [txt + " – configuration not supported"]
        key = self.public_keys.get(f["pkid"], self.public_keys.get(None))
        signed = None if key is None else ecdsa_p256_verify(key, f["message"], f["signature"])
        if signed is False:
            self.n["sig_failed"] += 1
            self.failures.append(f"signature of the TESLA root key (PKID {f['pkid']}) wrong")
            return [txt + f" – signature WRONG (public key {f['pkid']}), discarded"]
        old = self.chains.get(f["cidkr"])
        if old is not None and old.params["kroot"] == f["kroot"]:
            if signed and not old.signed:
                old.signed = True
                return [f"TESLA root key of chain {f['cidkr']}: signature verified"]
            return []
        if old is not None and old.params["gst0"] > f["gst0"] and old.signed is not False:
            return [txt + " – older than the chain already known, not used"]
        self.chains[f["cidkr"]] = Chain(f, signed)
        self._kroot_raw[f["cidkr"]] = (header, data)
        self._dirty = True
        return [txt + (" – signature verified" if signed else
                       f" – signature not checked (no public key {f['pkid']})")]

    # -- stored root keys ----------------------------------------------------
    def load_chains(self) -> List[str]:
        """TESLA chains of earlier runs from the store file. Each one is checked
        again like a received DSM-KROOT (padding, signature if a public key is
        there); its newest verified key is checked against the root and then
        serves as the starting point, so the keys and tags of a new run can be
        checked at once instead of after the 4–14 minutes for a DSM-KROOT."""
        import json
        import os
        if not self.store or not os.path.isfile(self.store):
            return []
        try:
            with open(self.store) as fh:
                content = json.load(fh)
            entries = content.get("chains", [])
            pkrs = content.get("public_keys", [])
        except (OSError, ValueError, AttributeError) as e:
            return [f"stored TESLA root keys not readable: {e}"]
        notes = []
        for h in pkrs:                      # public keys from DSM-PKR, checked again
            try:
                notes += self._pkr(bytes.fromhex(h), stored=True)
            except (ValueError, TypeError, IndexError):
                notes.append("stored public key damaged – ignored")
        for e in entries:
            try:
                header, data = int(e["header"]), bytes.fromhex(e["dsm"])
                f = parse_kroot(data, header)
                anchor_i, anchor = int(e["index"]), bytes.fromhex(e["key"])
            except (KeyError, ValueError, IndexError, TypeError):
                notes.append("stored TESLA root key damaged – ignored")
                continue
            if not f["pdk_ok"] or f["mf"] != 0 or f["key_bits"] is None:
                continue
            key = self.public_keys.get(f["pkid"], self.public_keys.get(None))
            signed = None if key is None else \
                ecdsa_p256_verify(key, f["message"], f["signature"])
            if signed is False:
                notes.append(f"stored TESLA root key of chain {f['cidkr']}: signature "
                             f"WRONG – ignored")
                continue
            chain = Chain(f, signed)
            if anchor_i > 0 and not chain.verify_key(anchor, anchor_i):
                notes.append(f"stored TESLA key of chain {f['cidkr']} does not belong to "
                             f"its root – only the root key is used")
            self.chains[f["cidkr"]] = chain
            self._kroot_raw[f["cidkr"]] = (header, data)
            newest = max(chain.keys)
            notes.append(f"TESLA root key of chain {f['cidkr']} from an earlier run "
                         f"(root {gst_text(f['gst0'])}, newest key "
                         f"{gst_text(chain.gst_of(newest))}"
                         + (", signature verified)" if signed else ", signature not checked)"))
        return notes

    def save_chains(self) -> None:
        """Write root key and newest verified key of every chain (if changed)."""
        import json
        import os
        if not self.store or not self._dirty:
            return
        entries = []
        for cid, chain in sorted(self.chains.items()):
            if cid not in self._kroot_raw:
                continue
            header, data = self._kroot_raw[cid]
            i = max(chain.keys)
            entries.append({"header": header, "dsm": data.hex(), "index": i,
                            "key": chain.keys[i].hex(), "gst": chain.gst_of(i),
                            "signed": chain.signed})
        try:
            os.makedirs(os.path.dirname(self.store) or ".", exist_ok=True)
            tmp = self.store + ".tmp"
            with open(tmp, "w") as fh:
                json.dump({"chains": entries,
                           "public_keys": [d.hex() for _, d in sorted(self._pkr_raw.items())]},
                          fh, indent=1)
            os.replace(tmp, self.store)
            self._dirty = False
        except OSError:
            pass

    def _pkr(self, data: bytes, stored: bool = False) -> List[str]:
        """DSM-PKR: a new public key (or the OSNMA alert message), checked with
        the Merkle tree root from the GSC. Only a verified key is used."""
        f = parse_pkr(data)
        oam = f["npkt"] == 4
        txt = ("OSNMA alert message received (DSM-PKR)" if oam else
               f"public key {f['npkid']} received (DSM-PKR, {NPKT.get(f['npkt'], 'unknown type')})")
        if stored:
            txt = f"public key {f['npkid']} from an earlier run"
        if self.merkle_root is None:
            return [txt + " – not checked (no Merkle tree root)"]
        root = merkle_root(f)
        if root != self.merkle_root or (not oam and not pdp_ok(f, root)):
            if stored:
                return [txt + " – does not fit the Merkle tree, ignored"]
            self.n["sig_failed"] += 1
            self.failures.append(f"public key {f['npkid']} does not fit the Merkle tree")
            return [txt + " – does NOT fit the Merkle tree, discarded"]
        if oam:
            self.alert = True
            self.authenticated.clear()
            return [txt + " – verified with the Merkle tree: the Galileo operator says "
                    "OSNMA must not be used at the moment"]
        if f["npkt"] != 1:
            return [txt + " – verified, but this key type is not supported"]
        new = self.public_keys.get(f["npkid"]) != f["npk"]
        self.public_keys[f["npkid"]] = f["npk"]
        if self._pkr_raw.get(f["npkid"]) != data:
            self._pkr_raw[f["npkid"]] = data
            self._dirty = True
        msgs = [txt + " – verified with the Merkle tree"] if new or not stored else []
        # root keys that were waiting for this key
        for cid, (header, raw) in self._kroot_raw.items():
            chain = self.chains.get(cid)
            g = parse_kroot(raw, header)
            if chain is not None and not chain.signed and g["pkid"] == f["npkid"]:
                if ecdsa_p256_verify(f["npk"], g["message"], g["signature"]):
                    chain.signed = True
                    self._dirty = True
                    msgs.append(f"TESLA root key of chain {cid}: signature verified "
                                f"with public key {f['npkid']}")
        return msgs

    def _mack(self, prn: int, sf: int, mk: str, chain: Chain, h: dict) -> List[str]:
        msgs: List[str] = []
        mack = parse_mack(mk, chain.lk, chain.lt)
        i = chain.index(sf)
        if i >= 1:
            if chain.verify_key(mack["key"], i):
                self.n["keys_ok"] += 1
                self._dirty = True
            else:
                old = self.raw_keys.get((h["cid"], sf))
                if old is None or old != mack["key"]:
                    self.n["keys_failed"] += 1
                    self.failures.append(f"TESLA key of {gst_text(sf)} (E{prn:02d}) wrong")
                    msgs.append(f"E{prn:02d}: TESLA key of {gst_text(sf)} does NOT belong "
                                f"to the chain")
            self.raw_keys[(h["cid"], sf)] = mack["key"]
        self.pending.append({"prn": prn, "sf": sf, "mack": mk, "cid": h["cid"],
                             "nmas": h["nmas"], "parsed": True})
        return msgs

    def _words_at(self, prn: int, adkd: int, until: int) -> Optional[Dict[int, str]]:
        """Newest words of a satellite received up to the end of a subframe;
        words 1–4 with the same IODnav."""
        out: Dict[int, str] = {}
        wts = [w for w, _, _ in ADKD_WORDS[adkd]]
        for wt in wts:
            lst = [x for x in self.words.get((prn, wt), []) if until - 600 <= x[0] <= until]
            if not lst:
                return None
            out[wt] = lst[-1][1]
        if adkd in (0, 12):
            iod = out[1][6:16]
            for wt in (2, 3, 4):
                if out[wt][6:16] != iod:
                    lst = [x for x in self.words.get((prn, wt), [])
                           if x[0] <= until and x[1][6:16] == iod]
                    if not lst:
                        return None
                    out[wt] = lst[-1][1]
        return out

    def _check_pending(self) -> List[str]:
        msgs: List[str] = []
        todo, self.pending = self.pending, []
        for p in todo:
            chain = self.chains.get(p["cid"])
            if chain is None:
                if p["sf"] > self.latest - self.KEEP_S:
                    self.pending.append(p)
                continue
            if not p["parsed"]:
                msgs += self._mack(p["prn"], p["sf"], p["mack"], chain,
                                   {"cid": p["cid"], "nmas": p["nmas"]})   # queues it again
                continue
            done, m = self._tags(p, chain)
            msgs += m
            if not done and p["sf"] > self.latest - self.KEEP_S:
                self.pending.append(p)
        return msgs

    def _tags(self, p: dict, chain: Chain) -> Tuple[bool, List[str]]:
        """Check the tags of one MACK once their keys are known; (done, messages)."""
        prna, sf = p["prn"], p["sf"]
        i = chain.index(sf)
        mack = parse_mack(p["mack"], chain.lk, chain.lt)
        seq = None
        if chain.params["maclt"] in MACLT:
            seq = MACLT[chain.params["maclt"]][(sf // SUBFRAME_S) % 2]
            if len(seq) != len(mack["tags"]):
                seq = None
        # Tag0, ADKD 0/4 and the MACSEQ need the key of the next subframe, ADKD 12
        # (slow MAC) the one ten subframes later: each tag is checked as soon as
        # its key is there, the MACK waits only for the missing ones
        if i + 1 not in chain.keys:
            return False, []
        msgs: List[str] = []
        checked = p.setdefault("checked", set())
        waiting = False
        if "flx_ok" not in p:
            p["flx_ok"] = None
            if seq is not None and "FLX" in seq:
                p["flx_ok"] = macseq_ok(chain, chain.keys[i + 1], mack, prna, sf, seq)
                if not p["flx_ok"]:
                    self.n["macseq_failed"] += 1
        flx_ok = p["flx_ok"]
        for ctr, (tag, prnd, adkd, cop) in enumerate(mack["tags"], start=1):
            if ctr in checked:
                continue
            if adkd == 12 and i + 11 not in chain.keys:
                waiting = True
                continue
            checked.add(ctr)
            if ctr > 1 and (prnd is None or cop == 0):
                continue
            target = prna if ctr == 1 else prnd
            if seq is not None:
                slot = seq[ctr - 1]
                if slot == "FLX":
                    if not flx_ok:
                        continue
                elif int(slot[:2]) != adkd or (slot[2] == "S") != (target == prna):
                    self.n["sequence_failed"] += 1
                    continue
            if adkd not in ADKD_WORDS or not 1 <= target <= 36:
                continue
            k = chain.keys.get(i + 11 if adkd == 12 else i + 1)
            words = self._words_at(target, adkd, sf - 1)
            if words is None:
                self.n["no_data"] += 1
                continue
            nav = navdata(adkd, {wt: w for wt, w in words.items()})
            ok = tag_ok(chain, k, tag, None if ctr == 1 else prnd, prna, sf, ctr,
                        p["nmas"], nav)
            if ok:
                self.n["tags_ok"] += 1
                if adkd == 0 and not self.alert:
                    first = target not in self.authenticated
                    self.authenticated[target] = sf
                    if first:
                        msgs.append(f"E{target:02d}: ephemeris and clock authenticated "
                                    f"(tag of E{prna:02d}, {gst_text(sf)})")
            elif adkd in (0, 12) and e1b_health(words[5]):
                # the satellite flags itself out of service (E1-B health): its tags
                # do not match the data it sends (E14, two 60-min live runs, no
                # combination of its words or health bits matches) – a note, it is
                # not used anyway
                self.n["tags_unhealthy"] += 1
                if target not in self.tag_unhealthy:
                    msgs.append(f"E{target:02d}: tag ADKD{adkd} does not match – the "
                                f"satellite flags itself out of service, not used "
                                f"(no finding)")
                self.tag_unhealthy[target] = sf
            else:
                self.n["tags_failed"] += 1
                self.tag_failed[target] = sf
                self.failures.append(f"tag ADKD{adkd} for E{target:02d} from E{prna:02d}, "
                                     f"{gst_text(sf)}")
                msgs.append(f"E{target:02d}: tag ADKD{adkd} from E{prna:02d} ({gst_text(sf)}) "
                            f"does NOT match the navigation data")
        return not waiting, msgs

    # -- output ------------------------------------------------------------
    def time_check(self, local_gst: Optional[float]) -> Optional[float]:
        """Difference GST of the signal − independent clock [s]. OSNMA needs it
        below 15 s (the receiver must get each tag before its key is out)."""
        if local_gst is None or not self.latest:
            return None
        return self.latest - local_gst

    def status(self) -> dict:
        chain = self.chains.get(self.header["cid"]) if self.header else None
        return {"transmitting": sorted(self.transmitting),
                "header": self.header,
                "root_key": None if chain is None else
                ("signed" if chain.signed else "unchecked"),
                "authenticated": sorted(self.authenticated),
                "alert": self.alert,
                "counts": dict(self.n),
                "failures": list(self.failures[-10:]),
                "dsm_blocks": {d: sorted(b) for d, b in self.blocks.items()}}

    def label(self, prn: int, hold_s: int = 600) -> str:
        """Short OSNMA state of one Galileo satellite for tables: "wrong tag",
        "authenticated" (ephemeris/clock tag ok within hold_s), "OSNMA" (sends
        OSNMA, nothing verified yet) or ""."""
        now = self.latest
        if self.alert and prn in self.transmitting:
            return "alert"
        if now - self.tag_failed.get(prn, -10 ** 9) <= hold_s:
            return "wrong tag"
        if now - self.authenticated.get(prn, -10 ** 9) <= hold_s:
            return "authenticated"
        if now - self.tag_unhealthy.get(prn, -10 ** 9) <= hold_s:
            return "out of service"
        return "OSNMA" if prn in self.transmitting else ""

    def summary(self) -> str:
        s = self.status()
        if self.alert:
            return ("OSNMA ALERT MESSAGE from the Galileo operator: authentication must not "
                    "be used at the moment")
        if not s["transmitting"]:
            if not self.seen:
                return "no OSNMA data received (no Galileo pages with time)"
            sats = ", ".join(f"E{p:02d}" for p in sorted(self.seen))
            return (f"no OSNMA data: the OSNMA field is empty in all "
                    f"{sum(self.seen.values())} pages of {sats} – these satellites do not "
                    f"transmit OSNMA at the moment")
        if s["root_key"] is None:
            got = ", ".join(f"DSM {d}: {len(b)} blocks" for d, b in s["dsm_blocks"].items())
            return ("OSNMA from " + ", ".join(f"E{p:02d}" for p in s["transmitting"]) +
                    f"; TESLA root key not yet complete ({got or 'no blocks'})")
        c = s["counts"]
        auth = ", ".join(f"E{p:02d}" for p in s["authenticated"]) or "none"
        out = (f"root key {s['root_key']}; keys {c['keys_ok']} ok / {c['keys_failed']} wrong; "
               f"tags {c['tags_ok']} ok / {c['tags_failed']} wrong; authenticated: {auth}")
        if c["tags_unhealthy"]:
            sats = ", ".join(f"E{p:02d}" for p in sorted(self.tag_unhealthy))
            out += (f"; {c['tags_unhealthy']} tag(s) of {sats} (out of service) do not "
                    f"match – not used, no finding")
        return out


def feed_channels(rx: Receiver, channels) -> None:
    """Feed decoded I/NAV channels (inav.InavChannel) into the receiver."""
    for ch in channels:
        if ch.week is None:
            continue
        for p in ch.pages:
            if p.tow_s is None or p.word is None:
                continue
            gst = ch.week * WEEK_S + int(round(p.tow_s))
            rx.add_page(ch.prn, gst, p.osnma, "".join(map(str, p.word)), p.crc_ok)


ENV = "GNSSLAB_OSNMA_DIR"


STORE_NAME = "tesla_chains.json"     # root keys of earlier runs, in the OSNMA folder


def default_dir() -> str:
    """Folder for the files from the GSC OSNMA server (public key, Merkle tree)."""
    import os
    if os.environ.get(ENV):
        return os.environ[ENV]
    from .live import _cache_dir
    return os.path.join(_cache_dir("GNSS-Lab", "gnsslab"), "osnma")


README_NAME = "README"               # no .txt: text files are read as keys
README_TEXT = """GNSS-Lab – OSNMA folder

Put the cryptographic material of Galileo OSNMA here:

  * the public key (OSNMA_PublicKey_*.xml or a .crt/.pem certificate)
  * the Merkle tree (OSNMA_MerkleTree_*.xml)

Both come from the European GNSS Service Centre (GSC): register at
https://www.gsc-europa.eu, then GSC Products → OSNMA. GNSS-Lab reads every
file in this folder at the start of a run. Without a public key the TESLA root
key is only checked for consistency, not for its signature.

GNSS-Lab also keeps the root keys of earlier runs here (tesla_chains.json).
"""


def ensure_dir(folder: Optional[str] = None) -> str:
    """Creates the OSNMA folder (default: in the cache folder) with a short
    README, so that the user finds where the GSC files belong."""
    import os
    folder = folder or default_dir()
    try:
        os.makedirs(folder, exist_ok=True)
        readme = os.path.join(folder, README_NAME)
        if not os.path.exists(readme):
            with open(readme, "w", encoding="utf-8") as fh:
                fh.write(README_TEXT)
    except OSError:
        pass                              # read-only location: work without the folder
    return folder


def load_material(folder: Optional[str] = None) -> Tuple[dict, List[str]]:
    """Public keys and Merkle tree root from the files in a folder:
    ({"public_keys": …, "merkle_root": …}, notes). The default folder is created
    when missing; a missing folder given explicitly yields nothing."""
    import os
    if not folder:
        folder = ensure_dir()
    out: dict = {"public_keys": {}, "merkle_root": None,
                 "store": os.path.join(folder, STORE_NAME)}
    notes: List[str] = []
    if not os.path.isdir(folder):
        return out, notes
    for name in sorted(os.listdir(folder)):
        path = os.path.join(folder, name)
        low = name.lower()
        if (low.endswith((".md5", ".crl", ".p256")) or name in (README_NAME, STORE_NAME)
                or not os.path.isfile(path)):
            continue
        try:
            if "merkle" in low and low.endswith((".xml", ".txt")):
                out["merkle_root"] = load_merkle_root(path)
                notes.append(f"Merkle tree root from {name}")
            elif "publickey" in low.replace("_", "") or low.endswith((".crt", ".pem", ".txt")):
                pkid, key = load_public_key(path)
                out["public_keys"][pkid] = key
                notes.append(f"public key {pkid if pkid is not None else '?'} from {name}")
        except (OSError, ValueError) as e:
            notes.append(f"{name}: {e}")
    return out, notes


def e1b_health(word5: str) -> int:
    """E1-B signal health status (0 = ok, 1 out of service, 2 will be, 3 in test)
    from word type 5 (bits 69–70 of the 128-bit word)."""
    return int(word5[69:71], 2)


def replay_log(path: str, **material) -> Tuple["Receiver", List[str]]:
    """Feed a page log (Receiver(log=…)) to a new receiver: (receiver, messages).
    material: public_keys, merkle_root as from load_material."""
    rx = Receiver(**{k: v for k, v in material.items() if k in ("public_keys", "merkle_root")})
    msgs: List[str] = []
    last_sf = None
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            p = json.loads(line)
            rx.add_page(int(p["prn"]), int(p["gst"]), int(p["osnma"]), p.get("word"), True)
            sf = (int(p["gst"]) - 1) // SUBFRAME_S
            if sf != last_sf:
                msgs += rx.process()
                last_sf = sf
    msgs += rx.process()
    return rx, msgs


def gst_now(unix_time: float, leap_s: float = 18.0) -> int:
    """GST (seconds since the GST origin) of a computer clock time."""
    return int(unix_time - 315964800 + leap_s) - 1024 * WEEK_S
