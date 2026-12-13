"""OSNMA against the test vectors of the OSNMA Receiver Guidelines 1.3, annex A."""

import pytest

from gnsslab import osnma as on

HEADER = 0b10000010
DSM_KROOT = bytes.fromhex(
    "2210492204E060610BDF26D77B5BF8C9CBFCF70422081475FD445DF0FFF8CD88299FA4605"
    "800207BFEBEAC55024053F30F7C69B35C15E60800AC3B6FE3ED0639952F7B028D8686744596"
    "1FFE94FB226BFF7006E0C451EE3F8728C177FB5E130DA4B44BBE7EC29522")
PUBLIC_KEY = bytes.fromhex(
    "0403B2CE64BC207BDD8BC4DF859187FCB686320D63FFA091410FC158FBB77980EA8"
    "8684D918CF027288EBCB3F38AFC73E0A0B90EDA28D0F31019C8374F07574749")
DSM_PKR = bytes.fromhex(
    "717CBE05D9970CFC9E22D0A43A340EF557624453A2E821AADEAC989C405D78BA069"
    "56380BAB0D2C939EC6208151040CCFFCF1FB7156178FD1255BA0AECAAA253F7407B6C"
    "5DD4DF059FF8789474061301E1C34881DB7A367A913A3674300E21EAB124EF508389B"
    "7D446C3E2ECE8D459FBBD3239A794906F5B1F92469C640164FD87120303B2CE64BC20"
    "7BDD8BC4DF859187FCB686320D63FFA091410FC158FBB77980EAB8884C0D33D6")
MERKLE_ROOT = bytes.fromhex("A10C440F3AA62453526DB4AF76DF8D9410D35D8277397D7053C700D192702B0D")
WN = 1248
K2 = bytes.fromhex("2DC3A3CDB117FAADB83B5F0B6FEA88EB")
K3 = bytes.fromhex("2E9C651C410CFF23D370497D28AB4B14")
K4 = bytes.fromhex("69C00AA7364237A65EBF006AD8DDBC73")
K14 = bytes.fromhex("ED2B77AAED7B633B58A69551FC388421")
MACK_345630 = ("4DA9D1D763DE4FDE4439ED5A180F765C4FFE3D1B0FE7025D4D0A02CF4947DAFF180"
               "C0F97FF3ABD2312C42DC3A3CDB117FAADB83B5F0B6FEA88EB0000")
MACK_345660 = ("E37BC4F858B08F0726A9000C12057BB238C883024FC8FB247323050F91F230FE4D0"
               "2CF2F1C4D28C1220F2E9C651C410CFF23D370497D28AB4B140000")
# E1-B page parts of E02, WN 1248, TOW 345631 … 345660 (120 bits each)
PARTS = """020EB72D6AB6C9DEBDBF3C87EE63C0 BDFA60936A7475EAAAAA7085944100
040E82001A000E5910006D31F00000 A68070D8F793F7AAAAAA68A91DCAC0
06FFFFFFFF0000011248E089E24A80 8C46B2510E7B56AAAAAA7A56FF0BC0
09A23A5555555555552A0110156B40 85F48E4603DD972AAAAA7B8D5E4100
0AADC96FE3DEC7FDC7FFF0FFBDFF00 A6083B13FF8F46EAAAAA723127CAC0
125A95F82358E0521768C7435B86C0 871C9883F9C0976AAAAA5A59088BC0
148BB93DF4BB237D30163105D10840 851E42134280B3EAAAAA6CFB898100
1010D97DB7D45ADCB5A831D98C00C0 9990055251F6BFEAAAAA6F7FCF0AC0
009555555555555555555555538140 918BC4060303E5EAAAAA7BD6FCCBC0
009555555555555555555555538140 918C503FCEAF48EAAAAA63697AC100
010E96441475A496001DACFBAA0500 86FCF304B10B70EAAAAA44E2740AC0
030EBFF0DC080EC363843AC5344440 A39AFFE8F36C45EAAAAA7BD4640BC0
0554A02C22607F7FC009C0A8C6EA80 AAAAB3FEAB6E0EEAAAAA754D4B0100
009555555555555555555555538140 918E47D7C2DBFAAAAAAA4A4B4DCAC0
1010D97DB7D45ADCB5A831D98C00C0 99902DE23AC0002AAAAA5EC4050BC0""".split()


def pages():
    """(word bits, OSNMA field) per page."""
    out = []
    for even, odd in zip(PARTS[::2], PARTS[1::2]):
        e, o = on.from_bytes(bytes.fromhex(even)), on.from_bytes(bytes.fromhex(odd))
        out.append((e[2:114] + o[2:18], int(o[18:58], 2)))
    return out


def kroot_chain():
    f = on.parse_kroot(DSM_KROOT, HEADER)
    return on.Chain(f, on.ecdsa_p256_verify(PUBLIC_KEY, f["message"], f["signature"]))


def test_nma_header():
    h = on.nma_header(HEADER)
    assert (h["nmas_text"], h["cid"], h["cpks_text"]) == ("operational", 0, "nominal")


def test_dsm_kroot_fields_and_signature():
    f = on.parse_kroot(DSM_KROOT, HEADER)
    assert on.dsm_blocks(DSM_KROOT[:13], 2) == 8
    assert (f["pkid"], f["cidkr"], f["hf"], f["mf"]) == (2, 0, 0, 0)
    assert (f["key_bits"], f["tag_bits"], f["maclt"]) == (128, 40, 34)
    assert (f["wn_k"], f["towh_k"], f["alpha"]) == (1248, 96, 0x610BDF26D77B)
    assert f["kroot"].hex().upper() == "5BF8C9CBFCF70422081475FD445DF0FF"
    assert f["message"].hex().upper() == \
        "8210492204E060610BDF26D77B5BF8C9CBFCF70422081475FD445DF0FF"
    assert f["pdk_ok"]
    assert on.ecdsa_p256_verify(PUBLIC_KEY, f["message"], f["signature"])
    compressed = bytes([2 + (PUBLIC_KEY[-1] & 1)]) + PUBLIC_KEY[1:33]
    assert on.ecdsa_p256_verify(compressed, f["message"], f["signature"])
    bad = bytearray(f["message"])
    bad[5] ^= 1
    assert not on.ecdsa_p256_verify(PUBLIC_KEY, bytes(bad), f["signature"])


def test_dsm_pkr_merkle_tree():
    f = on.parse_pkr(DSM_PKR)
    assert (f["nbdp"], f["mid"], f["npkt"], f["npkid"]) == (7, 1, 1, 2)
    assert on.dsm_blocks(DSM_PKR[:13], 12) == 13
    assert f["npk"].hex().upper() == \
        "0303B2CE64BC207BDD8BC4DF859187FCB686320D63FFA091410FC158FBB77980EA"
    assert on.merkle_root(f) == MERKLE_ROOT
    assert on.pdp_ok(f, MERKLE_ROOT)
    # the key from the DSM-PKR is the one that signed the DSM-KROOT
    k = on.parse_kroot(DSM_KROOT, HEADER)
    assert on.ecdsa_p256_verify(f["npk"], k["message"], k["signature"])


def test_tesla_chain():
    c = kroot_chain()
    assert c.signed
    assert c.index(WN * on.WEEK_S + 345630) == 2
    assert c.step(K2, 2).hex().upper() == "EFF999040E19B570835060BEBD23ED92"
    assert c.verify_key(K2, 2)
    assert c.verify_key(K3, 3) and c.verify_key(K14, 14)
    assert not c.verify_key(bytes(16), 15)


def test_osnma_field_of_the_pages():
    mack = "".join(on.ibits(f & 0xFFFFFFFF, 32) for _, f in pages())
    assert on.to_bytes(mack).hex().upper() == MACK_345630


def test_mack_and_tags():
    c = kroot_chain()
    c.keys.update({4: K4, 14: K14})
    gst = WN * on.WEEK_S + 345660
    m = on.parse_mack(on.from_bytes(bytes.fromhex(MACK_345660)), 128, 40)
    assert [(t[1], t[2], t[3]) for t in m["tags"]] == [
        (None, 0, 15), (0x12, 0, 5), (2, 4, 15), (5, 0, 15), (2, 12, 15), (0x22, 0, 15)]
    assert m["key"] == K3
    seq = on.MACLT[34][(gst // 30) % 2]
    assert on.macseq_ok(c, K4, m, 2, gst, seq)
    words = {int(w[:6], 2): w for w, _ in pages()}
    nav0 = on.navdata(0, words)
    assert len(nav0) == 549
    assert on.to_bytes(nav0).hex().upper().startswith("0E96441475A496001DACFBAA0506FC")
    assert on.tag_ok(c, K4, m["tags"][0][0], None, 2, gst, 1, 2, nav0)
    assert on.tag_ok(c, K4, m["tags"][2][0], 2, 2, gst, 3, 2, on.navdata(4, words))
    assert on.tag_ok(c, K14, m["tags"][4][0], 2, 2, gst, 5, 2, on.navdata(12, words))
    wrong = nav0[:100] + ("1" if nav0[100] == "0" else "0") + nav0[101:]
    assert not on.tag_ok(c, K4, m["tags"][0][0], None, 2, gst, 1, 2, wrong)


def test_receiver_authenticates_e02():
    rx = on.Receiver()
    rx.chains[0] = kroot_chain()
    rx.chains[0].keys.update({14: K14})
    rx.transmitting.add(2)
    rx.header = on.nma_header(HEADER)
    t0 = WN * on.WEEK_S + 345630
    for k, (word, _) in enumerate(pages()):
        rx.add_page(2, t0 + 1 + 2 * k, 0, word, True)
    # MACK of the next subframe, then the subframe after it with key K4
    p = {"prn": 2, "sf": t0 + 30, "mack": on.from_bytes(bytes.fromhex(MACK_345660)),
         "cid": 0, "nmas": 2, "parsed": True}
    rx.latest = t0 + 90
    rx.pending.append(p)
    assert rx._check_pending() == []          # K4 not known yet
    assert rx.chains[0].verify_key(K4, 4)
    msgs = rx._check_pending()
    assert any("E02: ephemeris and clock authenticated" in m for m in msgs)
    assert rx.n["tags_failed"] == 0 and rx.n["tags_ok"] >= 3
    assert 2 in rx.status()["authenticated"]
    assert rx.label(2) == "authenticated" and rx.label(5) == ""
    rx.tag_failed[2] = t0 + 30
    assert rx.label(2) == "wrong tag"                   # a failure wins


def test_receiver_collects_dsm_blocks():
    rx = on.Receiver(public_keys={2: PUBLIC_KEY})
    msgs = []
    blocks = [DSM_KROOT[13 * i:13 * (i + 1)] for i in range(8)]
    for i, blk in enumerate(blocks):
        hk = on.ibits(HEADER, 8) + on.ibits(2, 4) + on.ibits(i, 4) + on.from_bytes(blk)
        fields = [(int(hk[8 * k:8 * k + 8], 2) << 32) for k in range(15)]
        msgs += rx._subframe(2, WN * on.WEEK_S + 345000 + 30 * i, fields)
    assert any("signature verified" in m for m in msgs)
    assert rx.chains[0].signed


def test_page_log_and_replay(tmp_path):
    """--osnma-log: every new page once (live feeds pages again); replay_log feeds
    the log to a fresh receiver and finds the root key and its signature again."""
    import json
    log = tmp_path / "pages.jsonl"
    rx = on.Receiver(log=str(log))
    blocks = [DSM_KROOT[13 * i:13 * (i + 1)] for i in range(8)]
    for i, blk in enumerate(blocks):
        hk = on.ibits(HEADER, 8) + on.ibits(2, 4) + on.ibits(i, 4) + on.from_bytes(blk)
        t0 = WN * on.WEEK_S + 345000 + 30 * i
        for k in range(15):
            field = int(hk[8 * k:8 * k + 8], 2) << 32
            rx.add_page(2, t0 + 1 + 2 * k, field, None, True)
            rx.add_page(2, t0 + 1 + 2 * k, field, None, True)     # fed again: logged once
        rx.add_page(2, t0 + 3, 0, None, False)                     # CRC error: not logged
    lines = [json.loads(x) for x in log.read_text().splitlines()]
    assert len(lines) == 8 * 15 and lines[0]["prn"] == 2 and lines[0]["word"] is None
    again, msgs = on.replay_log(str(log), public_keys={2: PUBLIC_KEY})
    assert any("signature verified" in m for m in msgs), msgs
    assert again.chains[0].signed


def test_wrong_tag_of_a_satellite_out_of_service_is_a_note():
    """Two 60-min live runs: every ADKD0 tag of E14 (E1-B health 'out of service')
    failed, with every combination of its words – a note, not a failure."""
    def run(health):
        rx = on.Receiver()
        rx.chains[0] = kroot_chain()
        rx.chains[0].keys.update({14: K14, 4: K4})
        rx.transmitting.add(2)
        rx.header = on.nma_header(HEADER)
        t0 = WN * on.WEEK_S + 345630
        for k, (word, _) in enumerate(pages()):
            if int(word[:6], 2) == 5:
                word = word[:69] + on.ibits(health, 2) + word[71:]
            rx.add_page(2, t0 + 1 + 2 * k, 0, word, True)
        rx.latest = t0 + 90
        rx.pending.append({"prn": 2, "sf": t0 + 30, "parsed": True, "cid": 0, "nmas": 2,
                           "mack": on.from_bytes(bytes.fromhex(MACK_345660))})
        return rx, rx._check_pending()
    rx, msgs = run(1)                       # health bits changed: the tag cannot match
    assert rx.n["tags_failed"] == 0 and rx.n["tags_unhealthy"] >= 1
    assert any("flags itself out of service" in m for m in msgs)
    assert rx.label(2) == "out of service" and "out of service" in rx.summary()
    rx, _ = run(0)                          # the data as sent: still authenticated
    assert rx.n["tags_unhealthy"] == 0 and 2 in rx.authenticated


def test_public_key_from_certificate(tmp_path):
    cert = """-----BEGIN CERTIFICATE-----
MIICbDCCAhKgAwIBAgIQR8TxQ8P6YaUpTmPVVysBYjAKBggqhkjOPQQDAjA3MQsw
CQYDVQQGEwJFUzEOMAwGA1UECgwFRVVTUEExGDAWBgNVBAMMD0VVU1BBIE9TTk1B
IElDQTAeFw0yMzA3MjAxMTIyMzBaFw0yNTA4MDgxMTMzMDBaMDoxCzAJBgNVBAYT
AkVTMQ4wDAYDVQQKDAVFVVNQQTEbMBkGA1UEAwwSRVVTUEEgT1NOTUEgRUUgUEtS
MFkwEwYHKoZIzj0CAQYIKoZIzj0DAQcDQgAEA7LOZLwge92LxN+FkYf8toYyDWP/
oJFBD8FY+7d5gOqIaE2RjPAnKI68s/OK/HPgoLkO2ijQ8xAZyDdPB1dHSaOB/DCB
+TAdBgNVHQ4EFgQUaiIWWJsjyUNBPLb4nZMP4P5qPFQwHwYDVR0jBBgwFoAUIMBU
ha+CrpY8vN/BuQXe10ZyMqMwYwYDVR0gBFwwWjBOBgsrBgEEAYPVEQEBATA/MD0G
CCsGAQUFBwIBFjFodHRwczovL3d3dy5nc2MtZXVyb3BhLmV1L2dzYy1wcm9kdWN0
cy9PU05NQS9QS0kvMAgGBgQAj3oBAjBCBgNVHR8EOzA5MDegNaAzhjFodHRwczov
L3d3dy5nc2MtZXVyb3BhLmV1L2dzYy1wcm9kdWN0cy9PU05NQS9QS0kvMA4GA1Ud
DwEB/wQEAwIHgDAKBggqhkjOPQQDAgNIADBFAiEA6buQjuUM89pXcePQ0uqsGwDz
UenYuwqyTIplUnmfQ/YCIBBlL2r4JiBC/wlr0I0LdRUkv+T+YMNuLTEy7WVsXIsU
-----END CERTIFICATE-----
"""
    p = tmp_path / "OSNMA_PublicKey_20230720113300_newPKID_2.crt"
    p.write_text(cert)
    pkid, key = on.load_public_key(str(p))
    assert pkid == 2 and key == PUBLIC_KEY
    q = tmp_path / "root.txt"
    q.write_text(MERKLE_ROOT.hex())
    assert on.load_merkle_root(str(q)) == MERKLE_ROOT


def test_cmac_not_supported():
    with pytest.raises(NotImplementedError):
        on.mac(1, b"k" * 16, b"m")


def test_satellites_without_osnma():
    rx = on.Receiver()
    for _ in range(2):                                   # live mode feeds pages twice
        for k, (word, _) in enumerate(pages()):
            rx.add_page(13, WN * on.WEEK_S + 345631 + 2 * k, 0, word, True)
    assert rx.process() == []
    assert "empty in all 15 pages of E13" in rx.summary()


def test_mack_before_root_key_checked_in_one_pass():
    """Real recording 10 December 2026: MACKs received before the DSM-KROOT was
    complete were only re-queued, their tags never checked in an offline run."""
    rx = on.Receiver()
    t0 = WN * on.WEEK_S + 345630
    for k, (word, _) in enumerate(pages()):
        rx.add_page(2, t0 + 1 + 2 * k, 0, word, True)
    rx.latest = t0 + 90
    rx.pending.append({"prn": 2, "sf": t0 + 30, "mack": on.from_bytes(bytes.fromhex(MACK_345660)),
                       "cid": 0, "nmas": 2, "parsed": False})
    c = kroot_chain()
    c.keys[4] = K4                      # key of the next subframe, but not yet K14
    rx.chains[0] = c
    msgs = rx.process()
    assert any("E02: ephemeris and clock authenticated" in m for m in msgs)
    assert rx.n["tags_ok"] >= 2 and rx.n["tags_failed"] == 0
    assert rx.pending                   # the ADKD12 tag waits for K14 …
    c.keys[14] = K14
    rx.process()
    assert not rx.pending and rx.n["tags_failed"] == 0   # … and is checked then


def test_root_key_stored_for_the_next_run(tmp_path):
    """A root key from DSM blocks is written to the store file together with
    the newest verified key; a new receiver starts with this chain and checks
    its signature again."""
    store = str(tmp_path / "osnma" / on.STORE_NAME)
    rx = on.Receiver(public_keys={2: PUBLIC_KEY}, store=store)
    blocks = [DSM_KROOT[13 * i:13 * (i + 1)] for i in range(8)]
    for i, blk in enumerate(blocks):
        hk = on.ibits(HEADER, 8) + on.ibits(2, 4) + on.ibits(i, 4) + on.from_bytes(blk)
        fields = [(int(hk[8 * k:8 * k + 8], 2) << 32) for k in range(15)]
        rx._subframe(2, WN * on.WEEK_S + 345000 + 30 * i, fields)
    assert rx.chains[0].verify_key(K4, 4)
    rx._dirty = True
    rx.save_chains()

    rx2 = on.Receiver(public_keys={2: PUBLIC_KEY}, store=store)
    c = rx2.chains[0]
    assert c.signed and c.keys[4] == K4 and c.params["kroot"] == rx.chains[0].params["kroot"]
    assert any("earlier run" in n and "signature verified" in n for n in rx2.process())
    assert rx2.chains[0].verify_key(K14, 14)            # continues from the stored key

    # a wrong public key: the stored root key is not used
    other = bytes([PUBLIC_KEY[0]]) + bytes(reversed(PUBLIC_KEY[1:]))
    rx3 = on.Receiver(public_keys={2: other}, store=store)
    assert 0 not in rx3.chains
    # a damaged file does not stop the receiver
    with open(store, "w") as fh:
        fh.write("{nonsense")
    assert "not readable" in on.Receiver(store=store).notes[0]


def test_load_material_names_the_store(tmp_path):
    mat, notes = on.load_material(str(tmp_path))
    assert mat["store"].endswith(on.STORE_NAME) and notes == []


def test_default_folder_is_created_with_readme(tmp_path, monkeypatch):
    """The default OSNMA folder appears on first use, with a README that says
    where the GSC files come from; README and root key store are not keys."""
    import os
    folder = tmp_path / "cache" / "osnma"
    monkeypatch.setenv(on.ENV, str(folder))
    mat, notes = on.load_material()
    assert folder.is_dir() and notes == [] and not mat["public_keys"]
    text = (folder / on.README_NAME).read_text(encoding="utf-8")
    assert "gsc-europa.eu" in text and "Merkle" in text
    (folder / on.STORE_NAME).write_text("{}", encoding="utf-8")
    assert on.load_material()[1] == []
    # an explicitly given folder that does not exist is not created
    assert on.load_material(str(tmp_path / "elsewhere"))[1] == []
    assert not os.path.exists(tmp_path / "elsewhere")


def test_public_key_from_signal_signs_waiting_root_key(tmp_path):
    """Without a public key file: the root key waits unchecked; a DSM-PKR that
    fits the Merkle tree delivers the key, the root key is verified then, and
    both are stored for the next run (checked again there)."""
    store = str(tmp_path / on.STORE_NAME)
    rx = on.Receiver(merkle_root=MERKLE_ROOT, store=store)
    rx._kroot_raw[0] = (HEADER, DSM_KROOT)
    rx.chains[0] = on.Chain(on.parse_kroot(DSM_KROOT, HEADER), None)
    msgs = rx._pkr(DSM_PKR)
    assert "verified with the Merkle tree" in msgs[0]
    assert any("signature verified with public key 2" in m for m in msgs)
    assert rx.chains[0].signed and rx.public_keys[2] == on.parse_pkr(DSM_PKR)["npk"]
    rx.save_chains()

    rx2 = on.Receiver(merkle_root=MERKLE_ROOT, store=store)
    assert 2 in rx2.public_keys and rx2.chains[0].signed
    # without the Merkle root the stored key is not trusted
    rx3 = on.Receiver(store=store)
    assert 2 not in rx3.public_keys and rx3.chains[0].signed is None


def test_public_key_that_does_not_fit_the_merkle_tree():
    bad = bytearray(DSM_PKR)
    bad[140] ^= 1                                   # one bit of the key
    rx = on.Receiver(merkle_root=MERKLE_ROOT)
    assert "does NOT fit" in rx._pkr(bytes(bad))[0]
    assert not rx.public_keys and rx.n["sig_failed"] == 1


def test_alert_message():
    """An OSNMA alert message (NPKT 4) that fits the Merkle tree stops the
    authentication; one that does not fit is ignored."""
    f = on.parse_pkr(DSM_PKR)
    b = on.from_bytes(DSM_PKR)
    leaf_bits = on.ibits(4, 4) + on.ibits(f["npkid"], 4)
    oam = on.to_bytes(b[:1032] + leaf_bits + "0" * (len(b) - 1040))
    g = on.parse_pkr(oam)
    root = on.merkle_root(g)
    rx = on.Receiver(merkle_root=root)
    rx.transmitting.add(2)
    rx.authenticated[2] = 1
    msgs = rx._pkr(oam)
    assert "must not be used" in msgs[0] and rx.alert
    assert not rx.authenticated and rx.label(2) == "alert"
    assert "ALERT" in rx.summary()
    rx2 = on.Receiver(merkle_root=MERKLE_ROOT)
    assert "does NOT fit" in rx2._pkr(oam)[0] and not rx2.alert
