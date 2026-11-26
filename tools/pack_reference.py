#!/usr/bin/env python3
"""
Pack NCI LymphGen training reference files into a compact, lossless gzipped binary
blob (`data/lymphgen_ref.bin.gz`) for compile-time embedding in LymphgenRS via `include_bytes!`.

Binary format (all little-endian):
  Magic: b"LGRF" (4 bytes)
  Version: u32 = 1
  nsamp: u32 (574)
  nfeat: u32 (163427)

  [Samples: nsamp]
    has_cgh: [u8; nsamp] (0 or 1)
    labels: [u8; nsamp] (0=BN2, 1=EZB, 2=MCD, 3=N1, 4=ST2, 5=A53, 6=Other)
    originalpred: [f64; nsamp * 6] (row-major: sample i, subtype 0..6)

  [Index.Flat]
    n_index: u32
    For each entry:
      cat_index: u16
      type_len: u8, type_bytes: [u8; type_len]

  [String tables]
    n_syms: u32
    For each sym: len: u16, utf8 bytes
    n_ftypes: u32
    For each ftype: len: u16, utf8 bytes

  [Full.Uber.2019 metadata: nfeat rows]
    For each feature (index 0..nfeat-1, 1-based Feature.Index = idx + 1):
      sym_id: u32
      entrez_id: i32
      ftype_id: u8
      gene_order: i32
      full_cat_index: u16
      chrom: u8
      gene_start: i32  (-1 if empty)
      gene_stop: i32   (-1 if empty)
      uses_cgh: u8
      uses_wes: u8
      cgh_feat: u32    (0 if empty, else 1-based index)
      mut_feat: u32    (0 if empty, else 1-based index)
      nosub_index: u8

  [Fullmat.2019 sparse bitset]
    n_na_patterns: u32
    For each NA pattern: [u64; 9] (bit i = 1 iff sample i is NA; 9*64 = 576 >= 574)
    For each feature:
      na_pat_id: u16
      n_ones: u16
      ones: [u16; n_ones] (0-based sample indices where value == 1)
"""

import gzip
import os
import struct
import sys

LABEL_MAP = {
    "BN2": 0,
    "EZB": 1,
    "MCD": 2,
    "N1": 3,
    "ST2": 4,
    "SDT": 4,
    "A53": 5,
    "Other": 6,
}


def pack(src_dir: str, out_path: str) -> None:
    # 1. Study.sampR.txt
    has_cgh = []
    labels = []
    with open(os.path.join(src_dir, "Study.sampR.txt"), "r", encoding="utf-8") as f:
        f.readline()
        for line in f:
            parts = line.strip().split("\t")
            if not parts or not parts[0]:
                continue
            has_cgh.append(1 if parts[1] == "1" else 0)
            labels.append(LABEL_MAP[parts[2]])
    nsamp = len(labels)
    assert nsamp == 574, f"Expected 574 samples, got {nsamp}"

    # 2. originalpred.txt
    orig_pred = []
    with open(os.path.join(src_dir, "originalpred.txt"), "r", encoding="utf-8") as f:
        f.readline()
        for line in f:
            parts = line.strip().split("\t")
            if not parts or not parts[0]:
                continue
            assert len(parts) == 6
            for x in parts:
                orig_pred.append(float(x) if x not in ("", "NA") else 0.0)
    assert len(orig_pred) == nsamp * 6

    # 3. Index.Flat.txt (deduplicated (Type, Full.Cat.index) pairs preserving order)
    index_entries = []
    with open(os.path.join(src_dir, "Index.Flat.txt"), "r", encoding="utf-8") as f:
        f.readline()
        for line in f:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 7:
                continue
            cat_idx = int(parts[1])
            typ = parts[6]
            index_entries.append((cat_idx, typ))

    # 4. Full.Uber.2019.txt
    sym_to_id = {}
    syms = []
    ftype_to_id = {}
    ftypes = []
    uber_rows = []
    with open(os.path.join(src_dir, "Full.Uber.2019.txt"), "r", encoding="utf-8") as f:
        f.readline()
        for expected_idx, line in enumerate(f, 1):
            r = line.rstrip("\r\n").split("\t")
            assert int(r[0]) == expected_idx
            sym = r[1]
            if sym not in sym_to_id:
                sym_to_id[sym] = len(syms)
                syms.append(sym)
            ft = r[3]
            if ft not in ftype_to_id:
                ftype_to_id[ft] = len(ftypes)
                ftypes.append(ft)
            uber_rows.append((
                sym_to_id[sym],
                int(r[2]),
                ftype_to_id[ft],
                int(r[4]),
                int(r[5]),
                int(r[6]) if r[6] else 0,
                int(r[7]) if r[7] else -1,
                int(r[8]) if r[8] else -1,
                int(r[11]) if r[11] else 0,
                int(r[12]) if r[12] else 0,
                int(r[16]) if r[16] else 0,
                int(r[17]) if r[17] else 0,
                int(r[18]) if r[18] else 0,
            ))
    nfeat = len(uber_rows)
    assert nfeat == 163427, f"Expected 163427 features, got {nfeat}"

    # 5. Fullmat.2019.txt
    na_pat_to_id = {}
    na_patterns = []
    mat_rows = []
    with open(os.path.join(src_dir, "Fullmat.2019.txt"), "r", encoding="utf-8") as f:
        f.readline()
        for line in f:
            parts = line.rstrip("\r\n").split("\t")
            assert len(parts) == nsamp
            words = [0] * 9
            ones = []
            for i, v in enumerate(parts):
                if v == "1":
                    ones.append(i)
                elif v != "0":
                    words[i >> 6] |= (1 << (i & 63))
            pat_key = tuple(words)
            if pat_key not in na_pat_to_id:
                na_pat_to_id[pat_key] = len(na_patterns)
                na_patterns.append(pat_key)
            mat_rows.append((na_pat_to_id[pat_key], ones))
    assert len(mat_rows) == nfeat

    buf = bytearray()
    buf.extend(b"LGRF")
    buf.extend(struct.pack("<III", 1, nsamp, nfeat))

    buf.extend(bytes(has_cgh))
    buf.extend(bytes(labels))
    buf.extend(struct.pack(f"<{len(orig_pred)}d", *orig_pred))

    buf.extend(struct.pack("<I", len(index_entries)))
    for cat_idx, typ in index_entries:
        tb = typ.encode("utf-8")
        buf.extend(struct.pack("<HB", cat_idx, len(tb)))
        buf.extend(tb)

    buf.extend(struct.pack("<I", len(syms)))
    for s in syms:
        sb = s.encode("utf-8")
        buf.extend(struct.pack("<H", len(sb)))
        buf.extend(sb)

    buf.extend(struct.pack("<I", len(ftypes)))
    for ft in ftypes:
        fb = ft.encode("utf-8")
        buf.extend(struct.pack("<H", len(fb)))
        buf.extend(fb)

    uber_struct = struct.Struct("<IiBiHBiiBBIIB")
    for row in uber_rows:
        buf.extend(uber_struct.pack(*row))

    buf.extend(struct.pack("<I", len(na_patterns)))
    for pat in na_patterns:
        buf.extend(struct.pack("<9Q", *pat))

    for pat_id, ones in mat_rows:
        buf.extend(struct.pack("<HH", pat_id, len(ones)))
        if ones:
            buf.extend(struct.pack(f"<{len(ones)}H", *ones))

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with gzip.open(out_path, "wb", compresslevel=9) as gz:
        gz.write(buf)

    print(f"Packed {nfeat} features x {nsamp} samples ({len(na_patterns)} NA patterns)")
    print(f"Uncompressed: {len(buf):,} bytes -> Gzipped: {os.path.getsize(out_path):,} bytes")


if __name__ == "__main__":
    src = sys.argv[1]
    out = sys.argv[2]
    pack(src, out)
