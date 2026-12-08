#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Stage 3 CD-HIT reference set generation + data validation.

Read all_proteins.faa + metadata.csv from dataset_stage3_product_type_v1,
keep only sample proteins with split=train, and generate stage3_train_ref.faa.
The output statistics are for README_stage3_cdhit.md.
"""
import csv
import re
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DS = ROOT / "dataset_stage3_product_type_v1"
META = DS / "metadata.csv"
OUT = ROOT / "similarity_analysis" / "stage3_train_ref.faa"

def main():
    # 1. metadata
    with META.open(encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    print(f"metadata rows: {len(rows)}")
    split_counts = Counter(r["split"] for r in rows)
    print("split counts:", dict(split_counts))

    label_by_split = {}
    for sp in split_counts:
        label_by_split[sp] = Counter(r["product_label_level1"] for r in rows if r["split"] == sp)
    for sp, c in label_by_split.items():
        print(f"labels[{sp}]:", dict(c.most_common()))

    train_ids, meta_by_id = set(), {}
    for r in rows:
        meta_by_id[r["sample_id"]] = r
        if r["split"] == "train":
            train_ids.add(r["sample_id"])
    print(f"train samples: {len(train_ids)}")

    # species by split
    for sp in sorted(split_counts):
        sps = sorted({r["species"] for r in rows if r["split"] == sp})
        print(f"species[{sp}] ({len(sps)}):", sps)

    # notes: cluster_type_raw
    ct_missing = Counter()
    for r in rows:
        m = re.search(r"cluster_type_raw=([^;]+)", r.get("notes", "") or "")
        if not m:
            ct_missing[r["sample_id"]] = r.get("notes", "")
    print(f"samples without cluster_type_raw: {len(ct_missing)}")
    for k, v in list(ct_missing.items())[:10]:
        print(f"  {k}: notes={v!r}")

    # protein_count sanity
    bad_pc = [r["sample_id"] for r in rows if not r["protein_count"].isdigit() or int(r["protein_count"]) <= 0]
    print(f"bad protein_count rows: {len(bad_pc)} {bad_pc[:5]}")

    # 2. all_proteins.faa
    n_seq, samples_in_faa, bad_headers, dup_headers = 0, set(), [], set()
    headers_seen = set()
    seqs = []  # (header, seq_lines)
    cur_h, cur_s = None, []
    total_aa = 0
    def flush():
        nonlocal n_seq, total_aa
        if cur_h is None:
            return
        seq = "".join(cur_s)
        total_aa += len(seq)
        seqs.append((cur_h, seq))
        n_seq += 1

    with (DS / "all_proteins.faa").open(encoding="utf-8-sig") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                cur_h, cur_s = line[1:], []
                n = len(cur_h.split("|"))
                if n != 9:
                    bad_headers.append(cur_h)
                if any(ch.isspace() for ch in cur_h):
                    bad_headers.append("SPACE:" + cur_h)
                if cur_h in headers_seen:
                    dup_headers.add(cur_h)
                headers_seen.add(cur_h)
                samples_in_faa.add(cur_h.split("|")[0])
            else:
                cur_s.append(line.upper().replace("*", ""))
    flush()
    print(f"\nall_proteins.faa: seqs={n_seq} samples={len(samples_in_faa)} aa={total_aa}")
    print(f"bad headers: {len([h for h in bad_headers])} (incl space)  dup: {len(dup_headers)}")

    missing_meta = samples_in_faa - set(meta_by_id)
    extra_meta = set(meta_by_id) - samples_in_faa
    print(f"faa samples not in metadata: {len(missing_meta)} {sorted(missing_meta)[:5]}")
    print(f"metadata samples not in faa: {len(extra_meta)} {sorted(extra_meta)[:5]}")

    # per-sample protein count check
    faa_count = Counter(h.split("|")[0] for h in headers_seen)
    mism = [(sid, faa_count.get(sid, 0), int(meta_by_id[sid]["protein_count"]))
            for sid in meta_by_id if faa_count.get(sid, 0) != int(meta_by_id[sid]["protein_count"])]
    print(f"protein_count mismatches (faa vs metadata): {len(mism)} {mism[:5]}")

    # 3. generate reference (train only)
    n_ref, ref_aa, ref_samples = 0, 0, set()
    with OUT.open("w", encoding="utf-8", newline="\n") as fo:
        for h, seq in seqs:
            p = h.split("|")
            sid = p[0]
            if sid not in train_ids:
                continue
            m = meta_by_id[sid]
            ct = re.search(r"cluster_type_raw=([^;]+)", m.get("notes", "") or "")
            ct = ct.group(1) if ct else "NA"
            new_h = "|".join(["s3", sid, p[1], p[3], m["species"], p[8],
                              m["product_label_level1"], ct])
            fo.write(f">{new_h}\n{seq}\n")
            n_ref += 1
            ref_aa += len(seq)
            ref_samples.add(sid)
    print(f"\nstage3_train_ref.faa: seqs={n_ref} samples={len(ref_samples)} aa={ref_aa}")

    train_no_prot = train_ids - ref_samples
    print(f"train samples with 0 protein written: {len(train_no_prot)} {sorted(train_no_prot)[:5]}")

    # train label distribution
    print("train label dist:", dict(Counter(meta_by_id[s]["product_label_level1"] for s in ref_samples).most_common()))
    # train species dist
    print("train species dist:", dict(Counter(meta_by_id[s]["species"] for s in ref_samples).most_common()))
    # train cluster type dist
    def get_ct(sid):
        m = re.search(r"cluster_type_raw=([^;]+)", meta_by_id[sid].get("notes", "") or "")
        return m.group(1) if m else "NA"
    print("train cluster_type_raw dist:", dict(Counter(get_ct(s) for s in ref_samples).most_common()))
    # protein count stats per train sample
    pcs = sorted(faa_count[s] for s in ref_samples)
    import statistics
    print(f"train BGC protein_count: min={pcs[0]} median={statistics.median(pcs)} max={pcs[-1]}")

    assert not bad_headers or len([h for h in bad_headers if not h.startswith("SPACE:")]) == 0, "bad header fields"
    assert len(missing_meta) == 0 and len(extra_meta) == 0
    assert len(mism) == 0
    print("\nOK: all checks passed")

if __name__ == "__main__":
    main()
