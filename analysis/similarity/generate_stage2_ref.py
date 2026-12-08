# -*- coding: utf-8 -*-
"""
Generate the reference set FASTA for Stage 2 CD-HIT similarity analysis.

Data flow:
  dataset_stage2_gnn_v2/processed/train.csv (32,702 nodes, train split)
    + plantismashList/<species dir>/*_protein.faa (protein sequences)
  → similarity_analysis/stage2_train_ref.faa

Rules (verified):
  - In-cluster nodes (Cluster_ID not empty): 22,630, ProteinID matches the species protein FAA 100%
  - flank nodes (Cluster_ID empty): 10,072, of which 3,024 match the FAA (the rest are LOC/XM etc.
    gene/transcript IDs, no protein sequence available, known limitation)
  - Species lookup: Genome_ID only matches GCF (build script bug, GCA is NA for Sphagnum/Macleaya),
    must fall back to the Species column (the GCA accession is in the species name)

FASTA header format (8 |-separated fields, no spaces anywhere):
  >s2|{ProteinID}|{cluster|NA}|{cm|flank}|{Stage1_Label}|{Cluster_Type}|{species_underscored}|{contig}|{Start}
"""
import csv
import glob
import os
import re
import sys

ROOT = os.environ.get("PHYTOBGC_ROOT", ".")
TRAIN = os.path.join(ROOT, "dataset_stage2_gnn_v2", "processed", "train.csv")
PISHLIST = os.path.join(ROOT, "plantismashList")
OUT = os.path.join(ROOT, "similarity_analysis", "stage2_train_ref.faa")

EXPECTED = {
    "rows": 32702,
    "cluster_member": 22630,
    "flank_total": 10072,
    "flank_found": 3024,
}

acc2dir = {}
for d in os.listdir(PISHLIST):
    full = os.path.join(PISHLIST, d)
    if os.path.isdir(full):
        m = re.search(r"(GC[FA]_[0-9]+\.[0-9]+)", d)
        if m:
            acc2dir[m.group(1)] = full


def row_acc(r):
    for text in (r["Genome_ID"] or "", (r["Species"] or "").replace(" ", "_")):
        m = re.search(r"GC[FA]_[0-9]+\.[0-9]+", text)
        if m:
            return m.group(0)
    return None


def clean(x):
    x = (x or "").strip()
    x = re.sub(r"[\s|]+", "_", x)
    return x if x else "NA"


rows = list(csv.DictReader(open(TRAIN, encoding="utf-8-sig")))
assert len(rows) == EXPECTED["rows"], f"row count {len(rows)} != {EXPECTED['rows']}"

# Group the required proteins by species
by_acc = {}
for r in rows:
    acc = row_acc(r)
    if acc is None:
        sys.exit(f"[FATAL] cannot locate species: {r['Species']} / {r['Genome_ID']}")
    by_acc.setdefault(acc, {})[r["ProteinID"]] = r

# Read the FAA, keep only the required proteins
n_cm = n_flank = 0
n_xm = 0
sanitized = 0
missing_flank = 0
with open(OUT, "w") as fout:
    for acc, need in sorted(by_acc.items()):
        d = acc2dir[acc]
        faas = glob.glob(os.path.join(d, "*_protein.faa"))
        assert len(faas) == 1, f"unexpected number of faa files under {d}: {faas}"
        seqs, cur_id, cur = {}, None, []
        for line in open(faas[0], encoding="utf-8", errors="replace"):
            line = line.rstrip("\n")
            if line.startswith(">"):
                if cur_id is not None:
                    seqs[cur_id] = "".join(cur)
                cur_id, cur = line[1:].split()[0], []
            elif line:
                cur.append(line.strip())
        if cur_id is not None:
            seqs[cur_id] = "".join(cur)
        for pid, r in need.items():
            key = pid
            if key not in seqs and pid.startswith("XM_") and ("XP_" + pid[3:]) in seqs:
                key = "XP_" + pid[3:]
                n_xm += 1
            if key not in seqs:
                # Missing in-cluster protein = fatal error; missing flank = known limitation
                if r["Cluster_ID"] and r["Cluster_ID"] != "NA":
                    sys.exit(f"[FATAL] missing sequence for in-cluster protein: {acc} {pid}")
                missing_flank += 1
                continue
            has_cluster = bool(r["Cluster_ID"] and r["Cluster_ID"] != "NA")
            role = "cm" if has_cluster else "flank"
            if role == "cm":
                n_cm += 1
            else:
                n_flank += 1
            fields = [key, r["Cluster_ID"] if has_cluster else "NA", role,
                      r["Stage1_Label"], r["Cluster_Type"], r["Species"], r["Contig_ID"], r["Start"]]
            fields = [clean(f) for f in fields]
            if any("|" in f or " " in f for f in fields):
                sanitized += 1
            fout.write(f">s2|{'|'.join(fields)}\n{seqs[key].upper()}\n")

print(f"cluster_member: {n_cm} (expected {EXPECTED['cluster_member']})")
print(f"flank_written: {n_flank} (expected {EXPECTED['flank_found']})")
print(f"flank_missing(no sequence, skipped): {missing_flank} (expected {EXPECTED['flank_total'] - EXPECTED['flank_found']})")
print(f"XM->XP conversions: {n_xm}, fields sanitized: {sanitized}")
assert n_cm == EXPECTED["cluster_member"]
assert n_flank == EXPECTED["flank_found"]
print(f"OK: {OUT}")
