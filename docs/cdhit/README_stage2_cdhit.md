# Stage 2 CD-HIT Similarity Analysis Task Brief

> This document is the complete task specification for the executing AI on the Linux compute server.
> Goal: use CD-HIT-2D to evaluate the similarity between the MIBiG test set (23 BGCs / 211 proteins) and the Stage 2 GNN training node proteins,
> **and upgrade to cluster-level analysis**: for each test BGC find the most similar training cluster, and compute recall / precision / Jaccard / gene order retention rate.
> All "verified" numbers in this document come from local data checks; during execution they must be verified with assertions. On failure, stop and report — do not guess a fix.

---

## 0. Quick Overview of Differences from the Stage 1 Task Brief

If you have already run the Stage 1 analysis (`stage1_cdhit/`), note the four key differences:

| | Stage 1 | Stage 2 (this task) |
|---|---|---|
| Reference database | protein three-class training set, 122,951 entries | GNN training node proteins, 25,654 entries |
| Analysis unit | protein level | protein level **+ cluster level (974 training clusters)** |
| New metrics | — | cluster recall/precision/Jaccard, gene order retention rate |
| Species split | train 18 species | train 16 species, **and the split differs** (Amborella is S1=val / S2=train; Camellia is S1=train / S2=test) |

Therefore: **it must be run independently; the Stage 1 .clstr results cannot be reused**. The test query set is exactly the same (you may reuse `stage1_cdhit/data/prepared/mibig_test_all.faa`).

## 1. Background and Purpose

Stage 2 model: takes protein annotations + the Stage 1 protein classification predictions as input, uses a GNN for edge classification, and recovers the complete BGC boundaries from the candidate nodes.

Questions this task answers:

1. The sequence similarity between the proteins of the test BGCs and the Stage 2 training nodes (in-cluster proteins + flank proteins) (protein level)
2. **Whether each test BGC has a training cluster with a highly similar composition** (cluster-level recall / precision / Jaccard)
3. Whether the **gene order of the similar proteins is conserved** (synteny, LCS order retention rate) — Stage 2 performs boundary recovery; looking only at proteins and ignoring order would misjudge a "similar BGC"

**Explicitly do NOT do:**

- Do not mix nodes from the val / test / external_test splits into the reference database (the reference database file already contains only the train split)
- Do not reverse the direction of `-i` (reference database) / `-i2` (query set)
- Do not run only a single threshold (all three tiers 90 / 70 / 50 are required)
- Do not modify any input file; write outputs only under `results/`
- Do not re-parse the produced CSV with a simple `split(',')` (the description field of the test header contains commas)

## 2. Files to Upload to the Server

| Local path (Windows) | Server target path | Size | Description |
|---|---|---:|---|
| `similarity_analysis/README_stage2_cdhit.md` | `stage2_cdhit/README.md` | <1MB | This document |
| `MibigData/testBGC/` (23 .faa files) | `stage2_cdhit/data/raw/testBGC/` | 0.11MB | Test set (same as Stage 1) |
| `similarity_analysis/stage2_train_ref.faa` | `stage2_cdhit/data/prepared/stage2_train_ref.faa` | 13.6MB | **Pre-generated reference database** (see Appendix A for how it was generated) |

Note: the Stage 2 reference database depends on the protein FAA files of the 22 species in the local `plantismashList/` (several hundred MB, no upload needed); sequence extraction and validation have already been completed locally, so the server uses this FASTA directly.

Server directory structure (run from inside the `stage2_cdhit/` directory):

```text
stage2_cdhit/
├── README.md
├── data/
│   ├── raw/testBGC/            # 23 MIBiG faa files
│   └── prepared/
│       ├── stage2_train_ref.faa # uploaded (25,654 proteins)
│       └── mibig_test_all.faa  # generated in Step 1 (211 proteins)
├── scripts/
│   ├── prepare_query.py
│   ├── run_cdhit.sh
│   └── parse_stage2.py
└── results/
    ├── cdhit/                  # cd-hit-2d output
    ├── diamond/                # optional
    └── tables/                 # final tables + report
```

## 3. Input Data Specification (verified)

### 3.1 Test set (query): 23 BGCs / 211 proteins

Same as Stage 1. Header format (`|` separated, no spaces, the description contains commas):

```text
>BGC0000669.3|c1|1-1584|-|AT5G42580|cytochrome_P450,_family_705,_subfamily_A,_polypeptide_12|NP_199072.1
 └field0:BGC ID  └field1:region  └field2:coordinates (use start for gene ordering)  └field3:strand  └field4:gene ID  └field5:description  └field6:protein acc
```

Number of proteins per BGC (211 in total): BGC0000669.3:4, BGC0000670.4:6, BGC0001313.3:30, BGC0001314.3:19, BGC0001321.3:14, BGC0001324.3:14, BGC0001756.3:7, BGC0001974.2:5, BGC0001997.3:14, BGC0002393.2:17, BGC0002394.2:6, BGC0002395.2:14, BGC0002397.2:2, BGC0002398.2:3, BGC0002400.2:3, BGC0002401.2:9, BGC0002402.2:5, BGC0002403.2:4, BGC0002644.2:3, BGC0002721.2:4, BGC0002722.2:22, BGC0002723.2:2, BGC0002724.2:4

### 3.2 Reference database (reference): stage2_train_ref.faa

Source: `dataset_stage2_gnn_v2/processed/train.csv` (train split, 32,702 nodes) + the species protein FAA files in `plantismashList/`.

**Node composition (verified):**

| Category | Count | Description |
|---|---:|---|
| In-cluster nodes (cm, Cluster_ID non-empty) | 22,630 | sequences 100% available (0 missing) |
| flank nodes (Cluster_ID empty) | 10,072 | of which only 3,024 ProteinIDs are protein accessions with a sequence |
| flank without sequence (skipped) | 7,048 | ProteinID is a gene/transcript ID such as LOC/XM/XR/NM |
| **Total written to the reference database** | **25,654** | 22,630 cm + 3,024 flank |

**Clusters and species (verified):**

- Training clusters: **974** (16 species); in-cluster node count min=1 / median=17 / max=196
- Stage1_Label of cm nodes: biosynthetic 5,344 / other 13,976 / non-bgc 3,310 (non-bgc are in-cluster proteins randomly downsampled during weak-supervision construction; they are still cluster members)
- The Stage1_Label of all flank nodes is "other" (hard-coded in the build script)
- Species: Amborella_trichopoda, Cannabis_sativa, Citrus_sinensis, Helianthus_annuus, Macleaya_cordata_GCA_002174775.1, Magnolia_sinica, Manihot_esculenta, Oryza_sativa_Japonica_Group, Papaver_somniferum, Salvia_miltiorrhiza, Solanum_lycopersicum, Sorghum_bicolor, Sphagnum_fallax_GCA_021442195.1, Tripterygium_wilfordii, Vitis_vinifera, Zea_mays

**FASTA header format (9 `|`-separated fields, verified to contain no spaces and no malformed fields):**

```text
>s2|{ProteinID}|{cluster_id|NA}|{cm|flank}|{Stage1_Label}|{Cluster_Type}|{species_name_with_underscores}|{Contig_ID}|{Start}
Example: >s2|OVA20480.1|NA|flank|other|outside_cluster|Macleaya_cordata_GCA_002174775.1|MVGT01000078.1|171008
```

**Known limitations (must be stated in the report):**

1. 7,048 flank nodes (69.8% of flank) have no obtainable protein sequence and were not put into the reference database. This has **no effect** on the cluster-level metrics (flank has no Cluster_ID and does not take part in cluster aggregation); the protein-level hit rate is **conservatively underestimated** (in the strict direction).
2. Data source bug memo: the `Genome_ID` matching in the Stage 2 build script only matches `GCF_`, so the Genome_ID of the two GCA species Sphagnum / Macleaya is NA. This was already fixed with a fallback to the Species column when generating the reference database (it does not affect this analysis; it is only a reminder not to use the Genome_ID column for species matching).

## 4. Environment Setup

```bash
conda create -n cdhit -c bioconda -c conda-forge cd-hit python=3.11 -y
conda activate cdhit
```

(If the Stage 1 `cdhit` environment already exists, it can be reused directly.) The parsing scripts use only the Python standard library.

## 5. Step 1: Query Set Preparation

If `stage1_cdhit/data/prepared/mibig_test_all.faa` already exists on the server, copy it to `data/prepared/` and skip to Step 2 (both tasks use exactly the same query). Otherwise save the following as `scripts/prepare_query.py` and run it:

```python
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Step 1: merge the 23 MIBiG test faa files into a single query FASTA. Run from the stage2_cdhit/ directory."""
import glob
import os
import sys

RAW_TEST_DIR = "data/raw/testBGC"
OUT = "data/prepared/mibig_test_all.faa"
EXPECTED_TEST_N = 211
EXPECTED_TEST_BGC_N = 23

os.makedirs("data/prepared", exist_ok=True)
files = sorted(glob.glob(os.path.join(RAW_TEST_DIR, "*.faa")))
assert len(files) == EXPECTED_TEST_BGC_N, f"test file count {len(files)} != 23"
bgc_counts, headers, n_test = {}, set(), 0
with open(OUT, "w") as fout:
    for path in files:
        stem = os.path.basename(path)[:-4]
        for line in open(path, encoding="utf-8-sig"):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                header = line[1:]
                if any(ch.isspace() for ch in header):
                    sys.exit(f"[FATAL] header contains spaces: {header}")
                if header in headers:
                    sys.exit(f"[FATAL] duplicate header: {header}")
                headers.add(header)
                bgc = header.split("|")[0]
                if bgc != stem:
                    sys.exit(f"[FATAL] header BGC({bgc}) does not match file name ({stem})")
                bgc_counts[bgc] = bgc_counts.get(bgc, 0) + 1
                n_test += 1
                fout.write(">" + header + "\n")
            else:
                fout.write(line.upper().replace("*", "") + "\n")
print(f"query proteins: {n_test} in {len(bgc_counts)} BGCs")
assert n_test == EXPECTED_TEST_N, f"query protein count {n_test} != {EXPECTED_TEST_N}"
assert len(bgc_counts) == EXPECTED_TEST_BGC_N
print("OK: query set preparation complete")
```

## 6. Step 2: Run CD-HIT-2D

Save as `scripts/run_cdhit.sh` and run it:

```bash
#!/usr/bin/env bash
set -euo pipefail
mkdir -p results/cdhit results/tables

# Tier 1: 90% identity, coverage 0.8 (strict, near duplicates)
cd-hit-2d -i data/prepared/stage2_train_ref.faa \
          -i2 data/prepared/mibig_test_all.faa \
          -o results/cdhit/s2_id90.faa \
          -c 0.90 -n 5 -G 0 -aS 0.8 -aL 0.8 -g 1 -d 0 -T 8 -M 0 \
          > results/cdhit/s2_id90.log 2>&1

# Tier 2: 70% identity, coverage 0.7 (close homologs)
cd-hit-2d -i data/prepared/stage2_train_ref.faa \
          -i2 data/prepared/mibig_test_all.faa \
          -o results/cdhit/s2_id70.faa \
          -c 0.70 -n 5 -G 0 -aS 0.7 -aL 0.7 -g 1 -d 0 -T 8 -M 0 \
          > results/cdhit/s2_id70.log 2>&1

# Tier 3: 50% identity, coverage 0.5 (remote homologs; word size must be lowered to 3)
cd-hit-2d -i data/prepared/stage2_train_ref.faa \
          -i2 data/prepared/mibig_test_all.faa \
          -o results/cdhit/s2_id50.faa \
          -c 0.50 -n 3 -G 0 -aS 0.5 -aL 0.5 -g 1 -d 0 -T 8 -M 0 \
          > results/cdhit/s2_id50.log 2>&1

wc -l results/cdhit/*.clstr
```

The parameter semantics are the same as in Stage 1 (`-i`=reference database 25,654 entries, `-i2`=query set 211 entries; `-G 0` local alignment; `-g 1` accurate mode; `-d 0` full ID; `-n 3` for the 50% tier). The reference database has only 26,000 entries, so all three tiers run in minutes.

**cd-hit-2d semantics (basis for parsing)**: db1 is clustered on its own first (the representative is necessarily a reference protein), then each db2 sequence is aligned against the representatives — if similar it joins that cluster, if not it forms a new cluster of its own. A test protein sharing a cd-hit cluster with any reference protein in the cluster ⇒ hit; `at NN%` in `.clstr` is the approximate identity relative to the cluster representative.

## 7. Step 3: Parsing, Cluster-level Aggregation and Synteny

Save as `scripts/parse_stage2.py` and run it. Metric definitions:

- **matched(t,c)**: the number of test proteins in test BGC t that share a cd-hit cluster with a cm protein of training cluster c (inclusive: all proteins of c within the same cd-hit cluster count as matched, not only the representative)
- **recall(t,c)** = matched / |t|; **precision(t,c)** = number of distinct reference proteins in c that were hit / |c| (biased by the cd-hit representative, thus **underestimated**); **jaccard(t,c)** = matched / (|t| + |c| − matched)
- **best cluster**: the maximum by (recall, jaccard)
- **order_score**: sort the matched pairs by the test gene Start to obtain the reference Start sequence A, order_score = LCS(A, sorted(A)) / |A| (based on the pairs with the cluster representative; 1.0 = order fully conserved)
- **similarity_level** (cluster level, decided tier by tier): near_duplicate: best_recall_90 ≥ 0.8; close_homolog: best_recall_70 ≥ 0.7; remote_homolog: best_recall_50 ≥ 0.5; novel: the rest

```python
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Step 3: parse .clstr → protein-level hit table + cluster-level pair table + BGC summary table. Run from the stage2_cdhit/ directory."""
import csv
import os
import re
from statistics import mean, median

CDHIT_DIR = "results/cdhit"
TABLE_DIR = "results/tables"
THRESHOLDS = [("90", "s2_id90.clstr"), ("70", "s2_id70.clstr"), ("50", "s2_id50.clstr")]
EXPECTED_TEST_N = 211
EXPECTED_REF_N = 25654
EXPECTED_CLUSTERS = 974
EXPECTED_BGC_N = 23

LINE_RE = re.compile(r"^\d+\t\d+aa, >(\S+)(.*?)\s*$")
IDENT_RE = re.compile(r"at ([\d.]+)%")
is_ref = lambda pid: pid.startswith("s2|")

def parse_clstr(path):
    clusters, cur = [], []
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">Cluster"):
            if cur:
                clusters.append(cur)
            cur = []
        elif line:
            m = LINE_RE.match(line)
            if not m:
                raise ValueError(f"cannot parse .clstr line: {line!r}")
            im = IDENT_RE.search(m.group(2))
            cur.append({"id": m.group(1), "is_rep": "*" in m.group(2),
                        "identity": float(im.group(1)) if im else None})
    if cur:
        clusters.append(cur)
    return clusters

def ref_info(pid):
    p = pid.split("|")  # s2|pid|cluster|role|label|ctype|species|contig|start
    return {"pid": p[1], "cluster": p[2], "role": p[3], "label": p[4],
            "ctype": p[5], "species": p[6],
            "start": int(p[8]) if p[8].isdigit() else None}

def test_info(pid):
    p = pid.split("|")  # BGCxxx|cN|start-end|strand|gene|desc|acc
    start = None
    if len(p) > 2 and "-" in p[2]:
        try:
            start = int(p[2].split("-")[0])
        except ValueError:
            pass
    return p[0], start

def lcs_len(a, b):
    prev = [0] * (len(b) + 1)
    for i in range(1, len(a) + 1):
        cur = [0] * (len(b) + 1)
        for j in range(1, len(b) + 1):
            cur[j] = prev[j - 1] + 1 if a[i - 1] == b[j - 1] else max(prev[j], cur[j - 1])
        prev = cur
    return prev[-1]

os.makedirs(TABLE_DIR, exist_ok=True)
protein_rows, best_by_thr, pair_rows_70, cluster_index = [], {}, [], {}

for thr, fname in THRESHOLDS:
    clusters = parse_clstr(os.path.join(CDHIT_DIR, fname))
    n_seq = sum(len(c) for c in clusters)
    n_ref = sum(1 for c in clusters for m in c if is_ref(m["id"]))
    # Training cluster index (includes all cm proteins)
    cidx = {}
    for c in clusters:
        for m in c:
            if is_ref(m["id"]):
                ri = ref_info(m["id"])
                if ri["role"] == "cm":
                    k = (ri["species"], ri["cluster"])
                    d = cidx.setdefault(k, {"size": 0, "type": ri["ctype"]})
                    d["size"] += 1
    assert len(cidx) == EXPECTED_CLUSTERS, f"threshold {thr}: training cluster count {len(cidx)} != {EXPECTED_CLUSTERS}"
    cluster_index = cidx

    rows, pair_stats, synteny_pairs = [], {}, {}
    for cl in clusters:
        refs = [m for m in cl if is_ref(m["id"])]
        tests = [m for m in cl if not is_ref(m["id"])]
        if not tests:
            continue
        rep = next((m for m in cl if m["is_rep"]), cl[0])
        rinfos = [ref_info(m["id"]) for m in refs]
        cm_infos = [i for i in rinfos if i["role"] == "cm"]
        cm_keys = {(i["species"], i["cluster"]) for i in cm_infos}
        rep_ri = ref_info(rep["id"]) if is_ref(rep["id"]) else None
        for t in tests:
            bgc, tstart = test_info(t["id"])
            row = {
                "threshold": thr, "test_bgc": bgc, "test_protein": t["id"],
                "test_start": tstart if tstart is not None else "",
                "hit": 1 if refs else 0, "hit_cm": 1 if cm_keys else 0,
                "identity": "", "rep_protein": "", "rep_role": "", "rep_label": "",
                "rep_cluster": "", "rep_species": "", "n_matched_clusters": len(cm_keys),
            }
            if refs and rep_ri:
                row["identity"] = t["identity"] if t["identity"] is not None else 100.0
                row["rep_protein"] = rep_ri["pid"]
                row["rep_role"] = rep_ri["role"]
                row["rep_label"] = rep_ri["label"]
                row["rep_cluster"] = rep_ri["cluster"]
                row["rep_species"] = rep_ri["species"]
            rows.append(row)
            for k in cm_keys:
                d = pair_stats.setdefault((bgc, k), {"matched": set(), "reps": set()})
                d["matched"].add(t["id"])
            for ci in cm_infos:
                pair_stats[(bgc, (ci["species"], ci["cluster"]))]["reps"].add(ci["pid"])
            if rep_ri and rep_ri["role"] == "cm" and tstart is not None and rep_ri["start"] is not None:
                synteny_pairs.setdefault((bgc, (rep_ri["species"], rep_ri["cluster"]))).append(
                    (tstart, rep_ri["start"]))
    assert len(rows) == EXPECTED_TEST_N, f"threshold {thr}: test rows {len(rows)} != {EXPECTED_TEST_N}"
    n_hit = sum(r["hit"] for r in rows)
    n_hit_cm = sum(r["hit_cm"] for r in rows)
    print(f"[{thr}%] seqs={n_seq}(expected {EXPECTED_REF_N + EXPECTED_TEST_N}) ref={n_ref} "
          f"hits={n_hit}/{EXPECTED_TEST_N} cm_hits={n_hit_cm}")
    protein_rows.extend(rows)

    bgc_total = {}
    for r in rows:
        bgc_total[r["test_bgc"]] = bgc_total.get(r["test_bgc"], 0) + 1
    scored = {}
    for (bgc, k), d in pair_stats.items():
        n_m, size, nt = len(d["matched"]), cluster_index[k]["size"], bgc_total[bgc]
        scored.setdefault(bgc, []).append({
            "cluster": f"{k[0]}|{k[1]}", "species": k[0], "cluster_id": k[1],
            "type": cluster_index[k]["type"], "size": size, "n_matched": n_m,
            "recall": round(n_m / nt, 3), "precision": round(len(d["reps"]) / size, 3),
            "jaccard": round(n_m / (nt + size - n_m), 3),
        })
    best_by_thr[thr] = {b: max(lst, key=lambda x: (x["recall"], x["jaccard"]))
                       for b, lst in scored.items()}
    if thr == "70":
        for bgc, lst in sorted(scored.items()):
            for e in sorted(lst, key=lambda x: (-x["recall"], -x["jaccard"]))[:5]:
                pair_rows_70.append(dict(e, test_bgc=bgc))

# ---------- BGC summary ----------
summary = []
for bgc in sorted(bgc_total):
    nt = bgc_total[bgc]
    by_thr = {thr: [r for r in protein_rows if r["test_bgc"] == bgc and r["threshold"] == thr]
              for thr, _ in THRESHOLDS}
    def rate(thr, field="hit"):
        return round(sum(r[field] for r in by_thr[thr]) / nt, 3)
    idents70 = [float(r["identity"]) for r in by_thr["70"] if r["hit"]]
    all_idents = [float(r["identity"]) for t, _ in THRESHOLDS for r in by_thr[t] if r["hit"]]
    b90 = best_by_thr["90"].get(bgc)
    b70 = best_by_thr["70"].get(bgc)
    b50 = best_by_thr["50"].get(bgc)
    r90 = b90["recall"] if b90 else 0.0
    r70 = b70["recall"] if b70 else 0.0
    r50 = b50["recall"] if b50 else 0.0
    if r90 >= 0.8:
        level = "near_duplicate"
    elif r70 >= 0.7:
        level = "close_homolog"
    elif r50 >= 0.5:
        level = "remote_homolog"
    else:
        level = "novel"
    sp = synteny_pairs.get((bgc, (b70["species"], b70["cluster_id"])), []) if b70 else []
    if len(sp) >= 2:
        A = [ref for _, ref in sorted(sp)]
        order = round(lcs_len(A, sorted(A)) / len(A), 3)
    elif len(sp) == 1:
        order = 1.0
    else:
        order = ""
    summary.append({
        "test_bgc": bgc, "n_proteins": nt,
        "hit_rate_90": rate("90"), "hit_rate_70": rate("70"), "hit_rate_50": rate("50"),
        "hit_cm_rate_90": rate("90", "hit_cm"),
        "hit_cm_rate_70": rate("70", "hit_cm"),
        "hit_cm_rate_50": rate("50", "hit_cm"),
        "mean_identity_70": round(mean(idents70), 1) if idents70 else "",
        "median_identity_70": round(median(idents70), 1) if idents70 else "",
        "max_identity_any": round(max(all_idents), 1) if all_idents else "",
        "best_cluster_70": b70["cluster"] if b70 else "",
        "best_cluster_type_70": b70["type"] if b70 else "",
        "best_cluster_size_70": b70["size"] if b70 else "",
        "n_matched_best_70": b70["n_matched"] if b70 else 0,
        "best_recall_70": r70,
        "best_precision_70": b70["precision"] if b70 else "",
        "best_jaccard_70": b70["jaccard"] if b70 else "",
        "best_recall_90": r90, "best_recall_50": r50,
        "order_score_70": order, "similarity_level": level,
    })

def write_csv(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

write_csv(os.path.join(TABLE_DIR, "protein_hits_stage2.csv"), protein_rows)
write_csv(os.path.join(TABLE_DIR, "cluster_hits_stage2_70.csv"), pair_rows_70)
write_csv(os.path.join(TABLE_DIR, "bgc_summary_stage2.csv"), summary)

assert len(summary) == EXPECTED_BGC_N, f"summary rows {len(summary)} != {EXPECTED_BGC_N}"
from collections import Counter
print(f"\nTotal BGCs: {len(summary)}")
print("similarity_level distribution:", dict(Counter(s["similarity_level"] for s in summary)))
print("best_cluster type distribution (70%):",
      dict(Counter(s["best_cluster_type_70"] for s in summary if s["best_cluster_70"])))
print("Written: protein_hits_stage2.csv, cluster_hits_stage2_70.csv, bgc_summary_stage2.csv")
```

## 8. Step 4: Generate the Analysis Report

Based on the three tables, write `results/tables/report_stage2.md`, which must include:

1. **Overview**: protein-level hit rates at the three thresholds (both the hit and hit_cm definitions)
2. **similarity_level distribution** (cluster level): list the level, best cluster, recall / jaccard / order_score for each of the 23 BGCs
3. **best cluster composition**: the species, type (saccharide / terpene / ...) and cluster size of the most similar training cluster
4. **Distinguishing hit roles**: the proportion of hits on cm (in-cluster) vs hits on flank (background) — a large number of flank-only hits means the test proteins are homologous to training background genes rather than to BGC content
5. **Synteny analysis**: "similar" BGCs with a low order_score (proteins similar but genes rearranged) are the hardest samples for Stage 2 boundary recovery; list them separately
6. **Cross-check against the Stage 1 report**: whether the level of the same test BGC is consistent between the two analyses; inconsistencies (e.g. S1 near duplicate but S2 novel) indicate that the leakage only affects the first step and not the second — explain each case
7. **Implications for model evaluation**: report near_duplicate BGCs separately on the Stage 2 boundary recovery metrics (IoU / gene-level F1); only the novel group reflects true generalization ability
8. **Limitations**: the approximate nature of CD-HIT greedy clustering; precision is underestimated because of the representative bias; 7,048 flank nodes have no sequence and are not in the database

## 9. Optional: Exact Re-check with DIAMOND

```bash
conda install -n cdhit -c bioconda diamond -y
mkdir -p results/diamond
diamond makedb --in data/prepared/stage2_train_ref.faa -d results/diamond/stage2_train
diamond blastp -q data/prepared/mibig_test_all.faa -d results/diamond/stage2_train.dmnd \
  -o results/diamond/test_vs_train.tsv -p 8 -e 1e-5 --max-target-seqs 1 \
  --outfmt 6 qseqid sseqid pident nident length qlen slen qstart qend sstart send evalue
```

Use `pident` and `length/qlen`, `length/slen` to re-check the approximate CD-HIT identity; when they disagree, take DIAMOND as authoritative and note it.

## 10. Known Pitfalls (must read)

1. **The description in the test header contains commas**: writing CSV must be done with the csv module (which adds quotes automatically).
2. **Training cluster IDs (c1, c2...) repeat across species**: the unique key of a cluster is `(species, Cluster_ID)`; never use Cluster_ID alone.
3. **Species names contain spaces / GCA accessions**: in the reference database header the species has already been converted to the underscore format (e.g. `Macleaya_cordata_GCA_002174775.1`); when parsing take field 6 (index 6), and do not take it from the Genome_ID column.
4. **`-i`/`-i2` direction**: `-i` is the training reference database, `-i2` the test query set.
5. **The `-n` of the 50% tier must be 3**.
6. **Acceptance numbers**: reference database 25,654; query set 211; total sequences in each `.clstr` 25,865; training clusters 974; `protein_hits_stage2.csv` 211 rows per tier (633 rows in total); `bgc_summary_stage2.csv` 23 rows.
7. If any assertion fails: stop execution and print the full comparison of actual versus expected values — do not silently skip.

---

## Appendix A: How the Reference Database stage2_train_ref.faa Was Generated (already done locally, for auditing)

Generation script: local `similarity_analysis/generate_stage2_ref.py` (run in the Windows environment that contains `plantismashList/`).

Data flow and rules:

1. Read `dataset_stage2_gnn_v2/processed/train.csv` (train split, 32,702 nodes)
2. Species resolution: match `Genome_ID` against `GC[FA]_\d+.\d+`; if it does not match (the bug where GCA species have Genome_ID = NA), fall back to matching the `Species` column (after converting to underscores)
3. Extract sequences from `plantismashList/<species directory>/*_protein.faa`: look up ProteinID directly in the first FAA field; for `XM_` transcript IDs try the same name with an `XP_` conversion (rescued 20 entries)
4. If an in-cluster node (Cluster_ID non-empty) lacks a sequence, error out and exit (0 missing in practice); if a flank node lacks a sequence, skip it and count it (7,048 in practice)
5. Output header: `>s2|ProteinID|cluster|role(cm/flank)|Stage1_Label|Cluster_Type|species|contig|Start`, with field cleaning (space/pipe → underscore, 0 occurrences in practice)

Generation result (verified): 25,654 entries = 22,630 cm + 3,024 flank; 974 training clusters; 16 species; 11.89M aa; 13.6MB.
