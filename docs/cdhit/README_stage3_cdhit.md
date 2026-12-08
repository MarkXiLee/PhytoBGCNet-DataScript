# Stage 3 CD-HIT Similarity Analysis Task Brief

> This document is the complete task specification for the executing AI on the Linux compute server.
> Goal: use CD-HIT-2D to evaluate the similarity between the MIBiG test set (23 BGCs / 211 proteins) and the Stage 3 product-type classification model training library (**1,291 complete BGCs / 30,838 proteins**),
> and upgrade to a **BGC sample-level + product-type concordance** analysis: for each test BGC, find the most similar training BGC, compute recall / precision / Jaccard / gene order conservation rate,
> and determine whether the product label of the most similar training BGC agrees with the known MIBiG product class of the test BGC.
> All "verified" numbers in this document come from local data checks; during execution they must be verified with assertions, and on failure stop and report — do not guess a fix.

---

## 0. Quick Overview of Differences from the Stage 1 / Stage 2 Task Briefs

If you have already run the Stage 1 / Stage 2 analyses (`stage1_cdhit/`, `stage2_cdhit/`), note five key differences:

| | Stage 1 | Stage 2 | Stage 3 (this task) |
|---|---|---|---|
| Reference library | Protein 3-class training set, 122,951 entries | GNN train nodes, 25,654 entries (cm+flank) | **Member proteins of 1,291 complete BGCs, 30,838 entries (no flank)** |
| Analysis unit | Protein level | Protein level + cluster level (974 training clusters) | Protein level + **BGC sample level (1,291 training BGCs)** |
| New metrics | — | Cluster recall/precision/Jaccard, order conservation rate | Sample-level metrics + **product-type concordance (label concordance)** |
| Reference library split | train, 18 species | train, 16 species | **v1 dataset split is all train (all 22 species)** |
| Sample unique key | — | (species, Cluster_ID) | **sample_id (S3_XXXX); cluster_id repeats across samples and cannot be used alone** |

Therefore: **it must be run independently; the Stage 1/2 .clstr results cannot be reused** (the reference library composition is completely different). The test query set is exactly the same (`mibig_test_all.faa` can be reused).

## 1. Background and Objective

Stage 3 model: takes as input the protein sequence set of the complete BGC assembled in step two, and uses Transformer + ESM-2 to predict the product type of that BGC (level-1 labels: saccharide / other / alkaloid / terpene / polyketide / fatty_acid).

Questions this task answers:

1. Sequence similarity between test BGC proteins and Stage 3 training BGC member proteins (protein level)
2. Whether each test BGC has a compositionally highly similar training BGC (sample-level recall / precision / Jaccard)
3. Whether the gene order of similar proteins is conserved (LCS order conservation rate)
4. **What the product label of the most similar training BGC is, and whether it agrees with the known MIBiG product class of the test BGC** — this is the core question specific to Stage 3: if the most similar training sample of a near_duplicate test BGC has a different label, the model will almost certainly predict "wrong" (but the error lies in the training label system, not the model); if the labels agree, the answer for that test BGC is something the model has "memorized"

**Prior mismatch between the test set and the training library (must read):**

- Of the 23 BGCs in the test set, **18 are terpene** (78%), whereas the training library has only 167/1,291 terpene (12.9%), while saccharide accounts for 36.4%
- The species of the test BGCs (Arabidopsis thaliana, Solanum, Hordeum, Jatropha, Taxus, Ricinus, Nicotiana, Spinacia, Brassica, red algae, etc.) are **all absent from the 22 training species** — there is no direct species-level leakage, but related genera exist (e.g. test Solanum tuberosum/habrochaites vs training Solanum lycopersicum; test Hordeum vs training Oryza/Sorghum/Zea, same family)

**Explicitly do NOT do the following:**

- Do not reverse the `-i` (reference library) / `-i2` (query library) direction
- Do not run only one threshold (three tiers are required: 90 / 70 / 50)
- Do not modify any input files; write outputs only to `results/`
- Do not re-parse the produced CSVs with a simple `split(',')` (the description field of the test headers contains commas)
- Do not use cluster_id (c1, c2...) as the unique key of training BGCs — **sample_id (S3_XXXX) must be used**

## 2. Files to Upload to the Server

| Local path (Windows) | Server target path | Size | Notes |
|---|---|---:|---|
| `similarity_analysis/README_stage3_cdhit.md` | `stage3_cdhit/README.md` | <1MB | This document |
| `similarity_analysis/stage3_train_ref.faa` | `stage3_cdhit/data/prepared/stage3_train_ref.faa` | 16.4MB | **Pre-generated reference library** (see Appendix A for the generation method) |
| `dataset_stage3_product_type_v1/cdhit/test_bgc_proteins.faa` | `stage3_cdhit/data/prepared/mibig_test_all.faa` | 0.11MB | Test set, 211 proteins (verified to be identical to the merge of the 23 faa files in `MibigData/testBGC/`; can also be copied from `data/prepared/mibig_test_all.faa` of stage1/stage2) |

Note: the Stage 3 reference library comes from `dataset_stage3_product_type_v1/all_proteins.faa` (16.8MB) joined with the labels/types in `metadata.csv`; filtering, header rewriting and validation have been completed locally, so the server uses this FASTA directly.

Server directory structure (execute from inside the `stage3_cdhit/` directory):

```text
stage3_cdhit/
├── README.md
├── data/
│   └── prepared/
│       ├── stage3_train_ref.faa  # uploaded (30,838 proteins / 1,291 BGCs)
│       └── mibig_test_all.faa   # uploaded (211 proteins / 23 BGCs)
├── scripts/
│   ├── run_cdhit.sh
│   └── parse_stage3.py
└── results/
    ├── cdhit/                   # cd-hit-2d output
    ├── diamond/                 # optional
    └── tables/                  # final tables + report
```

## 3. Input Data Specifications (verified)

### 3.1 Test set (query): 23 BGCs / 211 proteins

Identical to Stage 1 / Stage 2. Header format (`|`-separated, no spaces, description contains commas):

```text
>BGC0000669.3|c1|1-1584|-|AT5G42580|cytochrome_P450,_family_705,_subfamily_A,_polypeptide_12|NP_199072.1
 └field 0: BGC accession  └field 1: region  └field 2: coordinates (use start for gene ordering)  └field 3: strand  └field 4: gene ID  └field 5: description  └field 6: protein acc
```

Protein counts per BGC (total 211): BGC0000669.3:4, BGC0000670.4:6, BGC0001313.3:30, BGC0001314.3:19, BGC0001321.3:14, BGC0001324.3:14, BGC0001756.3:7, BGC0001974.2:5, BGC0001997.3:14, BGC0002393.2:17, BGC0002394.2:6, BGC0002395.2:14, BGC0002397.2:2, BGC0002398.2:3, BGC0002400.2:3, BGC0002401.2:9, BGC0002402.2:5, BGC0002403.2:4, BGC0002644.2:3, BGC0002721.2:4, BGC0002722.2:22, BGC0002723.2:2, BGC0002724.2:4

**MIBiG product classes of the 23 test BGCs** (checked locally against `MibigData/plant_BGC/plant_BGC_info.csv` + GBK; this mapping is already built into the parsing script, see the full table in Appendix B):

- Terpene: 18
- Alkaloid: 2 (BGC0001974.2 kainic acid, BGC0002644.2 domoic acid, both red-algae-derived kainoids)
- Polyketide: 1 (BGC0002403.2 β-Diketones)
- Saccharide: 1 (BGC0002721.2 hydroxynitrile glucosides)
- Multi-class: 1 (BGC0002722.2 α-chaconine/α-solanine, annotated by MIBiG as Alkaloid; Terpene; Saccharide)

### 3.2 Reference library (reference): stage3_train_ref.faa

Source: `dataset_stage3_product_type_v1/all_proteins.faa` (30,838 proteins) + `metadata.csv` (1,291 BGC samples, **split is all train, no val/test**).

**Sample composition (verified):**

| Item | Value |
|---|---:|
| BGC samples | **1,291** (sample_id S3_0001–S3_1291) |
| Proteins | **30,838** (= all entries of all_proteins.faa, 0 missing, 0 duplicate headers) |
| Total amino acids | 14,083,165 |
| Proteins per BGC | min=3 / median=17 / max=196 |
| Species | 22 (all training species) |
| Header vs metadata protein count consistency | 1,291/1,291 fully consistent |

**Level-1 label distribution (train = whole library):** saccharide=470, other=260, alkaloid=197, terpene=167, polyketide=106, fatty_acid=91

**Species distribution (top):** Musa_acuminata_AAA_Group=150, Papaver_somniferum=104, Tripterygium_wilfordii=73, Cryptomeria_japonica=71, Oryza_sativa_Japonica_Group=69, Sorghum_bicolor=69, Zea_mays=62, Citrus_sinensis=62, Solanum_lycopersicum=59, Camellia_sinensis=57, Vitis_vinifera=55, Lotus_japonicus=55, Manihot_esculenta=51, Helianthus_annuus=46, the remaining 8 species 24–46

**plantiSMASH raw cluster types (cluster_type_raw, 77 combinations) top:** saccharide=414, cyclopeptide=211, alkaloid=109, terpene=108, fatty_acid=84, polyketide=70, lignan=34, the rest are hybrid combinations

**FASTA header format (8 `|`-separated fields, verified that all 30,838 entries are valid and contain no spaces):**

```text
>s3|{sample_id}|{protein_id}|{gene_order}|{species}|{cluster_id}|{product_label_level1}|{cluster_type_raw}
Example: >s3|S3_0001|KAH8973423.1|1|Sphagnum_fallax|c1|other|cyclopeptide
       └1     └2            └3  └4              └5  └6     └7
Fields: s3 | sample_id(S3_XXXX) | protein acc | gene order within BGC (1..N) | species | cluster ID | level-1 label | plantiSMASH cluster type
```

**Known facts (must be stated in the report):**

1. The split column of the v1 dataset metadata is all `train` (1,291/1,291), i.e. Stage 3 still needs to split val/test itself before formal training; for this similarity analysis it is reasonable to use the whole library as reference (all samples will enter training), but if the split is redone later, the reference library should be regenerated (keeping only the new train split).
2. The cluster set retains 1,291 of the 1,448 plantiSMASH clusters (57 were removed due to label/evidence issues); the label evidence level is medium (mapped from plantiSMASH cluster types, not confirmed one by one from the literature).
3. The sample unique key is sample_id; cluster_id (c1, c2...) repeats across samples and must never be used alone.
4. The reference library differs from the 974 training clusters (16 species) of Stage 2: this library contains all 22 species, all BGC member proteins, and no flank background. A Stage 3 hit rate ≥ Stage 2 is expected (the reference library is larger and purer) and does not indicate a change in the test set.

## 4. Environment Setup

```bash
conda create -n cdhit -c bioconda -c conda-forge cd-hit python=3.11 -y
conda activate cdhit
```

(If the Stage 1/2 `cdhit` environment already exists, it can be reused directly.) The parsing script uses only the Python standard library.

## 5. Step 1: Query Set Verification

`data/prepared/mibig_test_all.faa` has been uploaded with the task (211 proteins / 23 BGCs, header-by-header identical to the original 23 faa files, verified locally). Run the following quick checks (no script needed, one command each):

```bash
grep -c '^>' data/prepared/mibig_test_all.faa   # must output 211
grep -c '^>' data/prepared/stage3_train_ref.faa # must output 30838
```

If the numbers do not match: stop and report; do not continue.

## 6. Step 2: Run CD-HIT-2D

Save as `scripts/run_cdhit.sh` and execute:

```bash
#!/usr/bin/env bash
set -euo pipefail
mkdir -p results/cdhit results/tables

# Tier 1: 90% identity, coverage 0.8 (strict, near-duplicate)
cd-hit-2d -i data/prepared/stage3_train_ref.faa \
          -i2 data/prepared/mibig_test_all.faa \
          -o results/cdhit/s3_id90.faa \
          -c 0.90 -n 5 -G 0 -aS 0.8 -aL 0.8 -g 1 -d 0 -T 8 -M 0 \
          > results/cdhit/s3_id90.log 2>&1

# Tier 2: 70% identity, coverage 0.7 (close homology)
cd-hit-2d -i data/prepared/stage3_train_ref.faa \
          -i2 data/prepared/mibig_test_all.faa \
          -o results/cdhit/s3_id70.faa \
          -c 0.70 -n 5 -G 0 -aS 0.7 -aL 0.7 -g 1 -d 0 -T 8 -M 0 \
          > results/cdhit/s3_id70.log 2>&1

# Tier 3: 50% identity, coverage 0.5 (remote homology; word size must be reduced to 3)
cd-hit-2d -i data/prepared/stage3_train_ref.faa \
          -i2 data/prepared/mibig_test_all.faa \
          -o results/cdhit/s3_id50.faa \
          -c 0.50 -n 3 -G 0 -aS 0.5 -aL 0.5 -g 1 -d 0 -T 8 -M 0 \
          > results/cdhit/s3_id50.log 2>&1

wc -l results/cdhit/*.clstr
```

Parameter semantics are the same as in Stage 1/2 (`-i` = reference library, 30,838 entries; `-i2` = query library, 211 entries; `-G 0` local alignment; `-g 1` accurate mode; `-d 0` full ID; `-n 3` for the 50% tier). The reference library has 31K entries; all three tiers run within minutes.

**cd-hit-2d semantics (basis for parsing)**: db1 is first clustered on its own (the representative is always a reference protein), then db2 entries are aligned one by one against the representatives — similar ones join that cluster, dissimilar ones form new clusters of their own. A test protein sharing a cd-hit cluster with any reference protein in the cluster ⇒ a hit; the `at NN%` in `.clstr` is the approximate identity to the cluster representative.

## 7. Step 3: Parsing, BGC-Level Aggregation and Product-Type Concordance

Save as `scripts/parse_stage3.py` and execute. Metric definitions:

- **matched(t,s)**: the number of test proteins in test BGC t that share a cd-hit cluster with the proteins of training sample s (inclusive: all proteins of s within the same cd-hit cluster count as matched, not only the representative)
- **recall(t,s)** = matched / |t|; **precision(t,s)** = number of distinct reference proteins in s that were hit / |s| (biased by cd-hit representatives, an **underestimate**); **jaccard(t,s)** = matched / (|t| + |s| − matched)
- **best match**: the maximum by (recall, jaccard)
- **order_score**: sort the matched pairs by the test gene Start to obtain the reference gene_order sequence A; order_score = LCS(A, sorted(A)) / |A| (pairing based on cluster representatives; 1.0 = order fully conserved)
- **label_concordance_70**: the product_label of the 70%-tier best match sample ∈ the MIBiG class mapping set of the test BGC ⇒ `concordant`, otherwise `discordant`, no best match ⇒ `no_match`. Multi-class test BGCs (BGC0002722.2) are judged by set membership
- **label_votes_70**: for all matched (t,s) pairs at the 70% tier, the number of matched proteins aggregated by sample label (format "terpene:12,saccharide:3"), reflecting "what the similar content is labeled as in the training library"
- **similarity_level** (sample level, judged tier by tier): near_duplicate: best_recall_90 ≥ 0.8; close_homolog: best_recall_70 ≥ 0.7; remote_homolog: best_recall_50 ≥ 0.5; novel: everything else

```python
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Step 3: parse .clstr → protein-level hit table + BGC sample-level pair table + BGC summary table (with product-type concordance).
Run from the stage3_cdhit/ directory."""
import csv
import os
import re
from collections import Counter
from statistics import mean, median

CDHIT_DIR = "results/cdhit"
TABLE_DIR = "results/tables"
THRESHOLDS = [("90", "s3_id90.clstr"), ("70", "s3_id70.clstr"), ("50", "s3_id50.clstr")]
EXPECTED_TEST_N = 211
EXPECTED_REF_N = 30838
EXPECTED_SAMPLES = 1291
EXPECTED_BGC_N = 23

# MIBiG product class → stage3 level-1 label mapping for the 23 test BGCs (source: README Appendix B)
TEST_LABELS = {
    "BGC0000669.3": {"terpene"}, "BGC0000670.4": {"terpene"},
    "BGC0001313.3": {"terpene"}, "BGC0001314.3": {"terpene"},
    "BGC0001321.3": {"terpene"}, "BGC0001324.3": {"terpene"},
    "BGC0001756.3": {"terpene"}, "BGC0001974.2": {"alkaloid"},
    "BGC0001997.3": {"terpene"}, "BGC0002393.2": {"terpene"},
    "BGC0002394.2": {"terpene"}, "BGC0002395.2": {"terpene"},
    "BGC0002397.2": {"terpene"}, "BGC0002398.2": {"terpene"},
    "BGC0002400.2": {"terpene"}, "BGC0002401.2": {"terpene"},
    "BGC0002402.2": {"terpene"}, "BGC0002403.2": {"polyketide"},
    "BGC0002644.2": {"alkaloid"}, "BGC0002721.2": {"saccharide"},
    "BGC0002722.2": {"alkaloid", "terpene", "saccharide"},
    "BGC0002723.2": {"terpene"}, "BGC0002724.2": {"terpene"},
}

LINE_RE = re.compile(r"^\d+\t\d+aa, >(\S+)(.*?)\s*$")
IDENT_RE = re.compile(r"at ([\d.]+)%")
is_ref = lambda pid: pid.startswith("s3|")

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
                raise ValueError(f"Cannot parse .clstr line: {line!r}")
            im = IDENT_RE.search(m.group(2))
            cur.append({"id": m.group(1), "is_rep": "*" in m.group(2),
                        "identity": float(im.group(1)) if im else None})
    if cur:
        clusters.append(cur)
    return clusters

def ref_info(pid):
    p = pid.split("|")  # s3|sample|protein|order|species|cluster|label|ctype
    return {"sample": p[1], "pid": p[2],
            "order": int(p[3]) if p[3].isdigit() else None,
            "species": p[4], "cluster": p[5], "label": p[6], "ctype": p[7]}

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
protein_rows, best_by_thr, pair_rows_70, sample_index = [], {}, [], {}

for thr, fname in THRESHOLDS:
    clusters = parse_clstr(os.path.join(CDHIT_DIR, fname))
    n_seq = sum(len(c) for c in clusters)
    n_ref = sum(1 for c in clusters for m in c if is_ref(m["id"]))
    # Training sample index (all proteins) + label consistency check
    sidx = {}
    label_conflict = []
    for c in clusters:
        for m in c:
            if is_ref(m["id"]):
                ri = ref_info(m["id"])
                d = sidx.setdefault(ri["sample"], {"size": 0, "label": ri["label"],
                                                    "species": ri["species"], "ctype": ri["ctype"]})
                d["size"] += 1
                if d["label"] != ri["label"] or d["species"] != ri["species"]:
                    label_conflict.append(ri["sample"])
    assert len(sidx) == EXPECTED_SAMPLES, f"threshold {thr}: training sample count {len(sidx)} != {EXPECTED_SAMPLES}"
    assert not label_conflict, f"threshold {thr}: inconsistent sample label/species: {sorted(set(label_conflict))[:5]}"
    sample_index = sidx

    rows, pair_stats, synteny_pairs = [], {}, {}
    for cl in clusters:
        refs = [m for m in cl if is_ref(m["id"])]
        tests = [m for m in cl if not is_ref(m["id"])]
        if not tests:
            continue
        rep = next((m for m in cl if m["is_rep"]), cl[0])
        rinfos = [ref_info(m["id"]) for m in refs]
        s_keys = {i["sample"] for i in rinfos}
        rep_ri = ref_info(rep["id"]) if is_ref(rep["id"]) else None
        for t in tests:
            bgc, tstart = test_info(t["id"])
            row = {
                "threshold": thr, "test_bgc": bgc, "test_protein": t["id"],
                "test_start": tstart if tstart is not None else "",
                "hit": 1 if refs else 0,
                "identity": "", "rep_protein": "", "rep_sample": "",
                "rep_label": "", "rep_species": "", "rep_ctype": "",
                "n_matched_samples": len(s_keys),
            }
            if refs and rep_ri:
                row["identity"] = t["identity"] if t["identity"] is not None else 100.0
                row["rep_protein"] = rep_ri["pid"]
                row["rep_sample"] = rep_ri["sample"]
                row["rep_label"] = rep_ri["label"]
                row["rep_species"] = rep_ri["species"]
                row["rep_ctype"] = rep_ri["ctype"]
            rows.append(row)
            for ri in rinfos:
                d = pair_stats.setdefault((bgc, ri["sample"]), {"matched": set(), "reps": set()})
                d["matched"].add(t["id"])
                d["reps"].add(ri["pid"])
            if rep_ri and tstart is not None and rep_ri["order"] is not None:
                synteny_pairs.setdefault((bgc, rep_ri["sample"])).append((tstart, rep_ri["order"]))
    assert len(rows) == EXPECTED_TEST_N, f"threshold {thr}: test rows {len(rows)} != {EXPECTED_TEST_N}"
    n_hit = sum(r["hit"] for r in rows)
    print(f"[{thr}%] seqs={n_seq}(expected {EXPECTED_REF_N + EXPECTED_TEST_N}) ref={n_ref} hits={n_hit}/{EXPECTED_TEST_N}")
    protein_rows.extend(rows)

    bgc_total = {}
    for r in rows:
        bgc_total[r["test_bgc"]] = bgc_total.get(r["test_bgc"], 0) + 1
    scored = {}
    for (bgc, s), d in pair_stats.items():
        n_m, size, nt = len(d["matched"]), sample_index[s]["size"], bgc_total[bgc]
        scored.setdefault(bgc, []).append({
            "sample": s, "species": sample_index[s]["species"],
            "ctype": sample_index[s]["ctype"], "label": sample_index[s]["label"],
            "size": size, "n_matched": n_m,
            "recall": round(n_m / nt, 3), "precision": round(len(d["reps"]) / size, 3),
            "jaccard": round(n_m / (nt + size - n_m), 3),
        })
    best_by_thr[thr] = {b: max(lst, key=lambda x: (x["recall"], x["jaccard"]))
                        for b, lst in scored.items()}
    if thr == "70":
        all_scored_70 = scored        # all sample pairs (used for label_votes)
        synteny_70 = synteny_pairs     # snapshot of the 70%-tier synteny data
        for bgc, lst in sorted(scored.items()):
            for e in sorted(lst, key=lambda x: (-x["recall"], -x["jaccard"]))[:5]:
                pair_rows_70.append(dict(e, test_bgc=bgc))

# ---------- BGC summary (with product-type concordance) ----------
summary = []
for bgc in sorted(bgc_total):
    nt = bgc_total[bgc]
    truth = TEST_LABELS[bgc]
    by_thr = {thr: [r for r in protein_rows if r["test_bgc"] == bgc and r["threshold"] == thr]
              for thr, _ in THRESHOLDS}
    def rate(thr):
        return round(sum(r["hit"] for r in by_thr[thr]) / nt, 3)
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
    # Product-type concordance (70%-tier best match)
    if b70:
        conc = "concordant" if b70["label"] in truth else "discordant"
    else:
        conc = "no_match"
    # 70%-tier label votes (all sample pairs, weighted by number of matched proteins)
    votes = Counter()
    for e in all_scored_70.get(bgc, []):
        votes[e["label"]] += e["n_matched"]
    votes_str = ",".join(f"{k}:{v}" for k, v in votes.most_common())
    sp = synteny_70.get((bgc, b70["sample"]), []) if b70 else []
    if len(sp) >= 2:
        A = [o for _, o in sorted(sp)]
        order = round(lcs_len(A, sorted(A)) / len(A), 3)
    elif len(sp) == 1:
        order = 1.0
    else:
        order = ""
    summary.append({
        "test_bgc": bgc, "n_proteins": nt,
        "mibig_labels": ";".join(sorted(truth)),
        "hit_rate_90": rate("90"), "hit_rate_70": rate("70"), "hit_rate_50": rate("50"),
        "mean_identity_70": round(mean(idents70), 1) if idents70 else "",
        "median_identity_70": round(median(idents70), 1) if idents70 else "",
        "max_identity_any": round(max(all_idents), 1) if all_idents else "",
        "best_sample_70": b70["sample"] if b70 else "",
        "best_sample_species_70": b70["species"] if b70 else "",
        "best_sample_ctype_70": b70["ctype"] if b70 else "",
        "best_sample_label_70": b70["label"] if b70 else "",
        "best_sample_size_70": b70["size"] if b70 else "",
        "n_matched_best_70": b70["n_matched"] if b70 else 0,
        "best_recall_70": r70,
        "best_precision_70": b70["precision"] if b70 else "",
        "best_jaccard_70": b70["jaccard"] if b70 else "",
        "best_recall_90": r90, "best_recall_50": r50,
        "label_concordance_70": conc, "label_votes_70": votes_str,
        "order_score_70": order, "similarity_level": level,
    })

def write_csv(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

write_csv(os.path.join(TABLE_DIR, "protein_hits_stage3.csv"), protein_rows)
write_csv(os.path.join(TABLE_DIR, "sample_hits_stage3_70.csv"), pair_rows_70)
write_csv(os.path.join(TABLE_DIR, "bgc_summary_stage3.csv"), summary)

assert len(summary) == EXPECTED_BGC_N, f"summary rows {len(summary)} != {EXPECTED_BGC_N}"
print(f"\nTotal BGCs: {len(summary)}")
print("similarity_level distribution:", dict(Counter(s["similarity_level"] for s in summary)))
print("label_concordance_70 distribution:", dict(Counter(s["label_concordance_70"] for s in summary)))
print("Grouped by MIBiG class:")
for lab in sorted({l for s in summary for l in s["mibig_labels"].split(";")}):
    sub = [s for s in summary if lab in s["mibig_labels"].split(";")]
    print(f"  {lab}: n={len(sub)}, level={dict(Counter(s['similarity_level'] for s in sub))}, "
          f"concordance={dict(Counter(s['label_concordance_70'] for s in sub))}")
print("Written: protein_hits_stage3.csv, sample_hits_stage3_70.csv, bgc_summary_stage3.csv")
```

## 8. Step 4: Generate the Analysis Report

Based on the three tables, write `results/tables/report_stage3.md`, which must include:

1. **Overview**: protein-level hit rates at the three thresholds (the reference library consists purely of BGC member proteins, with no cm/flank distinction, so compare directly against the Stage 1/2 hit_cm definition)
2. **similarity_level distribution**: list for each of the 23 BGCs the level, the best match sample (S3 ID + species + plantiSMASH type), recall / jaccard / order_score
3. **Product-type concordance (core section for Stage 3)**:
   - Lists of concordant / discordant / no_match BGCs
   - **Case-by-case analysis of discordant samples**: high similarity but different labels (e.g. a test terpene BGC whose best match is a saccharide sample); these are systematic-risk samples for the Stage 3 model — the model will "answer wrong" even if it perfectly learns the training distribution
   - Interpretation of label_votes_70: what class the similar content of a test BGC is predominantly labeled as in the training library
4. **Label-space mismatch analysis**: test set 78% terpene vs training library 12.9% terpene; whether the best matches of terpene test BGCs are concentrated on terpene training samples; whether similar training material for saccharide/polyketide/alkaloid test BGCs is sufficient
5. **Synteny analysis**: list separately the "similar" BGCs with low order_score (proteins similar but genes rearranged)
6. **Cross-reference with the Stage 1 / Stage 2 reports**: whether the level of the same test BGC is consistent across the three analyses; the Stage 3 hit rate is in theory ≥ Stage 2 (the reference library is larger and contains all species), with the difference partly due to 22 vs 16 species coverage and the removal of flanks; describe separately the hit changes for species that differ by split, such as Amborella (S1=val/S2=train species)
7. **Implications for model evaluation**:
   - near_duplicate and concordant BGCs: getting the product type right does not count as generalization ability
   - near_duplicate and discordant BGCs: expected-error samples, classify them separately during evaluation
   - novel BGCs (no best match at any tier, or low recall): these are the true measurement of Stage 3 generalization ability
   - Red-algal BGC0001974.2 / BGC0002644.2 (alkaloid, kainoid): the training library has no red-algal material, so their performance represents cross-clade generalization
8. **Limitations**: the approximate nature of CD-HIT greedy clustering; precision is underestimated due to representative bias; the v1 dataset split is all train (must be redone after a future split); label evidence level medium (mapped from plantiSMASH cluster types)

## 9. Optional: Exact Recheck with DIAMOND

```bash
conda install -n cdhit -c bioconda diamond -y
mkdir -p results/diamond
diamond makedb --in data/prepared/stage3_train_ref.faa -d results/diamond/stage3_train
diamond blastp -q data/prepared/mibig_test_all.faa -d results/diamond/stage3_train.dmnd \
  -o results/diamond/test_vs_train.tsv -p 8 -e 1e-5 --max-target-seqs 1 \
  --outfmt 6 qseqid sseqid pident nident length qlen slen qstart qend sstart send evalue
```

Use `pident` and `length/qlen`, `length/slen` to recheck the approximate identity from CD-HIT; if they disagree, take DIAMOND as authoritative and note it.

## 10. Known Pitfalls (must read)

1. **The description in test headers contains commas**: writing CSVs must use the csv module (which quotes automatically).
2. **The unique key of a training BGC is sample_id (S3_XXXX, header field 1)**; cluster_id (c1...) repeats across samples, so cluster_id alone must never be used.
3. **The reference library header has 8 fields** (s3|sample|protein|order|species|cluster|label|ctype), which differs from the 9 fields of Stage 2 (s2|pid|cluster|role|label|ctype|species|contig|start); do not reuse the Stage 2 field indices.
4. **`-i`/`-i2` direction**: `-i` is the training reference library, `-i2` is the test query library.
5. **The `-n` of the 50% tier must be 3**.
6. **Acceptance numbers**: reference library 30,838; query library 211; total sequences per `.clstr` 31,049; training samples 1,291; `protein_hits_stage3.csv` 211 rows per tier (633 rows in total); `sample_hits_stage3_70.csv` at most 5 rows per test BGC (≤115 rows); `bgc_summary_stage3.csv` 23 rows.
7. If any assertion fails: stop execution and print the full comparison of actual vs expected values; do not silently skip.

---

## Appendix A: Generation Method of the Reference Library stage3_train_ref.faa (completed locally, for audit)

Generation script: local `similarity_analysis/generate_stage3_ref.py` (run in the Windows environment containing `dataset_stage3_product_type_v1/`).

Data flow and rules:

1. Read `dataset_stage3_product_type_v1/metadata.csv` (1,291 rows; split is all train; level-1 label distribution saccharide=470/other=260/alkaloid=197/terpene=167/polyketide=106/fatty_acid=91)
2. Read `all_proteins.faa` (30,838 proteins, 9-field header: sample_id|protein_id|gene_id|gene_order|strand|gene_type|pfam|species|cluster_id; verified 0 bad headers, 0 duplicates, samples fully matching metadata, per-sample protein counts consistent with the protein_count column)
3. Because the split is all train, all samples enter the library; join species / product_label_level1 from metadata and parse cluster_type_raw from notes
4. Output header: `>s3|{sample_id}|{protein_id}|{gene_order}|{species}|{cluster_id}|{label}|{cluster_type_raw}`, sequences kept as-is (uppercase, `*` removed)

Generation result (verified): 30,838 entries / 1,291 samples / 14,083,165 aa / 16.4MB; within-sample label and species consistency 100%.

## Appendix B: MIBiG Product Class Mapping Table for the 23 Test BGCs

Source: local `MibigData/plant_BGC/plant_BGC_info.csv` (fetched from MIBiG 4.0) + DEFINITION/ORGANISM checks of `mibig_gbk_4.0/*.gbk` (BGC0001974 and BGC0002644 are not in plant_BGC_info.csv and were filled in from the GBK files; both are red-algae-derived kainoids, assigned to Alkaloid by MIBiG). This mapping is already built into `TEST_LABELS` in the parsing script `parse_stage3.py`.

| Test BGC | Species | Compound | MIBiG class | Mapped stage3 label | Proteins |
|---|---|---|---|---|---:|
| BGC0000669.3 | Arabidopsis thaliana | marneral | Terpene | terpene | 4 |
| BGC0000670.4 | A. thaliana | thalianol; thaliandiol | Terpene | terpene | 6 |
| BGC0001313.3 | A. thaliana | arabidiol-baruol | Terpene | terpene | 30 |
| BGC0001314.3 | A. thaliana | tirucalla | Terpene | terpene | 19 |
| BGC0001321.3 | Solanum habrochaites | monoterpenes-diterpenes | Terpene | terpene | 14 |
| BGC0001324.3 | S. pimpinellifolium | monoterpenes-diterpenes | Terpene | terpene | 14 |
| BGC0001756.3 | A. thaliana | retigeranin; arathanatriene | Terpene | terpene | 7 |
| BGC0001974.2 | Digenea simplex (red alga) | kainic acid | Alkaloid | alkaloid | 5 |
| BGC0001997.3 | Nicotiana tabacum | capsidiol | Terpene | terpene | 14 |
| BGC0002393.2 | Ricinus communis | casbene and others (6 in total) | Terpene | terpene | 17 |
| BGC0002394.2 | Taxus chinensis | taxa-4(5),11(12)-diene and others | Terpene | terpene | 6 |
| BGC0002395.2 | Hordeum vulgare | hordediene and others (3 in total) | Terpene | terpene | 14 |
| BGC0002397.2 | A. thaliana | astallatene | Terpene | terpene | 2 |
| BGC0002398.2 | A. thaliana | ent-quiannuatene | Terpene | terpene | 3 |
| BGC0002400.2 | Brassica oleracea | boleracene | Terpene | terpene | 3 |
| BGC0002401.2 | A. thaliana | euphol | Terpene | terpene | 9 |
| BGC0002402.2 | Spinacia oleracea | yossosides | Terpene | terpene | 5 |
| BGC0002403.2 | Hordeum vulgare | β-Diketones | Polyketide | polyketide | 4 |
| BGC0002644.2 | Chondria armata (red alga) | domoic acid | Alkaloid | alkaloid | 3 |
| BGC0002721.2 | Hordeum vulgare | hydroxynitrile glucosides | Saccharide | saccharide | 4 |
| BGC0002722.2 | Solanum tuberosum | α-chaconine; α-solanine | Alkaloid; Terpene; Saccharide | Multi-class (set-based judgment) | 22 |
| BGC0002723.2 | Jatropha curcas | casbene | Terpene | terpene | 2 |
| BGC0002724.2 | Jatropha curcas | casbene | Terpene | terpene | 4 |

Test set class composition: terpene 18 / alkaloid 2 / polyketide 1 / saccharide 1 / multi-class 1 (total 23).

Note: the training library species (22) have **zero overlap** with the species in the table above — no direct species-level leakage; but related genera exist (Solanum, Brassicaceae, Poaceae), so the "close homology" in the report should be interpreted in this context.
