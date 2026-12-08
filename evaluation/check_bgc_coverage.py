# -*- coding: utf-8 -*-
"""Check the amino acid sequence coverage of known BGCs and the product prediction of the hit clusters"""
import json
import csv
import os
from collections import Counter

PRED_CSV = os.environ.get("PHYTOBGC_PRED_CSV", "MibigData/testData/final_bgc_predictions.csv")
BGC_JSON = os.environ.get("PHYTOBGC_BGC_JSON", "MibigData/high_completeness_bgcs_info.json")

# Read the prediction results
prob_cols = ["prob_alkaloid", "prob_fatty_acid", "prob_other",
             "prob_polyketide", "prob_saccharide", "prob_terpene"]

preds = []
with open(PRED_CSV, newline="", encoding="utf-8") as f:
    for row in csv.DictReader(f):
        genes = [g.strip() for g in row["gene_ids"].split(",") if g.strip()]
        preds.append({
            "cluster_id": row["Predicted_Cluster_ID"],
            "contig": row["contig_id"],
            "start": int(row["bgc_start"]),
            "end": int(row["bgc_end"]),
            "genes": set(genes),
            "n_genes": int(row["n_genes"]),
            "product_type": row["product_type"],
            "product_confidence": float(row["product_confidence"]),
            "mean_edge_score": float(row["mean_edge_score"]),
            "labels": [l.strip() for l in row["stage1_labels"].split(",")],
            "probs": {c[5:]: float(row[c]) for c in prob_cols},
        })

# Build a gene ID -> list of predicted clusters covering it index
gene_to_preds = {}
for p in preds:
    for g in p["genes"]:
        gene_to_preds.setdefault(g, []).append(p)

# Read the known BGCs
with open(BGC_JSON, encoding="utf-8") as f:
    bgcs = json.load(f)

print("=" * 100)
for bgc in bgcs:
    np_ids = bgc["matched_np_ids"]
    compounds = ",".join(bgc["product_info"]["compounds"])
    classes = ",".join(bgc["product_info"]["biosynthesis_classes"])
    print(f"\n### {bgc['bgc_id']}  (product: {compounds} | class: {classes})")
    print(f"{len(np_ids)} amino acid sequences in total")

    covered, uncovered = [], []
    for np_id in np_ids:
        hit_preds = gene_to_preds.get(np_id)
        if hit_preds:
            covered.append((np_id, hit_preds))
        else:
            uncovered.append(np_id)

    print(f"-- Covered by predictions: {len(covered)}/{len(np_ids)} ({len(covered)/len(np_ids)*100:.1f}%)")

    # Coverage details: which predicted clusters each gene falls into
    print("-- Coverage details:")
    for np_id, hit_preds in covered:
        info = "; ".join(
            f"{h['cluster_id']}({h['contig']},{h['start']}-{h['end']},predicted type={h['product_type']})"
            for h in hit_preds
        )
        print(f"   {np_id:18s} -> {info}")

    if uncovered:
        print("-- Uncovered sequences:")
        for np_id in uncovered:
            print(f"   {np_id}")
    else:
        print("-- Fully covered, nothing missing")
print("\n" + "=" * 100)

# Summary table
print("\nSummary:")
print(f"{'BGC_ID':14s} {'Product':28s} {'Seqs':>4s} {'Cov':>4s} {'Coverage':>7s}")
for bgc in bgcs:
    np_ids = bgc["matched_np_ids"]
    n_cov = sum(1 for g in np_ids if g in gene_to_preds)
    compounds = ",".join(bgc["product_info"]["compounds"])
    print(f"{bgc['bgc_id']:14s} {compounds:28s} {len(np_ids):4d} {n_cov:4d} {n_cov/len(np_ids)*100:6.1f}%")

# Overall metrics
total = sum(len(b["matched_np_ids"]) for b in bgcs)
total_cov = sum(1 for b in bgcs for g in b["matched_np_ids"] if g in gene_to_preds)
bgc_full = sum(1 for b in bgcs if all(g in gene_to_preds for g in b["matched_np_ids"]))
print(f"{'Total':14s} {'':28s} {total:4d} {total_cov:4d} {total_cov/total*100:6.1f}%")
print(f"\nBGC level: {len(bgcs)} known BGCs, fully detected (100% coverage) {bgc_full} ({bgc_full/len(bgcs)*100:.1f}%)")
print(f"Sequence level: covered {total_cov}/{total} ({total_cov/total*100:.1f}%)")

# ===== Predicted product check for hit clusters =====
MIBIG_DIR = os.environ.get("PHYTOBGC_MIBIG_DIR", "MibigData/mibig_json_4.0")

def bgc_locus(bgc_id):
    """Read the BGC reference interval from the MIBiG JSON (contig base name, start, end)"""
    try:
        d = json.load(open(os.path.join(MIBIG_DIR, bgc_id + ".json"), encoding="utf-8"))
        l = d["loci"][0]
        return l["accession"].split(".")[0], int(l["location"]["from"]), int(l["location"]["to"])
    except Exception:
        return None, None, None

print("\n" + "=" * 100)
print("Predicted product check for hit clusters:")
n_correct = 0
for bgc in bgcs:
    np_ids = bgc["matched_np_ids"]
    true_classes = set(bgc["product_info"]["biosynthesis_classes"])
    compounds = ",".join(bgc["product_info"]["compounds"])

    # Main hit cluster = the predicted cluster covering the most genes of this BGC
    cnt = Counter()
    for g in np_ids:
        for p in gene_to_preds.get(g, []):
            cnt[p["cluster_id"]] += 1
    print(f"\n{bgc['bgc_id']} ({compounds}) | true classes: {','.join(sorted(true_classes))}")
    if not cnt:
        print("  No hit cluster")
        continue
    main_id, main_hits = cnt.most_common(1)[0]
    p = next(x for x in preds if x["cluster_id"] == main_id)
    correct = p["product_type"] in true_classes
    n_correct += correct
    print(f"  Main hit cluster: {main_id} (covers BGC genes {main_hits}/{len(np_ids)})")
    print(f"  Predicted product: {p['product_type']} confidence={p['product_confidence']:.4f} -> {'correct' if correct else 'wrong'}")
    probs = sorted(p["probs"].items(), key=lambda kv: kv[1], reverse=True)
    print("  Probability distribution: " + ", ".join(f"{k}={v:.4f}" for k, v in probs))
    n_bio = sum(1 for l in p["labels"] if l == "biosynthetic")
    print(f"  Cluster composition: {p['n_genes']} genes (biosynthetic {n_bio} / other {p['n_genes'] - n_bio}), mean edge score={p['mean_edge_score']:.3f}")
    print(f"  Interval: {p['contig']}:{p['start']}-{p['end']}")

    # Whether other predicted clusters fall within the same BGC reference interval (different product calls)
    acc, lfrom, lto = bgc_locus(bgc["bgc_id"])
    if acc:
        others = [q for q in preds
                  if q["cluster_id"] != main_id and q["contig"].split(".")[0] == acc
                  and q["start"] < lto and q["end"] > lfrom]
        if others:
            print("  Other predicted clusters overlapping this BGC reference interval:")
            for q in sorted(others, key=lambda x: x["start"]):
                print(f"     {q['cluster_id']} {q['contig']}:{q['start']}-{q['end']} "
                      f"predicted={q['product_type']} ({q['product_confidence']:.3f})")
        else:
            print("  No other overlapping predicted clusters in this region")

print(f"\nProduct type prediction accuracy: {n_correct}/{len(bgcs)}")
