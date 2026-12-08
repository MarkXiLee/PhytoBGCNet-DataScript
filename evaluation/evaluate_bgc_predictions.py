# -*- coding: utf-8 -*-
"""
BGC prediction result evaluation script

Evaluate prediction results (final_bgc_predictions.csv) against known BGCs (high_completeness_bgcs_info.json):
  1. Amino acid sequence coverage of each BGC (gene-level hits)
  2. Whether the product type predicted for the hit cluster is correct, confidence, probability distribution
  3. Summary metrics: sequence-level coverage, BGC-level detection rate, product type accuracy
  4. Positive rate statistics: number of deduplicated gene_ids predicted as BGC / (optional total number of FAA gene entries)
  5. stage1 coarse screening mode: if the input CSV is in per-gene coarse screening format (id,prediction,prob_*),
     the evaluation logic switches automatically and outputs the coverage of each known BGC subsequence, BGC-level detection rate and positive rate
     (a prediction of biosynthetic/other is called BGC, non-bgc is negative)

Usage:
  python evaluate_bgc_predictions.py \
      --pred  MibigData/testData/final_bgc_predictions.csv \
      --known MibigData/high_completeness_bgcs_info.json \
      [--faa  MibigData/testData/GCF_000001735.4_TAIR10.1_protein.faa] \
      [--out  MibigData/testData/evaluation_summary.csv]
"""
import argparse
import csv
import json
import os
import sys
import unicodedata
from collections import Counter

PROB_COLS = ["prob_alkaloid", "prob_fatty_acid", "prob_other",
             "prob_polyketide", "prob_saccharide", "prob_terpene"]

# prediction labels called BGC in stage1 coarse screening
STAGE1_POSITIVE = {"biosynthetic", "other"}


def _dw(s):
    """Terminal display width of a string (CJK full-width characters count as 2 columns)"""
    return sum(2 if unicodedata.east_asian_width(c) in "FW" else 1 for c in s)


def pad(s, width):
    """Left-align by display width, padding with spaces"""
    return s + " " * max(0, width - _dw(s))


def pad_l(s, width):
    """Right-align by display width, padding with spaces"""
    return " " * max(0, width - _dw(s)) + s


def trunc(s, width):
    """Truncate a string by display width, ending the overflow with .."""
    if _dw(s) <= width:
        return s
    out = ""
    for c in s:
        if _dw(out) + (2 if unicodedata.east_asian_width(c) in "FW" else 1) > width - 2:
            break
        out += c
    return out + ".."


def detect_csv_format(path):
    """Detect the CSV format: stage1 (per-gene coarse screening) / cluster (cluster-level prediction)"""
    with open(path, newline="", encoding="utf-8") as f:
        header = [h.strip().lower() for h in next(csv.reader(f))]
    if "id" in header and "prediction" in header:
        return "stage1"
    return "cluster"


def load_stage1_predictions(path):
    """Read a stage1 coarse screening CSV -> {gene_id: prediction}"""
    preds = {}
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            preds[row["id"].strip()] = row["prediction"].strip().lower()
    return preds


def load_predictions(path):
    """Read the prediction CSV -> list[dict], and build a gene ID -> list of predicted clusters covering it index"""
    preds = []
    with open(path, newline="", encoding="utf-8") as f:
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
                "probs": {c[5:]: float(row[c]) for c in PROB_COLS},
            })

    gene_to_preds = {}
    for p in preds:
        for g in p["genes"]:
            gene_to_preds.setdefault(g, []).append(p)
    return preds, gene_to_preds


def load_known_bgcs(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def count_pred_genes(preds):
    """Number of deduplicated gene_ids across all entries called BGC (deduplicated across clusters)"""
    all_genes = set()
    for p in preds:
        all_genes |= p["genes"]
    return all_genes


def count_faa_entries(path):
    """Count the total number of gene (protein) entries in a FASTA protein file, deduplicated by the first-column ID"""
    ids = set()
    with open(path, encoding="utf-8") as f:
        for line in f:
            if line.startswith(">"):
                ids.add(line[1:].strip().split()[0])
    return ids


def find_main_cluster(bgc, gene_to_preds):
    """Main hit cluster = the predicted cluster covering the largest number of known genes of this BGC"""
    cnt = Counter()
    for g in bgc["matched_np_ids"]:
        for p in gene_to_preds.get(g, []):
            cnt[p["cluster_id"]] += 1
    if not cnt:
        return None, 0
    main_id, hits = cnt.most_common(1)[0]
    return main_id, hits


def evaluate(preds, gene_to_preds, bgcs, faa_ids=None):
    """Core evaluation -> list of per-BGC results"""
    pred_by_id = {p["cluster_id"]: p for p in preds}
    results = []
    for bgc in bgcs:
        np_ids = bgc["matched_np_ids"]
        compounds = ",".join(bgc["product_info"]["compounds"])
        true_classes = bgc["product_info"]["biosynthesis_classes"]

        covered = [g for g in np_ids if g in gene_to_preds]
        uncovered = [g for g in np_ids if g not in gene_to_preds]
        cov_rate = len(covered) / len(np_ids) if np_ids else 0.0

        # FAA occurrence rate: proportion of this BGC's known genes present in the FAA protein file
        if faa_ids is not None:
            n_in_faa = sum(1 for g in np_ids if g in faa_ids)
            faa_rate = round(n_in_faa / len(np_ids) * 100, 1) if np_ids else 0.0
        else:
            faa_rate = ""

        main_id, main_hits = find_main_cluster(bgc, gene_to_preds)
        rec = {
            "bgc_id": bgc["bgc_id"],
            "compounds": compounds,
            "true_classes": ";".join(sorted(true_classes)),
            "n_seqs": len(np_ids),
            "n_covered": len(covered),
            "coverage": round(cov_rate * 100, 1),
            "faa_rate": faa_rate,
            "detected": len(covered) > 0,
            "fully_covered": len(covered) == len(np_ids),
            "uncovered_genes": ";".join(uncovered),
            "hit_cluster": main_id or "",
            "hit_cluster_n_genes": "",
            "predicted_type": "",
            "confidence": "",
            "product_correct": "",
            "biosynthetic_ratio": "",
            "mean_edge_score": "",
            "top_probs": "",
        }
        if main_id:
            p = pred_by_id[main_id]
            n_bio = sum(1 for l in p["labels"] if l == "biosynthetic")
            probs_sorted = sorted(p["probs"].items(), key=lambda kv: kv[1], reverse=True)
            rec.update({
                "hit_cluster_n_genes": p["n_genes"],
                "predicted_type": p["product_type"],
                "confidence": round(p["product_confidence"], 4),
                "product_correct": p["product_type"].strip().lower() in
                                   {c.strip().lower() for c in true_classes},
                "biosynthetic_ratio": round(n_bio / p["n_genes"], 3) if p["n_genes"] else 0.0,
                "mean_edge_score": round(p["mean_edge_score"], 3),
                "top_probs": ";".join(f"{k}={v:.4f}" for k, v in probs_sorted[:3]),
            })
        results.append(rec)
    return results


def evaluate_stage1(stage1, bgcs, faa_ids=None):
    """stage1 coarse screening evaluation -> list of per-BGC results (called BGC = prediction is biosynthetic/other)"""
    results = []
    for bgc in bgcs:
        np_ids = bgc["matched_np_ids"]
        compounds = ",".join(bgc["product_info"]["compounds"])
        true_classes = bgc["product_info"]["biosynthesis_classes"]

        positive = [g for g in np_ids if stage1.get(g) in STAGE1_POSITIVE]
        missed = [g for g in np_ids if stage1.get(g) not in STAGE1_POSITIVE]
        n_in_csv = sum(1 for g in np_ids if g in stage1)
        cov_rate = len(positive) / len(np_ids) if np_ids else 0.0

        if faa_ids is not None:
            n_in_faa = sum(1 for g in np_ids if g in faa_ids)
            faa_rate = round(n_in_faa / len(np_ids) * 100, 1) if np_ids else 0.0
        else:
            faa_rate = ""

        results.append({
            "bgc_id": bgc["bgc_id"],
            "compounds": compounds,
            "true_classes": ";".join(sorted(true_classes)),
            "n_seqs": len(np_ids),
            "n_in_csv": n_in_csv,
            "n_positive": len(positive),
            "coverage": round(cov_rate * 100, 1),
            "faa_rate": faa_rate,
            "detected": len(positive) > 0,
            "missed_genes": ";".join(missed),
        })
    return results


def print_report(results, all_pred_genes, n_clusters, faa_ids=None):
    """Print a human-readable evaluation report"""
    n = len(results)
    total_seqs = sum(r["n_seqs"] for r in results)
    total_cov = sum(r["n_covered"] for r in results)
    n_detected = sum(r["detected"] for r in results)
    n_full = sum(r["fully_covered"] for r in results)
    detected = [r for r in results if r["detected"]]
    n_prod_ok = sum(1 for r in detected if r["product_correct"])

    print("=" * 100)
    print("BGC prediction result evaluation report")
    print("=" * 100)

    print("\n"
          + pad("BGC_ID", 14) + pad("Product", 32) + pad("True class", 11)
          + pad_l("Covered", 12) + pad_l("Coverage", 10) + pad_l("N genes", 11)
          + pad_l("FAA rate", 13) + pad("Hit cluster", 21) + pad("Pred. product", 15)
          + pad_l("Confidence", 10) + pad_l("Correct", 6))
    print("-" * 145)
    for r in results:
        faa_str = f"{r['faa_rate']:.1f}%" if r["faa_rate"] != "" else "-"
        n_cg = str(r["hit_cluster_n_genes"]) if r["hit_cluster_n_genes"] != "" else "-"
        conf = str(r["confidence"]) if r["confidence"] != "" else "-"
        correct = str(r["product_correct"]) if r["product_correct"] != "" else "-"
        print(pad(r["bgc_id"], 14)
              + pad(trunc(r["compounds"], 30), 32)
              + pad(r["true_classes"], 11)
              + pad_l(f"{r['n_covered']}/{r['n_seqs']}", 12)
              + pad_l(f"{r['coverage']}%", 10)
              + pad_l(n_cg, 11)
              + pad_l(faa_str, 13)
              + pad(r["hit_cluster"] or "-", 21)
              + pad(r["predicted_type"] or "-", 15)
              + pad_l(conf, 10)
              + pad_l(correct, 6))

    # Uncovered gene details
    print("\nUncovered sequence details:")
    has_missing = False
    for r in results:
        if r["uncovered_genes"]:
            has_missing = True
            print(f"  {r['bgc_id']}: {r['uncovered_genes']}")
    if not has_missing:
        print("  (none, all covered)")

    # Hit cluster details
    print("\nHit cluster details:")
    for r in detected:
        print(f"  {r['bgc_id']} -> {r['hit_cluster']}: predicted={r['predicted_type']} "
              f"confidence={r['confidence']} biosynthetic ratio={r['biosynthetic_ratio']} "
              f"mean edge score={r['mean_edge_score']}")
        print(f"      top 3 probabilities: {r['top_probs']}")

    # Summary
    print("\n" + "=" * 100)
    print("Summary metrics:")
    print(f"  Number of BGCs:                     {n}")
    print(f"  Sequence-level coverage:            {total_cov}/{total_seqs} ({total_cov/total_seqs*100:.1f}%)")
    print(f"  BGC-level detection (≥1 gene):      {n_detected}/{n} ({n_detected/n*100:.1f}%)")
    print(f"  BGC-level full coverage (100%):     {n_full}/{n} ({n_full/n*100:.1f}%)")
    if detected:
        print(f"  Product type accuracy:              {n_prod_ok}/{len(detected)} "
              f"({n_prod_ok/len(detected)*100:.1f}%, among detected BGCs)")

    # Positive rate statistics
    print("\nPositive rate statistics:")
    n_pred_genes = len(all_pred_genes)
    print(f"  Total predicted BGC entries:        {n_clusters} (number of Predicted_Cluster_ID)")
    print(f"  Deduplicated genes called BGC:      {n_pred_genes}")
    if faa_ids is not None:
        n_faa = len(faa_ids)
        in_faa = all_pred_genes & faa_ids
        rate = n_pred_genes / n_faa * 100 if n_faa else 0.0
        print(f"  Total FAA gene entries:             {n_faa}")
        print(f"  Positive rate (genes/entries):      {n_pred_genes}/{n_faa} ({rate:.2f}%)")
        not_in_faa = all_pred_genes - faa_ids
        if not_in_faa:
            print(f"  Warning: {len(not_in_faa)} predicted gene IDs not found in the FAA, examples: "
                  + ";".join(sorted(not_in_faa)[:5]))


def write_csv(results, path):
    fields = ["bgc_id", "compounds", "true_classes", "n_seqs", "n_covered", "coverage",
              "hit_cluster_n_genes", "faa_rate", "detected", "fully_covered", "hit_cluster",
              "predicted_type", "confidence", "product_correct", "biosynthetic_ratio",
              "mean_edge_score", "uncovered_genes", "top_probs"]
    with open(path, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(results)


def print_stage1_report(results, n_pred_genes, faa_ids=None):
    """Print the stage1 coarse screening evaluation report"""
    n = len(results)
    total_seqs = sum(r["n_seqs"] for r in results)
    total_pos = sum(r["n_positive"] for r in results)
    n_detected = sum(r["detected"] for r in results)
    n_full = sum(1 for r in results if r["coverage"] == 100.0)

    print("=" * 100)
    print("BGC prediction result evaluation report (stage1 coarse screening mode)")
    print("=" * 100)

    print("\n"
          + pad("BGC_ID", 14) + pad("Product", 32) + pad("True class", 11)
          + pad_l("In CSV", 7) + pad_l("Pos", 7) + pad_l("Total", 7)
          + pad_l("Coverage", 10) + pad_l("FAA rate", 13) + pad_l("Detected", 6))
    print("-" * 105)
    for r in results:
        faa_str = f"{r['faa_rate']:.1f}%" if r["faa_rate"] != "" else "-"
        print(pad(r["bgc_id"], 14)
              + pad(trunc(r["compounds"], 30), 32)
              + pad(r["true_classes"], 11)
              + pad_l(str(r["n_in_csv"]), 7)
              + pad_l(str(r["n_positive"]), 7)
              + pad_l(str(r["n_seqs"]), 7)
              + pad_l(f"{r['coverage']}%", 10)
              + pad_l(faa_str, 13)
              + pad_l("yes" if r["detected"] else "no", 6))

    # Missed gene details
    print("\nMissed gene details (prediction not biosynthetic/other):")
    has_missing = False
    for r in results:
        if r["missed_genes"]:
            has_missing = True
            print(f"  {r['bgc_id']}: {r['missed_genes']}")
    if not has_missing:
        print("  (none, all covered)")

    # Summary
    print("\n" + "=" * 100)
    print("Summary metrics:")
    print(f"  Number of BGCs:                     {n}")
    print(f"  Sequence-level coverage (positive): {total_pos}/{total_seqs} ({total_pos/total_seqs*100:.1f}%)")
    print(f"  BGC-level detection (≥1 gene):      {n_detected}/{n} ({n_detected/n*100:.1f}%)")
    print(f"  BGC-level full coverage (100%):     {n_full}/{n} ({n_full/n*100:.1f}%)")

    # Positive rate statistics
    print("\nPositive rate statistics:")
    print(f"  Deduplicated genes called BGC:      {n_pred_genes}")
    if faa_ids is not None:
        n_faa = len(faa_ids)
        rate = n_pred_genes / n_faa * 100 if n_faa else 0.0
        print(f"  Total FAA gene entries:             {n_faa}")
        print(f"  Positive rate (genes/entries):      {n_pred_genes}/{n_faa} ({rate:.2f}%)")


def write_stage1_csv(results, path):
    fields = ["bgc_id", "compounds", "true_classes", "n_seqs", "n_in_csv",
              "n_positive", "coverage", "faa_rate", "detected", "missed_genes"]
    with open(path, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(results)


def main():
    ap = argparse.ArgumentParser(description="Evaluate BGC prediction results against known BGCs")
    ap.add_argument("--pred", required=True, help="Path to final_bgc_predictions.csv")
    ap.add_argument("--known", required=True, help="Path to high_completeness_bgcs_info.json")
    ap.add_argument("--out", default=None, help="Optional: output path for the per-BGC summary CSV")
    ap.add_argument("--faa", default=None,
                    help="Optional: path to the genome protein FAA, used to count the total number of entries and compute the positive rate")
    args = ap.parse_args()

    for p in (args.pred, args.known):
        if not os.path.isfile(p):
            sys.exit(f"File not found: {p}")
    if args.faa and not os.path.isfile(args.faa):
        sys.exit(f"File not found: {args.faa}")

    bgcs = load_known_bgcs(args.known)
    faa_ids = count_faa_entries(args.faa) if args.faa else None

    if detect_csv_format(args.pred) == "stage1":
        # stage1 coarse screening mode: per-gene biosynthetic/other is called BGC
        stage1 = load_stage1_predictions(args.pred)
        results = evaluate_stage1(stage1, bgcs, faa_ids)
        n_pos_genes = sum(1 for pred in stage1.values() if pred in STAGE1_POSITIVE)
        print_stage1_report(results, n_pos_genes, faa_ids)
        if args.out:
            write_stage1_csv(results, args.out)
            print(f"\nPer-BGC summary written to: {args.out}")
        return

    preds, gene_to_preds = load_predictions(args.pred)
    results = evaluate(preds, gene_to_preds, bgcs, faa_ids)

    all_pred_genes = count_pred_genes(preds)
    n_clusters = len({p["cluster_id"] for p in preds})
    print_report(results, all_pred_genes, n_clusters, faa_ids)

    if args.out:
        write_csv(results, args.out)
        print(f"\nPer-BGC summary written to: {args.out}")


if __name__ == "__main__":
    main()
