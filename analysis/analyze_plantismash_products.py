# -*- coding: utf-8 -*-
"""
Count the extractable "BGC -> product type" supervised data volume in the plantismashList folder.

Only files inside plantismashList are used:
  - plantgeneclusters.txt          : members of each predicted cluster and its plantiSMASH cluster type
  - knownclusterblastoutput.txt    : hits of each predicted cluster against known BGCs (MIBiG/BGCMANUAL)
  - clusterblastoutput.txt         : (optional) alignments against clusters in public databases

Output:
  1. Totals for species / clusters / proteins
  2. plantiSMASH cluster type distribution (raw + split base types)
  3. knownclusterblast hits (high-confidence sample counts at different coverage thresholds)
  4. List and count of hit known BGC accessions
"""
import os
import re
import json
from collections import defaultdict, Counter

ROOT = os.environ.get("PHYTOBGC_ROOT", "plantismashList")

# plantiSMASH known BGC prefix (BGCMANUAL is a user manual annotation, classified separately)
MIBIG_RE = re.compile(r"^BGC\d{7}$")

def parse_plantgeneclusters(path):
    """Returns [ {species,contig,cid,ctype,genes,prots} ]"""
    out = []
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 6:
                continue
            contig, desc, cid, ctype = parts[0], parts[1], parts[2], parts[3]
            genes = [g for g in parts[4].split(";") if g]
            prots = [p for p in parts[5].split(";") if p]
            out.append({
                "contig": contig, "cid": cid, "ctype": ctype,
                "genes": genes, "prots": prots,
            })
    return out

def parse_knownclusterblast(path):
    """Returns { cid: { bgc_id: set(query_protein_ids) } }"""
    per_cluster = defaultdict(lambda: defaultdict(set))
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            line = line.rstrip("\n")
            if "\t" not in line:
                continue
            left, right = line.split("\t", 1)
            m = re.match(r"^input\|(c\d+)\|", left)
            if not m:
                continue
            cid = m.group(1)
            km = re.match(r"^([A-Za-z0-9_.]+)\|", right)
            if not km:
                continue
            bgc = km.group(1)
            # the query protein ID is at input|cN|start-end|strand|protID|desc
            left_parts = left.split("|")
            qp = left_parts[4] if len(left_parts) > 4 else None
            if qp:
                per_cluster[cid][bgc].add(qp)
    return per_cluster

def main():
    species_dirs = sorted(
        d for d in os.listdir(ROOT)
        if os.path.isdir(os.path.join(ROOT, d))
    )

    all_clusters = []      # species, contig, cid, ctype, n_prots, prots
    all_hits = {}          # (species, cid) -> { bgc: set(prots) }
    missing_pgc, missing_kcb = [], []

    for sp in species_dirs:
        sp_dir = os.path.join(ROOT, sp)
        pgc_path = os.path.join(sp_dir, "plantgeneclusters.txt")
        kcb_path = os.path.join(sp_dir, "knownclusterblastoutput.txt")
        if not os.path.exists(pgc_path):
            missing_pgc.append(sp)
            continue
        clusters = parse_plantgeneclusters(pgc_path)
        for c in clusters:
            c["species"] = sp
            all_clusters.append(c)
        if os.path.exists(kcb_path):
            all_hits[sp] = parse_knownclusterblast(kcb_path)
        else:
            missing_kcb.append(sp)

    # ---------------- Basic statistics ----------------
    n_species = len(species_dirs)
    n_clusters = len(all_clusters)
    n_prots = sum(len(c["prots"]) for c in all_clusters)

    # Cluster type distribution
    type_counter = Counter(c["ctype"] for c in all_clusters)
    # Split base types (composite types are split on "-")
    base_type_counter = Counter()
    for c in all_clusters:
        for t in c["ctype"].split("-"):
            base_type_counter[t] += 1

    # ---------------- knownclusterblast hits ----------------
    hit_cluster_rows = []   # species, cid, bgc, n_hit_prots, coverage, source_type
    bgc_sets = defaultdict(set)  # (species,cid) -> set(bgc)
    for sp, per_cluster in all_hits.items():
        cid_map = {c["cid"]: c for c in all_clusters if c["species"] == sp}
        for cid, bgc_d in per_cluster.items():
            cluster = cid_map.get(cid)
            n_total = len(cluster["prots"]) if cluster else None
            for bgc, prots in bgc_d.items():
                n_hit = len(prots)
                cov = (n_hit / n_total) if n_total else 0.0
                src = "MIBiG" if MIBIG_RE.match(bgc) else ("BGCMANUAL" if bgc.startswith("BGC") is False and "MANUAL" in bgc else "other")
                if "MANUAL" in bgc.upper():
                    src = "BGCMANUAL"
                else:
                    src = "MIBiG" if MIBIG_RE.match(bgc) else "other"
                hit_cluster_rows.append({
                    "species": sp, "cid": cid, "bgc": bgc, "n_hit": n_hit,
                    "n_total": n_total, "coverage": cov, "src": src,
                })
                bgc_sets[(sp, cid)].add(bgc)

    # Best hit per cluster (MIBiG first, then most proteins, then highest coverage)
    best_by_cluster = {}
    for r in hit_cluster_rows:
        key = (r["species"], r["cid"])
        cur = best_by_cluster.get(key)
        if cur is None:
            best_by_cluster[key] = r
            continue
        # MIBiG hits take precedence over BGCMANUAL
        if cur["src"] == "BGCMANUAL" and r["src"] == "MIBiG":
            best_by_cluster[key] = r
        elif r["n_hit"] > cur["n_hit"]:
            best_by_cluster[key] = r

    # Number of high-confidence clusters (different thresholds)
    def count_by_threshold(min_hit, min_cov):
        n = 0
        for r in best_by_cluster.values():
            if r["n_total"] and r["n_hit"] >= min_hit and r["coverage"] >= min_cov:
                n += 1
        return n

    t_any = len(best_by_cluster)
    t_hi_50 = count_by_threshold(3, 0.50)
    t_hi_30 = count_by_threshold(2, 0.30)
    t_mibig_only = sum(1 for r in best_by_cluster.values() if r["src"] == "MIBiG")

    # Set of hit known BGC accessions
    all_mibig = sorted({r["bgc"] for r in hit_cluster_rows if r["src"] == "MIBiG"})
    all_manual = sorted({r["bgc"] for r in hit_cluster_rows if r["src"] == "BGCMANUAL"})

    # ---------------- Output report ----------------
    print("=" * 70)
    print("plantismashList Extractable Data Statistics Report")
    print("=" * 70)
    print(f"Species folders           : {n_species}")
    print(f"Missing plantgeneclusters : {missing_pgc or 'None'}")
    print(f"Missing knownclusterblast : {missing_kcb or 'None'}")
    print(f"Total predicted clusters  : {n_clusters}")
    print(f"Total proteins in clusters: {n_prots}")
    print("-" * 70)
    print(f"[1] plantiSMASH cluster type distribution (raw, {len(type_counter)} types)")
    for t, n in type_counter.most_common():
        print(f"    {n:5d}  {t}")
    print("-" * 70)
    print(f"[2] Split base type distribution ({len(base_type_counter)} types)")
    for t, n in base_type_counter.most_common():
        print(f"    {n:5d}  {t}")
    print("-" * 70)
    print(f"[3] knownclusterblast hits (cluster level)")
    print(f"    Clusters with any hit          : {t_any}")
    print(f"    Of which hitting MIBiG         : {t_mibig_only}")
    print(f"    High-confidence clusters (hit>=2, cov>=30%): {t_hi_30}")
    print(f"    High-confidence clusters (hit>=3, cov>=50%): {t_hi_50}")
    print(f"    Distinct MIBiG BGCs hit        : {len(all_mibig)}")
    print(f"    Distinct BGCMANUAL hits        : {len(all_manual)}")
    print("-" * 70)
    print("[4] List of hit MIBiG BGC accessions")
    print("    " + ", ".join(all_mibig))
    print("-" * 70)
    print("[5] List of hit BGCMANUAL accessions")
    print("    " + ", ".join(all_manual))
    print("-" * 70)

    # Export the high-confidence sample list (for later dataset construction)
    out_csv = os.path.join(ROOT, "..", "plantismash_high_conf_clusters.csv")
    with open(out_csv, "w", encoding="utf-8-sig") as f:
        f.write("species,cluster_id,cluster_type,n_proteins,known_bgc,bgc_source,n_hit_proteins,coverage\n")
        for key, r in sorted(best_by_cluster.items()):
            cluster = next(c for c in all_clusters if c["species"] == key[0] and c["cid"] == key[1])
            f.write(f"{key[0]},{key[1]},{cluster['ctype']},{r['n_total']},{r['bgc']},{r['src']},{r['n_hit']},{r['coverage']:.2f}\n")
    print(f"Exported high-confidence sample list: {os.path.abspath(out_csv)}")

if __name__ == "__main__":
    main()
