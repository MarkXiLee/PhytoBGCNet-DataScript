#!/usr/bin/env python3
import argparse
import csv
import html
import json
import random
import re
from collections import Counter, defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
PLANTISMASH_DIR = ROOT / "plantismashList"
DEFAULT_OUTPUT_DIR = "dataset_stage2_gnn_v2"
ALLOWED_STAGE1_LABELS = {"non-bgc", "biosynthetic", "other"}

NODE_COLUMNS = [
    "ProteinID",
    "GeneID",
    "TranscriptID",
    "Species",
    "Genome_ID",
    "Contig_ID",
    "Start",
    "End",
    "Strand",
    "Gene_Length",
    "Stage1_Label",
    "Prob_non_bgc",
    "Prob_biosynthetic",
    "Prob_other",
    "Stage1_Confidence",
    "Cluster_ID",
    "Cluster_Type",
    "BGC_Start",
    "BGC_End",
    "BGC_Gene_Type",
    "Evidence_Level",
    "Source",
    "Split",
    "Notes",
]


def parse_args():
    parser = argparse.ArgumentParser(description="Build stage-2 edge-classification GNN dataset from local plantiSMASH outputs.")
    parser.add_argument("--root", default=str(ROOT), help="Project root directory.")
    parser.add_argument("--output-dir", default=DEFAULT_OUTPUT_DIR, help="Output dataset directory name or path.")
    parser.add_argument("--seed", type=int, default=20260706, help="Deterministic split seed.")
    parser.add_argument("--candidate-positive-fraction", type=float, default=0.85, help="Fraction of cluster members marked as stage1 candidates.")
    parser.add_argument("--flank-window", type=int, default=50000, help="Window around each BGC used to mine cluster-outside false-positive candidates.")
    parser.add_argument("--max-flank-candidates-per-cluster", type=int, default=8, help="Maximum cluster-outside candidate nodes added around each BGC.")
    parser.add_argument("--external-test-species", default="", help="Comma-separated species names reserved for external_test.")
    parser.add_argument("--stage1-predictions", default="", help="Optional stage-1 prediction CSV to override heuristic labels/probabilities.")
    return parser.parse_args()


def ensure_dirs(base_dir: Path):
    for relative in ["raw", "processed", "docs"]:
        (base_dir / relative).mkdir(parents=True, exist_ok=True)


def csv_write(path: Path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key, "") for key in fieldnames})


def extract_dir_species_name(directory_name: str):
    if "(" not in directory_name or ")" not in directory_name:
        return directory_name
    inner = directory_name.split("(", 1)[1].rsplit(")", 1)[0]
    bits = inner.split("_GCF_", 1)
    return bits[0].replace("_", " ").strip()


def extract_genome_accession(text: str):
    match = re.search(r"(GCF_[0-9]+\.[0-9]+)", text)
    return match.group(1) if match else "NA"


def normalize_stage1_label(orf_type: str, cluster_type: str, product: str):
    orf_type = (orf_type or "").strip().lower()
    cluster_type = (cluster_type or "").strip().lower()
    product = (product or "").strip().lower()
    if orf_type == "biosynthetic":
        return "biosynthetic"
    biosyn_patterns = [
        r"terpene",
        r"synthase",
        r"cytochrome\s+p450",
        r"\bcyp\b",
        r"glycosyltransferase",
        r"glucosyltransferase",
        r"methyltransferase",
        r"acyltransferase",
        r"oxidoreductase",
        r"monooxygenase",
        r"dioxygenase",
        r"dehydrogenase",
        r"reductase",
        r"transferase",
        r"polyketide",
    ]
    if any(re.search(pattern, product, re.I) for pattern in biosyn_patterns):
        return "biosynthetic"
    if orf_type in {"transport", "transporter", "regulatory", "other", "tailoring"}:
        return "other"
    if cluster_type in {"terpene", "alkaloid", "saccharide", "fatty_acid", "cyclopeptide", "putative"}:
        return "other"
    return "other"


def one_hot_probs(label: str):
    if label == "biosynthetic":
        return 0.0, 1.0, 0.0
    if label == "other":
        return 0.0, 0.0, 1.0
    return 1.0, 0.0, 0.0


def parse_geneclusters_js(js_path: Path):
    text = js_path.read_text(encoding="utf-8")
    cluster_pattern = re.compile(
        r'"cluster-(?P<idx>\d+)":\{"start":(?P<start>\d+),"end":(?P<end>\d+),"idx":\d+,"orfs":\[(?P<orfs>.*?)\]\}',
        re.S,
    )
    orf_pattern = re.compile(
        r'\{"start":(?P<start>\d+),"end":(?P<end>\d+),"strand":(?P<strand>-?1),"locus_tag":"(?P<gene>[^"]*)","type":"(?P<type>[^"]*)","description":"(?P<description>(?:\\.|[^"\\])*)","domains":',
        re.S,
    )
    clusters = {}
    for cluster_match in cluster_pattern.finditer(text):
        cluster_id = f'c{cluster_match.group("idx")}'
        clusters[cluster_id] = {
            "cluster_start": int(cluster_match.group("start")),
            "cluster_end": int(cluster_match.group("end")),
            "orfs": {},
        }
        for orf_match in orf_pattern.finditer(cluster_match.group("orfs")):
            description_raw = orf_match.group("description")
            description = html.unescape(description_raw.replace('\\"', '"').replace("\\n", "\n"))
            protein_match = re.search(r"Protein-ID:\s*([^<\s]+)", description)
            product_match = re.search(r'<span class="svgene-tooltip-bold">(.*?)</span>', description, re.S)
            protein_id = protein_match.group(1).strip() if protein_match else None
            product = html.unescape(product_match.group(1)).strip() if product_match else orf_match.group("gene").strip()
            if not protein_id:
                continue
            clusters[cluster_id]["orfs"][protein_id] = {
                "gene_id": orf_match.group("gene").strip() or "NA",
                "orf_type": orf_match.group("type").strip() or "other",
                "product": re.sub(r"\s+", " ", product),
                "orf_start": int(orf_match.group("start")),
                "orf_end": int(orf_match.group("end")),
                "strand": "+" if orf_match.group("strand") == "1" else "-",
            }
    return clusters


def parse_plantgeneclusters(path: Path):
    rows = []
    with path.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 6:
                continue
            contig_accession, contig_desc, cluster_id, cluster_type, genes, proteins = parts[:6]
            rows.append(
                {
                    "contig_accession": contig_accession,
                    "contig_desc": contig_desc,
                    "cluster_id": cluster_id,
                    "cluster_type": cluster_type,
                    "gene_ids": [item.strip() for item in genes.split(";") if item.strip()],
                    "protein_ids": [item.strip() for item in proteins.split(";") if item.strip()],
                }
            )
    return rows


def detect_gff_id(attributes: str):
    for key in ["protein_id", "Name", "ID", "gene", "locus_tag", "Parent"]:
        match = re.search(rf"(?:^|;){re.escape(key)}=([^;]+)", attributes)
        if match:
            return match.group(1).strip()
    return None


def detect_gene_id(attributes: str):
    for key in ["gene", "locus_tag", "Name", "ID"]:
        match = re.search(rf"(?:^|;){re.escape(key)}=([^;]+)", attributes)
        if match:
            return match.group(1).strip()
    return "NA"


def load_gff_features(gff_path: Path):
    features = {}
    with gff_path.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) != 9:
                continue
            seqid, _, feature_type, start, end, _, strand, _, attributes = parts
            if feature_type not in {"CDS", "gene", "mRNA", "transcript", "pseudogene"}:
                continue
            feature_id = detect_gff_id(attributes)
            if not feature_id:
                continue
            start_i = int(start)
            end_i = int(end)
            current = features.get(feature_id)
            if current is None:
                features[feature_id] = {
                    "Contig_ID": seqid,
                    "Start": start_i,
                    "End": end_i,
                    "Strand": strand if strand in {"+", "-"} else ".",
                    "GeneID": detect_gene_id(attributes),
                }
            else:
                current["Start"] = min(current["Start"], start_i)
                current["End"] = max(current["End"], end_i)
    return features


def distance_to_interval(feature, interval_start: int, interval_end: int):
    if int(feature["End"]) < interval_start:
        return interval_start - int(feature["End"])
    if int(feature["Start"]) > interval_end:
        return int(feature["Start"]) - interval_end
    return 0


def build_stage1_prediction_lookup(prediction_csv: Path):
    with prediction_csv.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        columns = {name.strip() for name in (reader.fieldnames or [])}
        protein_col = None
        for candidate in ["ProteinID", "protein_id", "Protein_Id", "protein"]:
            if candidate in columns:
                protein_col = candidate
                break
        if protein_col is None:
            raise ValueError("stage1 prediction CSV is missing a ProteinID/protein_id column")
        label_col = None
        for candidate in ["Stage1_Label", "prediction", "label"]:
            if candidate in columns:
                label_col = candidate
                break
        prob_cols = {
            "non-bgc": next((name for name in ["Prob_non_bgc", "prob_non_bgc"] if name in columns), None),
            "biosynthetic": next((name for name in ["Prob_biosynthetic", "prob_biosynthetic"] if name in columns), None),
            "other": next((name for name in ["Prob_other", "prob_other"] if name in columns), None),
        }
        lookup = {}
        for row in reader:
            protein_id = (row.get(protein_col) or "").strip()
            if not protein_id:
                continue
            label = (row.get(label_col) or "").strip() if label_col else ""
            if label and label not in ALLOWED_STAGE1_LABELS:
                continue
            probs = {}
            for key, col in prob_cols.items():
                probs[key] = float(row.get(col) or 0.0) if col else None
            if all(value is not None for value in probs.values()):
                prob_non_bgc = probs["non-bgc"]
                prob_biosynthetic = probs["biosynthetic"]
                prob_other = probs["other"]
                if not label:
                    label = max(
                        [("non-bgc", prob_non_bgc), ("biosynthetic", prob_biosynthetic), ("other", prob_other)],
                        key=lambda item: item[1],
                    )[0]
            else:
                prob_non_bgc, prob_biosynthetic, prob_other = one_hot_probs(label or "non-bgc")
            lookup[protein_id] = {
                "Stage1_Label": label or "non-bgc",
                "Prob_non_bgc": prob_non_bgc,
                "Prob_biosynthetic": prob_biosynthetic,
                "Prob_other": prob_other,
                "Stage1_Confidence": max(prob_non_bgc, prob_biosynthetic, prob_other),
                "Source": "stage1_predictions",
            }
        return lookup


def assign_splits(species_names, external_species_names, seed):
    ordered = sorted(species_names)
    forced_external = [name for name in ordered if name in external_species_names]
    remaining = [name for name in ordered if name not in external_species_names]
    rng = random.Random(seed)
    rng.shuffle(remaining)
    count = len(remaining)
    val_count = max(1, round(count * 0.15)) if count >= 3 else (1 if count >= 2 else 0)
    test_count = max(1, round(count * 0.15)) if count >= 4 else (1 if count >= 3 else 0)
    val_species = set(remaining[:val_count])
    test_species = set(remaining[val_count:val_count + test_count])
    split_map = {}
    for species in ordered:
        if species in forced_external:
            split_map[species] = "external_test"
        elif species in val_species:
            split_map[species] = "val"
        elif species in test_species:
            split_map[species] = "test"
        else:
            split_map[species] = "train"
    return split_map


def build_rows_for_species(species_dir: Path, stage1_lookup, positive_fraction: float, flank_window: int, max_flank_candidates: int):
    plantgeneclusters_path = species_dir / "plantgeneclusters.txt"
    geneclusters_path = species_dir / "geneclusters.js"
    gff_candidates = list(species_dir.glob("*_genomic.gff"))
    if not (plantgeneclusters_path.exists() and geneclusters_path.exists() and gff_candidates):
        return [], []
    cluster_lookup = parse_geneclusters_js(geneclusters_path)
    cluster_rows = parse_plantgeneclusters(plantgeneclusters_path)
    gff_lookup = load_gff_features(gff_candidates[0])
    species_name = extract_dir_species_name(species_dir.name)
    genome_id = extract_genome_accession(species_dir.name)
    node_rows = []
    known_bgcs_rows = []
    cluster_protein_ids = {protein_id for cluster in cluster_rows for protein_id in cluster["protein_ids"]}
    contig_features = defaultdict(list)
    for protein_id, feature in gff_lookup.items():
        contig_features[feature["Contig_ID"]].append((protein_id, feature))
    for items in contig_features.values():
        items.sort(key=lambda item: int(item[1]["Start"]))
    added_flank_ids = set()
    for cluster in cluster_rows:
        cluster_id = cluster["cluster_id"]
        cluster_meta = cluster_lookup.get(cluster_id, {})
        cluster_start = cluster_meta.get("cluster_start", "")
        cluster_end = cluster_meta.get("cluster_end", "")
        known_bgcs_rows.append(
            {
                "Species": species_name,
                "Genome_ID": genome_id,
                "Contig_ID": cluster["contig_accession"],
                "Cluster_ID": cluster_id,
                "Cluster_Type": cluster["cluster_type"],
                "BGC_Start": cluster_start,
                "BGC_End": cluster_end,
                "Gene_Count": len(cluster["protein_ids"]),
                "Source": "plantiSMASH_predicted_cluster",
            }
        )
        for idx, protein_id in enumerate(cluster["protein_ids"]):
            orf_meta = cluster_meta.get("orfs", {}).get(protein_id, {})
            gff_meta = gff_lookup.get(protein_id)
            if gff_meta is None:
                continue
            gene_id = cluster["gene_ids"][idx] if idx < len(cluster["gene_ids"]) else "NA"
            if orf_meta.get("gene_id") and orf_meta.get("gene_id") != "NA":
                gene_id = orf_meta["gene_id"]
            stage1_info = stage1_lookup.get(protein_id)
            if stage1_info is None:
                heuristic_label = normalize_stage1_label(
                    orf_meta.get("orf_type", "other"),
                    cluster["cluster_type"],
                    orf_meta.get("product", gene_id),
                )
                if positive_fraction < 1.0 and heuristic_label in {"biosynthetic", "other"}:
                    rank_value = (hash((species_name, cluster_id, protein_id)) % 1000) / 1000.0
                    if rank_value > positive_fraction:
                        heuristic_label = "non-bgc"
                prob_non_bgc, prob_biosynthetic, prob_other = one_hot_probs(heuristic_label)
                stage1_info = {
                    "Stage1_Label": heuristic_label,
                    "Prob_non_bgc": prob_non_bgc,
                    "Prob_biosynthetic": prob_biosynthetic,
                    "Prob_other": prob_other,
                    "Stage1_Confidence": max(prob_non_bgc, prob_biosynthetic, prob_other),
                    "Source": "heuristic_stage1_one_hot",
                }
            node_rows.append(
                {
                    "ProteinID": protein_id,
                    "GeneID": gene_id or gff_meta.get("GeneID", "NA"),
                    "TranscriptID": "NA",
                    "Species": species_name,
                    "Genome_ID": genome_id,
                    "Contig_ID": gff_meta["Contig_ID"],
                    "Start": gff_meta["Start"],
                    "End": gff_meta["End"],
                    "Strand": gff_meta["Strand"],
                    "Gene_Length": max(0, int(gff_meta["End"]) - int(gff_meta["Start"]) + 1),
                    "Stage1_Label": stage1_info["Stage1_Label"],
                    "Prob_non_bgc": f"{stage1_info['Prob_non_bgc']:.6f}",
                    "Prob_biosynthetic": f"{stage1_info['Prob_biosynthetic']:.6f}",
                    "Prob_other": f"{stage1_info['Prob_other']:.6f}",
                    "Stage1_Confidence": f"{stage1_info['Stage1_Confidence']:.6f}",
                    "Cluster_ID": cluster_id,
                    "Cluster_Type": cluster["cluster_type"],
                    "BGC_Start": cluster_start,
                    "BGC_End": cluster_end,
                    "BGC_Gene_Type": orf_meta.get("orf_type", "other"),
                    "Evidence_Level": "high",
                    "Source": stage1_info["Source"],
                    "Split": "pending",
                    "Notes": "",
                }
            )
        if cluster_start and cluster_end and max_flank_candidates > 0:
            start_i = int(cluster_start)
            end_i = int(cluster_end)
            flank_candidates = []
            for flank_id, flank_feature in contig_features.get(cluster["contig_accession"], []):
                if flank_id in cluster_protein_ids or flank_id in added_flank_ids:
                    continue
                distance = distance_to_interval(flank_feature, start_i, end_i)
                if 0 < distance <= flank_window:
                    flank_candidates.append((distance, flank_id, flank_feature))
            flank_candidates.sort(key=lambda item: (item[0], int(item[2]["Start"]), item[1]))
            for distance, flank_id, flank_feature in flank_candidates[:max_flank_candidates]:
                added_flank_ids.add(flank_id)
                node_rows.append(
                    {
                        "ProteinID": flank_id,
                        "GeneID": flank_feature.get("GeneID", "NA"),
                        "TranscriptID": "NA",
                        "Species": species_name,
                        "Genome_ID": genome_id,
                        "Contig_ID": flank_feature["Contig_ID"],
                        "Start": flank_feature["Start"],
                        "End": flank_feature["End"],
                        "Strand": flank_feature["Strand"],
                        "Gene_Length": max(0, int(flank_feature["End"]) - int(flank_feature["Start"]) + 1),
                        "Stage1_Label": "other",
                        "Prob_non_bgc": "0.000000",
                        "Prob_biosynthetic": "0.000000",
                        "Prob_other": "1.000000",
                        "Stage1_Confidence": "1.000000",
                        "Cluster_ID": "",
                        "Cluster_Type": "outside_cluster",
                        "BGC_Start": "",
                        "BGC_End": "",
                        "BGC_Gene_Type": "outside_cluster_false_positive",
                        "Evidence_Level": "medium",
                        "Source": "flanking_cluster_outside_false_positive",
                        "Split": "pending",
                        "Notes": f"nearest_cluster={cluster_id};distance_to_bgc={distance}",
                    }
                )
    return node_rows, known_bgcs_rows


def qc_rows(rows):
    bad = []
    for row in rows:
        try:
            start = int(row["Start"])
            end = int(row["End"])
        except Exception:
            bad.append((row["ProteinID"], "invalid_coordinates"))
            continue
        if start >= end:
            bad.append((row["ProteinID"], "start_not_less_than_end"))
        label = row["Stage1_Label"]
        if label not in ALLOWED_STAGE1_LABELS:
            bad.append((row["ProteinID"], "invalid_stage1_label"))
        probs = [float(row["Prob_non_bgc"]), float(row["Prob_biosynthetic"]), float(row["Prob_other"])]
        if abs(sum(probs) - 1.0) > 1e-6:
            bad.append((row["ProteinID"], "stage1_probs_not_sum_to_1"))
    return bad


def write_statistics(base_dir: Path, rows, known_bgcs_rows, split_map):
    candidate_rows = [row for row in rows if row["Stage1_Label"] in {"biosynthetic", "other"}]
    positive_edges = 0
    negative_edges = 0
    grouped = defaultdict(list)
    for row in candidate_rows:
        grouped[(row["Species"], row["Contig_ID"])].append(row)
    dist_threshold = 50000
    for items in grouped.values():
        items.sort(key=lambda item: int(item["Start"]))
        for i, left in enumerate(items):
            left_end = int(left["End"])
            for right in items[i + 1:]:
                distance = max(0, int(right["Start"]) - left_end)
                if distance > dist_threshold:
                    break
                if left["Cluster_ID"] and left["Cluster_ID"] == right["Cluster_ID"]:
                    positive_edges += 1
                else:
                    negative_edges += 1
    total_edges = positive_edges + negative_edges
    stats = f"""# Dataset Statistics

- total_nodes: {len(rows)}
- candidate_nodes: {len(candidate_rows)}
- known_bgcs: {len(known_bgcs_rows)}
- candidate_edges: {total_edges}
- positive_edges: {positive_edges}
- negative_edges: {negative_edges}
- positive_edge_ratio: {(positive_edges / total_edges) if total_edges else 0:.6f}
- negative_edge_ratio: {(negative_edges / total_edges) if total_edges else 0:.6f}
- flanking_false_positive_nodes: {sum(1 for row in rows if row["Source"] == "flanking_cluster_outside_false_positive")}

## Stage1 label counts
"""
    counts = Counter(row["Stage1_Label"] for row in rows)
    for key in ["non-bgc", "biosynthetic", "other"]:
        stats += f"- {key}: {counts[key]}\n"
    stats += "\n## Split by species\n"
    for species, split in sorted(split_map.items()):
        stats += f"- {species}: {split}\n"
    (base_dir / "docs" / "dataset_statistics.md").write_text(stats, encoding="utf-8")


def main():
    args = parse_args()
    root = Path(args.root).resolve()
    dataset_dir = Path(args.output_dir)
    if not dataset_dir.is_absolute():
        dataset_dir = root / dataset_dir
    ensure_dirs(dataset_dir)
    stage1_lookup = {}
    if args.stage1_predictions:
        stage1_lookup = build_stage1_prediction_lookup(Path(args.stage1_predictions).resolve())
    node_rows = []
    known_bgcs_rows = []
    for species_dir in sorted((root / "plantismashList").iterdir()):
        if not species_dir.is_dir():
            continue
        species_rows, species_bgcs = build_rows_for_species(
            species_dir,
            stage1_lookup,
            args.candidate_positive_fraction,
            args.flank_window,
            args.max_flank_candidates_per_cluster,
        )
        node_rows.extend(species_rows)
        known_bgcs_rows.extend(species_bgcs)
    dedup = {}
    for row in node_rows:
        key = row["ProteinID"]
        current = dedup.get(key)
        if current is None:
            dedup[key] = row
        else:
            current_score = float(current["Stage1_Confidence"])
            new_score = float(row["Stage1_Confidence"])
            if new_score > current_score:
                dedup[key] = row
    rows = sorted(dedup.values(), key=lambda item: (item["Species"], item["Contig_ID"], int(item["Start"]), item["ProteinID"]))
    external_species_names = {item.strip() for item in args.external_test_species.split(",") if item.strip()}
    split_map = assign_splits({row["Species"] for row in rows}, external_species_names, args.seed)
    for row in rows:
        row["Split"] = split_map[row["Species"]]
    csv_write(dataset_dir / "processed" / "gnn_nodes_all.csv", rows, NODE_COLUMNS)
    for split_name in ["train", "val", "test", "external_test"]:
        split_rows = [row for row in rows if row["Split"] == split_name]
        csv_write(dataset_dir / "processed" / f"{split_name}.csv", split_rows, NODE_COLUMNS)
    csv_write(
        dataset_dir / "raw" / "known_bgcs.tsv",
        known_bgcs_rows,
        ["Species", "Genome_ID", "Contig_ID", "Cluster_ID", "Cluster_Type", "BGC_Start", "BGC_End", "Gene_Count", "Source"],
    )
    bad = qc_rows(rows)
    write_statistics(dataset_dir, rows, known_bgcs_rows, split_map)
    summary = {
        "rows": len(rows),
        "candidate_rows": sum(1 for row in rows if row["Stage1_Label"] in {"biosynthetic", "other"}),
        "known_bgcs": len(known_bgcs_rows),
        "bad": len(bad),
    }
    print(json.dumps(summary, ensure_ascii=False))
    if bad:
        for protein_id, reason in bad[:20]:
            print(f"bad\t{protein_id}\t{reason}")


if __name__ == "__main__":
    main()
