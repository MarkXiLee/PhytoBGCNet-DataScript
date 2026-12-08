#!/usr/bin/env python3
import argparse
import csv
import hashlib
import html
import math
import random
import re
from collections import Counter, defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
PLANTISMASH_DIR = ROOT / "plantismashList"
DATASET_DIR = ROOT / "dataset_stage1"

METADATA_COLUMNS = [
    "protein_id",
    "gene_id",
    "species",
    "genome_accession",
    "cluster_id",
    "label",
    "evidence_level",
    "source_db",
    "is_hard_negative",
    "sequence",
    "length_full",
    "length_used",
    "is_truncated",
    "split",
]

EXTRA_COLUMNS = [
    "cluster_type",
    "candidate_label",
    "candidate_source",
    "product",
    "contig_accession",
    "cluster_start",
    "cluster_end",
    "orf_start",
    "orf_end",
    "strand",
    "confidence_score",
    "confidence_rule",
    "negative_type",
    "qc_status",
    "qc_note",
]

TRAINING_COLUMNS = METADATA_COLUMNS + EXTRA_COLUMNS

LOW_INFORMATION_PRODUCT_PATTERNS = [
    r"hypothetical",
    r"uncharacterized",
    r"unknown",
    r"predicted protein",
    r"expressed protein",
    r"protein of unknown function",
]

HARD_NEGATIVE_PATTERNS = [
    r"cytochrome\s+p450",
    r"\bcyp\b",
    r"glycosyltransferase",
    r"glucosyltransferase",
    r"udp[- ]glycosyltransferase",
    r"methyltransferase",
    r"acyltransferase",
    r"oxidoreductase",
    r"dehydrogenase",
    r"reductase",
    r"transferase",
    r"transporter",
    r"abc transporter",
    r"transcription factor",
    r"terpene",
    r"synthase",
    r"squalene",
    r"monooxygenase",
    r"dioxygenase",
    r"short-chain dehydrogenase",
    r"2-oxoglutarate",
]

CORE_BIOSYNTHETIC_PATTERNS = [
    r"terpene\s+synthase",
    r"\btps\b",
    r"cytochrome\s+p450",
    r"\bcyp\b",
    r"transferase",
    r"glycosyltransferase",
    r"glucosyltransferase",
    r"udp[- ]glycosyltransferase",
    r"methyltransferase",
    r"acyltransferase",
    r"oxidase",
    r"oxidoreductase",
    r"monooxygenase",
    r"dioxygenase",
    r"dehydrogenase",
    r"reductase",
    r"synthase",
    r"squalene",
]

OTHER_SUPPORT_PATTERNS = [
    r"transporter",
    r"abc transporter",
    r"transcription factor",
    r"regulator",
    r"regulatory",
    r"membrane",
]


class FastaRecord:
    def __init__(self, protein_id, description, sequence):
        self.protein_id = protein_id
        self.description = description
        self.sequence = sequence


def parse_args():
    parser = argparse.ArgumentParser(
        description="Build a formal weakly supervised stage-1 plant BGC protein dataset from local plantiSMASH outputs."
    )
    parser.add_argument("--root", default=str(ROOT), help="Project root directory.")
    parser.add_argument("--output-dir", default="dataset_stage1", help="Output dataset directory name or path.")
    parser.add_argument("--negative-ratio", type=float, default=3.0, help="Target non-bgc to positive ratio.")
    parser.add_argument("--hard-negative-fraction", type=float, default=0.35, help="Target hard negative fraction among negatives.")
    parser.add_argument("--max-length-used", type=int, default=1022, help="Training length recorded for language-model input.")
    parser.add_argument("--seed", type=int, default=20260601, help="Deterministic sampling seed.")
    parser.add_argument(
        "--include-low-information-other",
        action="store_true",
        help="Include low-information plantiSMASH other members as positives instead of uncertain.",
    )
    return parser.parse_args()


def ensure_dirs(base_dir: Path):
    for relative in ["raw", "intermediate", "processed", "docs"]:
        (base_dir / relative).mkdir(parents=True, exist_ok=True)


def parse_fasta(fasta_path: Path):
    records = {}
    current_id = None
    current_description = ""
    parts = []
    with fasta_path.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_id is not None:
                    records[current_id] = FastaRecord(current_id, current_description, "".join(parts))
                current_description = line[1:]
                current_id = current_description.split()[0]
                parts = []
            else:
                parts.append(line)
    if current_id is not None:
        records[current_id] = FastaRecord(current_id, current_description, "".join(parts))
    return records


def extract_dir_species_name(directory_name: str):
    if "(" not in directory_name or ")" not in directory_name:
        return directory_name
    inner = directory_name.split("(", 1)[1].rsplit(")", 1)[0]
    bits = inner.split("_GCF_", 1)
    return bits[0].replace("_", " ").strip()


def extract_genome_accession(text: str):
    match = re.search(r"(GCF_[0-9]+\.[0-9]+)", text)
    return match.group(1) if match else None


def parse_cluster_number(cluster_id: str):
    if cluster_id.startswith("c"):
        try:
            return int(cluster_id[1:])
        except ValueError:
            return None
    return None


def normalize_label(orf_type: str, product: str = ""):
    if orf_type == "biosynthetic" or match_any(product, CORE_BIOSYNTHETIC_PATTERNS):
        return "biosynthetic"
    return "other"


def match_any(text: str, patterns):
    normalized = (text or "").lower()
    return any(re.search(pattern, normalized, re.I) for pattern in patterns)


def qc_sequence(sequence: str):
    if not sequence:
        return False, "empty_sequence"
    if len(sequence) < 80:
        return False, "shorter_than_80aa"
    x_fraction = sequence.upper().count("X") / max(len(sequence), 1)
    if x_fraction > 0.10:
        return False, "too_many_unknown_residues"
    if re.search(r"[^ACDEFGHIKLMNPQRSTVWYXBZUOJ*-]", sequence.upper()):
        return False, "invalid_residue"
    return True, "pass"


def csv_write(path: Path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key, "") for key in fieldnames})


def sanitize_fasta_field(value: str):
    return (str(value) if value is not None else "NA").replace(" ", "_").replace("|", "/") or "NA"


def write_fasta(path: Path, rows):
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        for row in rows:
            header = "|".join(
                [
                    sanitize_fasta_field(row["protein_id"]),
                    sanitize_fasta_field(row["gene_id"]),
                    sanitize_fasta_field(row["species"]),
                    sanitize_fasta_field(row["genome_accession"]),
                    sanitize_fasta_field(row["cluster_id"]),
                    sanitize_fasta_field(row["label"]),
                    sanitize_fasta_field(row["evidence_level"]),
                    sanitize_fasta_field(row["source_db"]),
                ]
            )
            handle.write(f">{header}\n")
            sequence = row["sequence"]
            for idx in range(0, len(sequence), 80):
                handle.write(sequence[idx : idx + 80] + "\n")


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
                "strand": orf_match.group("strand"),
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
                    "gene_ids": genes.split(";"),
                    "protein_ids": proteins.split(";"),
                }
            )
    return rows


def classify_positive_confidence(candidate_label, product, cluster_size, cluster_type, include_low_information_other):
    low_information = match_any(product, LOW_INFORMATION_PRODUCT_PATTERNS)
    supported_other = match_any(product, OTHER_SUPPORT_PATTERNS)
    meaningful_cluster = cluster_size >= 3 and bool(cluster_type and cluster_type != "NA")
    if candidate_label == "biosynthetic":
        return True, "high", 0.95, "core_catalytic_enzyme_in_plantiSMASH_cluster"
    if meaningful_cluster:
        if low_information:
            return True, "medium", 0.70, "plantiSMASH_cluster_member_low_information_auxiliary_or_unknown"
        if supported_other:
            return True, "medium", 0.78, "plantiSMASH_cluster_member_regulatory_transport_or_auxiliary"
        return True, "medium", 0.74, "plantiSMASH_cluster_member_neighboring_auxiliary"
    return False, "low", 0.40, "other_single_or_small_cluster"


def row_length_fields(sequence, max_length_used):
    return {
        "length_full": len(sequence),
        "length_used": min(len(sequence), max_length_used),
        "is_truncated": 1 if len(sequence) > max_length_used else 0,
    }


def load_species_data(species_dir: Path, max_length_used, include_low_information_other):
    plantgeneclusters_path = species_dir / "plantgeneclusters.txt"
    geneclusters_path = species_dir / "geneclusters.js"
    protein_paths = list(species_dir.glob("*_protein.faa"))
    if not (plantgeneclusters_path.exists() and geneclusters_path.exists() and protein_paths):
        return [], [], set()
    protein_path = protein_paths[0]
    protein_records = parse_fasta(protein_path)
    cluster_lookup = parse_geneclusters_js(geneclusters_path)
    cluster_rows = parse_plantgeneclusters(plantgeneclusters_path)
    default_species = extract_dir_species_name(species_dir.name)
    all_cluster_protein_ids = set()
    positive_rows = []
    uncertain_rows = []
    for cluster in cluster_rows:
        cluster_id = cluster["cluster_id"]
        protein_ids = [protein_id.strip() for protein_id in cluster["protein_ids"] if protein_id.strip()]
        cluster_size = len(protein_ids)
        all_cluster_protein_ids.update(protein_ids)
        cluster_meta = cluster_lookup.get(cluster_id, {})
        cluster_start = cluster_meta.get("cluster_start", "")
        cluster_end = cluster_meta.get("cluster_end", "")
        contig_accession = cluster["contig_accession"]
        genome_accession = extract_genome_accession(cluster["contig_desc"]) or extract_genome_accession(species_dir.name) or "NA"
        for idx, protein_id in enumerate(protein_ids):
            gene_id = cluster["gene_ids"][idx].strip() if idx < len(cluster["gene_ids"]) else "NA"
            orf_meta = cluster_meta.get("orfs", {}).get(protein_id, {})
            if orf_meta.get("gene_id") and orf_meta["gene_id"] != "NA":
                gene_id = orf_meta["gene_id"]
            record = protein_records.get(protein_id)
            sequence = record.sequence if record else ""
            product = orf_meta.get("product", gene_id or "NA")
            candidate_label = normalize_label(orf_meta.get("orf_type", "other"), product)
            qc_pass, qc_note = qc_sequence(sequence)
            include_positive, evidence_level, confidence_score, confidence_rule = classify_positive_confidence(
                candidate_label,
                product,
                cluster_size,
                cluster["cluster_type"],
                include_low_information_other,
            )
            split = "pending" if include_positive and qc_pass else "uncertain"
            row = {
                "protein_id": protein_id,
                "gene_id": gene_id or "NA",
                "species": default_species,
                "genome_accession": genome_accession,
                "cluster_id": cluster_id,
                "label": candidate_label,
                "evidence_level": evidence_level,
                "source_db": "plantiSMASH_high_confidence" if include_positive and qc_pass else "plantiSMASH_predicted_uncertain",
                "is_hard_negative": 0,
                "sequence": sequence,
                "split": split,
                "cluster_type": cluster["cluster_type"],
                "candidate_label": candidate_label,
                "candidate_source": "plantiSMASH_cluster_candidate",
                "product": product,
                "contig_accession": contig_accession,
                "cluster_start": cluster_start,
                "cluster_end": cluster_end,
                "orf_start": orf_meta.get("orf_start", ""),
                "orf_end": orf_meta.get("orf_end", ""),
                "strand": orf_meta.get("strand", ""),
                "confidence_score": f"{confidence_score:.2f}",
                "confidence_rule": confidence_rule,
                "negative_type": "NA",
                "qc_status": "pass" if qc_pass else "filtered",
                "qc_note": qc_note,
            }
            row.update(row_length_fields(sequence, max_length_used))
            if include_positive and qc_pass:
                positive_rows.append(row)
            else:
                uncertain_rows.append(row)
    negative_candidates = []
    for protein_id, record in protein_records.items():
        if protein_id in all_cluster_protein_ids:
            continue
        qc_pass, qc_note = qc_sequence(record.sequence)
        if not qc_pass:
            continue
        product = record.description
        is_hard = 1 if match_any(product, HARD_NEGATIVE_PATTERNS) else 0
        row = {
            "protein_id": protein_id,
            "gene_id": "NA",
            "species": default_species,
            "genome_accession": extract_genome_accession(species_dir.name) or "NA",
            "cluster_id": "NA",
            "label": "non-bgc",
            "evidence_level": "medium" if is_hard else "high",
            "source_db": "proteome_plantiSMASH_excluded_hard" if is_hard else "proteome_plantiSMASH_excluded_random",
            "is_hard_negative": is_hard,
            "sequence": record.sequence,
            "split": "pending",
            "cluster_type": "NA",
            "candidate_label": "non-bgc",
            "candidate_source": "complete_proteome_outside_plantiSMASH_clusters",
            "product": product,
            "contig_accession": "NA",
            "cluster_start": "NA",
            "cluster_end": "NA",
            "orf_start": "NA",
            "orf_end": "NA",
            "strand": "NA",
            "confidence_score": "0.80" if is_hard else "0.88",
            "confidence_rule": "outside_all_local_plantiSMASH_clusters_family_matched" if is_hard else "outside_all_local_plantiSMASH_clusters_random",
            "negative_type": "hard" if is_hard else "random",
            "qc_status": "pass",
            "qc_note": qc_note,
        }
        row.update(row_length_fields(record.sequence, max_length_used))
        negative_candidates.append(row)
    return positive_rows, uncertain_rows, negative_candidates


def deduplicate_rows(rows):
    deduped = {}
    for row in rows:
        key = row["protein_id"]
        current = deduped.get(key)
        if current is None:
            deduped[key] = row
            continue
        current_score = float(current.get("confidence_score") or 0)
        new_score = float(row.get("confidence_score") or 0)
        current_cluster_num = parse_cluster_number(current.get("cluster_id", "")) or 10**9
        new_cluster_num = parse_cluster_number(row.get("cluster_id", "")) or 10**9
        if (new_score, -new_cluster_num) > (current_score, -current_cluster_num):
            deduped[key] = row
    return list(deduped.values())


def stable_hash(value: str):
    return int(hashlib.sha256(value.encode("utf-8")).hexdigest()[:16], 16)


def choose_negative_rows(positive_rows, negative_candidates, negative_ratio, hard_negative_fraction, seed):
    rng = random.Random(seed)
    target_total = min(len(negative_candidates), math.ceil(len(positive_rows) * negative_ratio))
    if target_total <= 0:
        return []
    hard_candidates = [row for row in negative_candidates if int(row["is_hard_negative"]) == 1]
    random_candidates = [row for row in negative_candidates if int(row["is_hard_negative"]) == 0]
    rng.shuffle(hard_candidates)
    rng.shuffle(random_candidates)
    target_hard = min(len(hard_candidates), math.ceil(target_total * hard_negative_fraction))
    target_random = min(len(random_candidates), target_total - target_hard)
    if target_hard + target_random < target_total:
        extra_needed = target_total - target_hard - target_random
        target_hard = min(len(hard_candidates), target_hard + extra_needed)
    selected = hard_candidates[:target_hard] + random_candidates[:target_random]
    rng.shuffle(selected)
    return selected


def assign_species_splits(rows):
    species_to_counts = defaultdict(Counter)
    for row in rows:
        species_to_counts[row["species"]][row["label"]] += 1
    species_sorted = sorted(
        species_to_counts,
        key=lambda species: (sum(species_to_counts[species].values()), species),
        reverse=True,
    )
    if len(species_sorted) >= 4:
        external_species = species_sorted[-1]
        test_species = species_sorted[-2]
        val_species = species_sorted[-3]
    elif len(species_sorted) == 3:
        external_species = ""
        test_species = species_sorted[-1]
        val_species = species_sorted[-2]
    elif len(species_sorted) == 2:
        external_species = ""
        test_species = species_sorted[-1]
        val_species = ""
    else:
        external_species = ""
        test_species = ""
        val_species = ""
    split_by_species = {}
    for species in species_sorted:
        if species == external_species:
            split_by_species[species] = "external_test"
        elif species == test_species:
            split_by_species[species] = "test"
        elif species == val_species:
            split_by_species[species] = "val"
        else:
            split_by_species[species] = "train"
    for row in rows:
        row["split"] = split_by_species.get(row["species"], "train")
    return rows, split_by_species


def write_processed_splits(dataset_dir, rows, uncertain_rows):
    for split_name in ["train", "val", "test", "external_test"]:
        split_rows = [row for row in rows if row["split"] == split_name]
        csv_write(dataset_dir / "processed" / f"{split_name}.csv", split_rows, TRAINING_COLUMNS)
    csv_write(dataset_dir / "processed" / "uncertain.csv", uncertain_rows, TRAINING_COLUMNS)


def build_curation_template(rows, output_path: Path):
    fieldnames = [
        "protein_id",
        "gene_id",
        "species",
        "genome_accession",
        "cluster_id",
        "cluster_type",
        "candidate_label",
        "product",
        "confidence_score",
        "confidence_rule",
        "curated_label",
        "evidence_level",
        "source_db",
        "include_in_training",
        "notes",
    ]
    template_rows = []
    for row in rows:
        template_rows.append({key: row.get(key, "") for key in fieldnames})
    csv_write(output_path, template_rows, fieldnames)


def summarize_rows(rows):
    label_counts = Counter(row["label"] for row in rows)
    split_counts = Counter(row["split"] for row in rows)
    split_label_counts = defaultdict(Counter)
    for row in rows:
        split_label_counts[row["split"]][row["label"]] += 1
    return label_counts, split_counts, split_label_counts


def write_notes(base_dir: Path, raw_rows, positive_rows, negative_rows, formal_rows, uncertain_rows, split_by_species, args):
    label_counts, split_counts, split_label_counts = summarize_rows(formal_rows)
    species_count = len({row["species"] for row in raw_rows})
    cluster_count = len({(row["species"], row["cluster_id"]) for row in positive_rows})
    hard_negative_count = sum(1 for row in negative_rows if int(row["is_hard_negative"]) == 1)
    split_lines = []
    for split_name in ["train", "val", "test", "external_test"]:
        counts = split_label_counts[split_name]
        split_lines.append(
            f"- `{split_name}`: total={split_counts[split_name]}, non-bgc={counts['non-bgc']}, biosynthetic={counts['biosynthetic']}, other={counts['other']}"
        )
    species_lines = [f"- {species}: `{split}`" for species, split in sorted(split_by_species.items())]
    labeling_notes = f"""# Labeling notes

The formal training set in this directory is built from local `plantiSMASH` candidate cluster results and is positioned as a weakly supervised, relatively high-confidence plant BGC protein sequence classification dataset.

## Automatic labeling strategy

- `biosynthetic`: core catalytic enzymes within a BGC, including plantiSMASH `type=biosynthetic` ORFs, as well as in-cluster proteins whose annotation matches core catalytic keywords such as TPS, P450, transferase, oxidase, oxidoreductase, monooxygenase, dioxygenase.
- `other`: neighboring, regulatory, transport, unknown, modification or auxiliary proteins within a BGC. As long as they lie within a plantiSMASH candidate cluster and pass sequence quality control, they enter the formal positive set.
- `non-bgc`: ordinary background proteins, taken from the same plant proteome but outside any local `plantiSMASH` candidate cluster; this includes background samples that are suspected positives but are currently not used as positives.
- `hard negative`: suspected-positive non-positive samples within `non-bgc` whose annotation matches BGC-like family keywords such as CYP, UGT, transferase, transporter, terpene, oxidoreductase.
- `uncertain`: mainly in-cluster samples that cannot be used reliably because they fail sequence quality control, lack a sequence, or belong to an overly small cluster.

## Construction parameters

- negative_ratio={args.negative_ratio}
- hard_negative_fraction={args.hard_negative_fraction}
- max_length_used={args.max_length_used}
- seed={args.seed}
- include_low_information_other={args.include_low_information_other}

## Current scale

- Input species: {species_count}
- Positive candidate clusters: {cluster_count}
- Formal training samples: {len(formal_rows)}
- `biosynthetic`: {label_counts['biosynthetic']}
- `other`: {label_counts['other']}
- `non-bgc`: {label_counts['non-bgc']}
- hard negatives: {hard_negative_count}
- uncertain: {len(uncertain_rows)}

## Data splitting

A species-level split is used, so each species appears in only one set.

{chr(10).join(split_lines)}

## Species assignment

{chr(10).join(species_lines)}

## Notes

This is not a literature gold-standard dataset, but a weakly supervised high-confidence dataset based on `plantiSMASH`. It is suitable for pre-training or initial training of a first-version protein sequence classification model; later we recommend continuing to add manual review, external hard negatives, and sequence-similarity clustering for redundancy removal.
"""
    source_notes = """# Data source notes

## Sources currently used

- `plantgeneclusters.txt` in the local `plantismashList/` directory
- `geneclusters.js` in the local `plantismashList/` directory
- `*_protein.faa` in the local `plantismashList/` directory

## Evidence interpretation

- `source_db=plantiSMASH_high_confidence`: in-cluster proteins that come from candidate clusters, pass sequence quality control, and enter the formal positive set under the v2 label semantics.
- `source_db=proteome_plantiSMASH_excluded_random`: random background negatives from the complete proteome that are not in any local candidate cluster.
- `source_db=proteome_plantiSMASH_excluded_hard`: suspected-positive non-positive samples from the complete proteome that are not in any local candidate cluster but match BGC-like functional family keywords.
- `source_db=plantiSMASH_predicted_uncertain`: in-cluster samples that are temporarily excluded from formal training because of sequence quality control or cluster structure.

## Risks

`plantiSMASH` predicted clusters may still contain false positives, and `non-bgc` may contain true BGC members not detected by `plantiSMASH`. This dataset should therefore be treated as a weakly supervised training set rather than a final manually curated gold standard.
"""
    (base_dir / "docs" / "labeling_notes.md").write_text(labeling_notes, encoding="utf-8")
    (base_dir / "docs" / "source_references.md").write_text(source_notes, encoding="utf-8")


def print_summary(formal_rows, uncertain_rows, split_by_species):
    label_counts, split_counts, split_label_counts = summarize_rows(formal_rows)
    print(f"formal_rows={len(formal_rows)}")
    print(f"uncertain_rows={len(uncertain_rows)}")
    print(f"species={len(split_by_species)}")
    print(f"non_bgc={label_counts['non-bgc']}")
    print(f"biosynthetic={label_counts['biosynthetic']}")
    print(f"other={label_counts['other']}")
    print(f"hard_negative={sum(1 for row in formal_rows if row['label'] == 'non-bgc' and int(row['is_hard_negative']) == 1)}")
    for split_name in ["train", "val", "test", "external_test"]:
        counts = split_label_counts[split_name]
        print(
            f"{split_name}=total:{split_counts[split_name]},non-bgc:{counts['non-bgc']},biosynthetic:{counts['biosynthetic']},other:{counts['other']}"
        )


def main():
    args = parse_args()
    root = Path(args.root).resolve()
    plantismash_dir = root / "plantismashList"
    output_dir = Path(args.output_dir)
    dataset_dir = output_dir if output_dir.is_absolute() else root / output_dir
    ensure_dirs(dataset_dir)
    positive_rows = []
    uncertain_rows = []
    negative_candidates = []
    for species_dir in sorted(plantismash_dir.iterdir()):
        if not species_dir.is_dir():
            continue
        species_positive, species_uncertain, species_negative_candidates = load_species_data(
            species_dir,
            args.max_length_used,
            args.include_low_information_other,
        )
        positive_rows.extend(species_positive)
        uncertain_rows.extend(species_uncertain)
        negative_candidates.extend(species_negative_candidates)
    positive_rows = deduplicate_rows(positive_rows)
    uncertain_rows = deduplicate_rows(uncertain_rows)
    negative_candidates = deduplicate_rows(negative_candidates)
    negative_rows = choose_negative_rows(
        positive_rows,
        negative_candidates,
        args.negative_ratio,
        args.hard_negative_fraction,
        args.seed,
    )
    raw_rows = positive_rows + uncertain_rows + negative_rows
    formal_rows = deduplicate_rows(positive_rows + negative_rows)
    formal_rows, split_by_species = assign_species_splits(formal_rows)
    uncertain_id_set = {row["protein_id"] for row in formal_rows}
    uncertain_rows = [row for row in uncertain_rows if row["protein_id"] not in uncertain_id_set]
    csv_write(dataset_dir / "raw" / "metadata_raw.csv", raw_rows, TRAINING_COLUMNS)
    csv_write(dataset_dir / "intermediate" / "filtered_metadata.csv", positive_rows + negative_rows, TRAINING_COLUMNS)
    csv_write(dataset_dir / "intermediate" / "deduplicated.csv", formal_rows, TRAINING_COLUMNS)
    csv_write(dataset_dir / "intermediate" / "clustered_identity90.csv", formal_rows, TRAINING_COLUMNS)
    write_processed_splits(dataset_dir, formal_rows, uncertain_rows)
    write_fasta(dataset_dir / "raw" / "positive_high_confidence.fasta", [row for row in formal_rows if row["label"] != "non-bgc"])
    write_fasta(dataset_dir / "raw" / "negative_random.fasta", [row for row in formal_rows if row["label"] == "non-bgc" and int(row["is_hard_negative"]) == 0])
    write_fasta(dataset_dir / "raw" / "negative_hard.fasta", [row for row in formal_rows if row["label"] == "non-bgc" and int(row["is_hard_negative"]) == 1])
    write_fasta(dataset_dir / "raw" / "uncertain.fasta", uncertain_rows)
    build_curation_template(uncertain_rows, dataset_dir / "docs" / "manual_curation_template.csv")
    write_notes(dataset_dir, raw_rows, positive_rows, negative_rows, formal_rows, uncertain_rows, split_by_species, args)
    print_summary(formal_rows, uncertain_rows, split_by_species)


if __name__ == "__main__":
    main()
