"""One-off probe script: summarize plant BGCs and available protein sequences in MIBiG v4.0.
Statistics only; no training data is produced."""
import os
import json
import glob
from collections import Counter

MIBIG_DIR = os.path.join(os.path.dirname(__file__), "..", "hmm", "mibig_json_4.0")

# Common genus-name keywords for plants (Streptophyta / Viridiplantae), used as a heuristic when the kingdom field is absent
PLANT_HINTS = [
    "arabidopsis", "oryza", "sorghum", "zea mays", "solanum", "nicotiana",
    "glycine", "medicago", "vitis", "populus", "physcomitr", "selaginella",
    "catharanthus", "papaver", "panax", "taxus", "artemisia", "salvia",
    "hordeum", "triticum", "avena", "lotus", "lactuca", "helianthus",
    "gossypium", "brassica", "citrus", "malus", "fragaria", "cucumis",
    "capsicum", "petunia", "antirrhinum", "digitalis", "camptotheca",
    "rauvolfia", "thalictrum", "ginkgo", "amborella", "marchantia",
]


def is_plant(name: str) -> bool:
    low = name.lower()
    return any(h in low for h in PLANT_HINTS)


def main():
    files = sorted(glob.glob(os.path.join(MIBIG_DIR, "*.json")))
    print(f"total BGC json: {len(files)}")

    total = 0
    plant_bgc = 0
    plant_with_seq = 0
    plant_genes_total = 0
    plant_genes_with_seq = 0
    class_counter = Counter()
    plant_examples = []

    for fp in files:
        try:
            with open(fp, "r", encoding="utf-8") as fh:
                data = json.load(fh)
        except Exception as e:
            print(f"skip {os.path.basename(fp)}: {e}")
            continue
        total += 1
        tax = data.get("taxonomy", {})
        name = tax.get("name", "")
        if not is_plant(name):
            continue
        plant_bgc += 1

        genes = data.get("genes", {})
        to_add = genes.get("to_add", []) or []
        n_seq = sum(1 for g in to_add if g.get("translation"))
        plant_genes_total += len(to_add)
        plant_genes_with_seq += n_seq
        if n_seq > 0:
            plant_with_seq += 1

        classes = data.get("biosynthesis", {}).get("classes", []) or []
        for c in classes:
            class_counter[c.get("class", "NA")] += 1

        if len(plant_examples) < 30:
            plant_examples.append(
                (data.get("accession"), name, len(to_add), n_seq,
                 [c.get("class") for c in classes])
            )

    print(f"\n=== plant heuristic ===")
    print(f"plant BGC (by name hint): {plant_bgc}")
    print(f"plant BGC with >=1 translation: {plant_with_seq}")
    print(f"plant genes total (to_add): {plant_genes_total}")
    print(f"plant genes with translation: {plant_genes_with_seq}")
    print(f"\nplant BGC class distribution: {class_counter.most_common()}")
    print(f"\n--- examples (accession, organism, n_genes, n_with_seq, classes) ---")
    for ex in plant_examples:
        print(ex)


if __name__ == "__main__":
    main()
