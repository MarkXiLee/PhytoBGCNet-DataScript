# -*- coding: utf-8 -*-
"""
Generate MIBIG plant known BGC reference JSON files per species.
Format follows high_completeness_bgcs_info.json:
[
    {
        "bgc_id": "BGC0000670",
        "product_info": {
            "accession": "BGC0000670",
            "compounds": ["..."],
            "biosynthesis_classes": ["..."]
        },
        "matched_np_ids": ["NP_xxx.1", ...]
    },
    ...
]
- One JSON per species, stored in plant_BGC/species_reference_json/
- matched_np_ids are extracted from the FASTA headers in per_BGC_faa (the 5th pipe-delimited field is the protein accession)
"""
import os
import csv
import json

BASE = os.environ.get("PHYTOBGC_BASE", "MibigData")
CSV_PATH = os.path.join(BASE, "plant_BGC", "plant_BGC_info.csv")
FAA_DIR = os.path.join(BASE, "plant_BGC", "per_BGC_faa")
OUT_DIR = os.path.join(BASE, "plant_BGC", "species_reference_json")

os.makedirs(OUT_DIR, exist_ok=True)

# ---------- Read CSV, group by species ----------
with open(CSV_PATH, encoding="utf-8-sig", newline="") as fh:
    rows = list(csv.DictReader(fh))

species_map = {}  # species -> [row, ...]
for r in rows:
    species_map.setdefault(r["Species"], []).append(r)

# ---------- Extract protein accessions from faa headers ----------
def get_protein_ids(bgc_id):
    path = os.path.join(FAA_DIR, bgc_id + ".faa")
    ids = []
    if not os.path.exists(path):
        return ids
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                fields = line[1:].strip().split("|")
                if len(fields) >= 5:
                    # The last field is the protein accession (e.g. NP_199609.1), consistent with the reference file
                    pid = fields[-1]
                    if pid not in ids:
                        ids.append(pid)
    return ids

# ---------- Write one JSON per species ----------
def safe_name(name):
    return name.replace(".", "").replace(" ", "_")

total_bgcs = 0
for species in sorted(species_map):
    entries = []
    bgc_rows = sorted(species_map[species], key=lambda r: r["BGC_ID"])
    for r in bgc_rows:
        bgc_id = r["BGC_ID"]
        compounds = [c.strip() for c in r["Compounds"].split(";") if c.strip()]
        classes = [c.strip() for c in r["Biosynthetic_Class"].split(";") if c.strip()]
        entries.append({
            "bgc_id": bgc_id,
            "product_info": {
                "accession": bgc_id,
                "compounds": compounds,
                "biosynthesis_classes": classes,
            },
            "matched_np_ids": get_protein_ids(bgc_id),
        })
    out_path = os.path.join(OUT_DIR, safe_name(species) + ".json")
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(entries, fh, ensure_ascii=False, indent=4)
    total_bgcs += len(entries)
    print(f"{species}: {len(entries)} BGCs -> {out_path}")

print(f"\n{len(species_map)} species in total, {total_bgcs} BGCs.")
