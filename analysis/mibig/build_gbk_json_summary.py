# -*- coding: utf-8 -*-
"""
Summarize mibig_gbk_4.0 and mibig_json_4.0
Output: gbk_json_source_summary.csv
Fields:
  bgc_id,
  gbk_file, gbk_source, gbk_organism,
  json_taxonomy, ncbi_tax_id,
  loci_accession, loci_start, loci_end,
  status, quality, completeness,
  organism_match
"""
import os
import csv
import json

BASE = os.environ.get("PHYTOBGC_BASE", "MibigData")
GBK_DIR = os.path.join(BASE, "mibig_gbk_4.0")
JSON_DIR = os.path.join(BASE, "mibig_json_4.0")
OUT = os.path.join(BASE, "gbk_json_source_summary.csv")

def parse_gbk_head(path):
    src = org = None
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("SOURCE"):
                src = line[12:].strip()
            elif line.startswith("  ORGANISM"):
                org = line[12:].strip()
                break
    return src, org

def normalize(s):
    return " ".join((s or "").split()).strip().lower()

rows = []
for fn in sorted(os.listdir(GBK_DIR)):
    if not fn.endswith(".gbk"):
        continue
    bgc = fn[:-4]
    gbk_src, gbk_org = parse_gbk_head(os.path.join(GBK_DIR, fn))
    jpath = os.path.join(JSON_DIR, bgc + ".json")
    row = {
        "bgc_id": bgc,
        "gbk_file": fn,
        "gbk_source": gbk_src or "",
        "gbk_organism": gbk_org or "",
        "json_taxonomy": "",
        "ncbi_tax_id": "",
        "loci_accession": "",
        "loci_start": "",
        "loci_end": "",
        "status": "",
        "quality": "",
        "completeness": "",
        "organism_match": "",
    }
    if os.path.exists(jpath):
        try:
            j = json.load(open(jpath, encoding="utf-8"))
            tax = j.get("taxonomy", {})
            row["json_taxonomy"] = tax.get("name", "")
            row["ncbi_tax_id"] = str(tax.get("ncbiTaxId", ""))
            row["status"] = j.get("status", "")
            row["quality"] = j.get("quality", "")
            row["completeness"] = j.get("completeness", "")
            loci = j.get("loci", [])
            if loci:
                row["loci_accession"] = loci[0].get("accession", "")
                row["loci_start"] = str(loci[0].get("location", {}).get("from", ""))
                row["loci_end"] = str(loci[0].get("location", {}).get("to", ""))
            if row["json_taxonomy"] and gbk_org:
                row["organism_match"] = "yes" if normalize(row["json_taxonomy"]) in normalize(gbk_org) or normalize(gbk_org) in normalize(row["json_taxonomy"]) else "no"
        except Exception as e:
            row["json_taxonomy"] = f"ERROR:{e}"
    rows.append(row)

fields = ["bgc_id","gbk_file","gbk_source","gbk_organism","json_taxonomy","ncbi_tax_id","loci_accession","loci_start","loci_end","status","quality","completeness","organism_match"]
with open(OUT, "w", encoding="utf-8-sig", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=fields)
    w.writeheader()
    w.writerows(rows)

print("rows:", len(rows))
print("out:", OUT)
