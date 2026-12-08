# -*- coding: utf-8 -*-
"""
Full pipeline: rebuild species_reference_json based on the original MIBIG IDs in per_BGC_faa,
then update matched_np_ids to IDs from the complete proteome via three-level matching:
  1) Exact sequence match
  2) ID match (version suffix removed)
  3) diamond blastp lenient match (pident>=95 and qcovhsp>=80, keep the highest bitscore)
  4) Still no match -> keep the original ID
"""
import os
import csv
import json
import subprocess
import tempfile

BASE = os.environ.get("PHYTOBGC_BASE", "MibigData/plant_BGC")
FAA_DIR = os.path.join(BASE, "faa_files")
MIBIG_FAA_DIR = os.path.join(BASE, "per_BGC_faa")
JSON_DIR = os.path.join(BASE, "species_reference_json")
MAP_CSV = os.path.join(FAA_DIR, "faa_species_map.csv")
CSV_PATH = os.path.join(BASE, "plant_BGC_info.csv")
DIAMOND = os.path.join(os.environ["TEMP"], "diamond_bin", "diamond.exe")
WORK = os.path.join(os.environ["TEMP"], "diamond_work")
os.makedirs(WORK, exist_ok=True)

PID_MIN = 95.0  # identity %
QCOV_MIN = 80   # query coverage %

def safe_name(n):
    return n.replace(".", "").replace(" ", "_")

def parse_faa(path):
    recs, cur, buf = [], None, []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if cur:
                    recs.append((cur, "".join(buf).upper()))
                cur, buf = line[1:].split()[0], []
            elif line:
                buf.append(line)
    if cur:
        recs.append((cur, "".join(buf).upper()))
    return recs

# ---------- 1. MIBIG proteins (last field is the accession) ----------
mibig_seq = {}
bgc_prot = {}  # bgc_id -> [pid,...] in order of appearance
for fn in sorted(os.listdir(MIBIG_FAA_DIR)):
    if not fn.endswith(".faa"):
        continue
    bgc = fn[:-4]
    bgc_prot[bgc] = []
    for pid, seq in parse_faa(os.path.join(MIBIG_FAA_DIR, fn)):
        real = pid.split("|")[-1]
        mibig_seq[real] = seq
        bgc_prot[bgc].append(real)
print(f"Total MIBIG proteins: {len(mibig_seq)}")

# ---------- 2. CSV product_info ----------
prod = {}
for r in csv.DictReader(open(CSV_PATH, encoding="utf-8-sig", newline="")):
    prod[r["BGC_ID"]] = r

sp2faa = {r["species"]: r["faa_file"] for r in csv.DictReader(open(MAP_CSV, encoding="utf-8-sig", newline=""))}

# ---------- 3. Process species one by one ----------
grand = {"exact": 0, "idonly": 0, "blast": 0, "un": 0}
blast_log = []
for sp in sorted(sp2faa):
    jfn = safe_name(sp) + ".json"
    jpath = os.path.join(JSON_DIR, jfn)
    if not os.path.exists(jpath):
        print(f"[SKIP] {sp}: no corresponding JSON")
        continue
    # Build entries
    bgc_ids = sorted(b for b in bgc_prot if b in prod and prod[b]["Species"] == sp)
    entries = []
    for b in bgc_ids:
        r = prod[b]
        entries.append({
            "bgc_id": b,
            "product_info": {
                "accession": b,
                "compounds": [c.strip() for c in r["Compounds"].split(";") if c.strip()],
                "biosynthesis_classes": [c.strip() for c in r["Biosynthetic_Class"].split(";") if c.strip()],
            },
            "matched_np_ids": bgc_prot[b],
        })
    orig_pids = [p for e in entries for p in e["matched_np_ids"]]
    wanted = {p: mibig_seq[p] for p in orig_pids}
    wanted_seqs = {s: p for p, s in wanted.items()}
    wanted_nover = {p.split(".")[0]: p for p in orig_pids}

    # Stream-scan the proteome
    exact_hits, id_hits = {}, {}
    st = {"full": None, "nover": None, "buf": []}

    def flush():
        if st["full"] is None:
            return
        seq = "".join(st["buf"]).upper()
        if st["nover"] in wanted_nover:
            mp = wanted_nover[st["nover"]]
            id_hits.setdefault(mp, st["full"])
        mp2 = wanted_seqs.get(seq)
        if mp2 is not None:
            exact_hits.setdefault(mp2, st["full"])

    for line in open(os.path.join(FAA_DIR, sp2faa[sp]), encoding="utf-8", errors="replace"):
        line = line.strip()
        if line.startswith(">"):
            flush()
            st["full"] = line[1:].split()[0]
            st["nover"] = st["full"].split(".")[0]
            st["buf"] = []
        elif line:
            st["buf"].append(line)
    flush()

    matched = {}
    for p in orig_pids:
        if p in exact_hits:
            matched[p] = exact_hits[p]
        elif p in id_hits:
            matched[p] = id_hits[p]
    unmatched = [p for p in orig_pids if p not in matched]

    # ---------- diamond blastp for unmatched proteins ----------
    blast_hits = {}
    if unmatched:
        qpath = os.path.join(WORK, "query.faa")
        with open(qpath, "w", encoding="utf-8") as fh:
            for p in unmatched:
                fh.write(f">{p}\n{mibig_seq[p]}\n")
        db = os.path.join(WORK, safe_name(sp))
        subprocess.run([DIAMOND, "makedb", "--in", os.path.join(FAA_DIR, sp2faa[sp]),
                        "-d", db, "--quiet"], check=True, capture_output=True)
        out = os.path.join(WORK, "out.tsv")
        subprocess.run([DIAMOND, "blastp", "-d", db, "-q", qpath, "-o", out,
                        "--id", str(int(PID_MIN)), "--query-cover", str(QCOV_MIN),
                        "--max-target-seqs", "1", "--outfmt",
                        "6", "qseqid", "sseqid", "pident", "qcovhsp", "bitscore",
                        "--threads", "8", "--quiet"], check=True, capture_output=True)
        for line in open(out, encoding="utf-8"):
            q, s, pi, qc, bs = line.strip().split("\t")
            if q not in blast_hits or float(bs) > blast_hits[q][2]:
                blast_hits[q] = (s, float(pi), float(bs))
        for f in (db + ".dmnd", out, qpath):
            if os.path.exists(f):
                os.remove(f)

    # ---------- Apply ----------
    stats = {"exact": 0, "idonly": 0, "blast": 0, "un": []}
    for e in entries:
        new_ids = []
        for p in e["matched_np_ids"]:
            if p in exact_hits:
                stats["exact"] += 1
                nid = exact_hits[p]
            elif p in id_hits:
                stats["idonly"] += 1
                nid = id_hits[p]
            elif p in blast_hits:
                s, pi, bs = blast_hits[p]
                stats["blast"] += 1
                nid = s
                blast_log.append(f"{sp}|{e['bgc_id']}|{p} -> {s} (pident={pi:.1f}%, bitscore={bs:.0f})")
            else:
                stats["un"].append(p)
                nid = p
            if nid not in new_ids:
                new_ids.append(nid)
        e["matched_np_ids"] = new_ids

    with open(jpath, "w", encoding="utf-8") as fh:
        json.dump(entries, fh, ensure_ascii=False, indent=4)

    tot = stats["exact"] + stats["idonly"] + stats["blast"] + len(stats["un"])
    grand["exact"] += stats["exact"]; grand["idonly"] += stats["idonly"]
    grand["blast"] += stats["blast"]; grand["un"] += len(stats["un"])
    print(f"[{sp}] {tot} proteins: exact {stats['exact']}, ID-only {stats['idonly']}, blastp {stats['blast']}, unmatched {len(stats['un'])}")
    if stats["un"]:
        print("   unmatched:", ", ".join(stats["un"]))

print("\n===== blastp lenient match details (>=95% identity, qcov>=80%) =====")
for l in blast_log:
    print(l)
print(f"\nTotal: exact {grand['exact']}, ID-only {grand['idonly']}, blastp {grand['blast']}, unmatched {grand['un']}")
