# -*- coding: utf-8 -*-
"""stage1 coarse-screening threshold rescue analysis:
For genes not selected by stage1 (below the probable threshold of 0.70), apply the rule
"excluding prob_non_bgc, compare prob_biosynthetic vs prob_other, take the higher one and rescue it if > threshold t",
scan the threshold t, combine precision (fraction of true BGC genes among the rescued) and rescue rate (fraction of missed BGC genes rescued), and find the optimal threshold.
The gold-standard mapping logic is identical to build_coverage_report_v2.py (per BGC, pick the assembly coordinate system with the most mappings).
Output: plant_BGC/stage1_threshold_report.html
"""
import os
import csv
import json
import re
import html
from collections import Counter, defaultdict

BASE = os.environ.get("PHYTOBGC_BASE", "MibigData/plant_BGC")
OUT = os.path.join(BASE, "stage1_threshold_report.html")
ANA = os.path.join(BASE, "analyzeresults")
TESTED = {d for d in os.listdir(ANA) if os.path.isdir(os.path.join(ANA, d))}
prod = {r["BGC_ID"]: r for r in csv.DictReader(open(os.path.join(BASE, "plant_BGC_info.csv"), encoding="utf-8-sig", newline=""))}
match_all = json.load(open(os.path.join(BASE, "protein_match_all.json"), encoding="utf-8"))
tj = json.load(open(os.path.join(BASE, "protein_tiers.json"), encoding="utf-8"))["tiers"]
map_rows = list(csv.DictReader(open(os.path.join(BASE, "faa_files", "faa_species_map.csv"), encoding="utf-8-sig", newline="")))
NEW5 = {"GCA_000151685.2", "GCA_000510995.2", "GCA_001433935.1", "GCF_000188115.4", "GCF_001659605.2"}
sp2v1asm = {r["species"]: r["assembly_acc"] for r in map_rows
            if r["assembly_acc"] in TESTED and r["assembly_acc"] not in NEW5}

TIER_GROUP = {"same_id": "A", "same_gene_id_diff": "A", "A": "A", "B": "B", "C": "C", "D": "D"}
MAPPED = {"A", "B", "C"}

def parse_asm(note):
    m = re.search(r"来源组装 (\S+)", note or "")
    return m.group(1) if m else None

# ---------- 1. Reproduce the v2 gold-standard mapping: gold_per_asm[asm] = {gold_id}, plus per-BGC records ----------
bgc_recs = []  # {species, bgc, asm, golds:set, excluded:bool}
for sp in sorted(match_all):
    for bgc, comp, plist in match_all[sp]:
        if bgc not in prod:
            continue
        n_all = len(plist)
        cand = defaultdict(dict)
        v1_asm = sp2v1asm.get(sp)
        for e in tj.get(bgc, []):
            tg = TIER_GROUP.get(e["tier"], "D")
            if tg in MAPPED and v1_asm:
                cand[v1_asm][e["orig"]] = {"gold": e["mapped"], "status": e["tier"]}
        for p, f, st, _pi, _qc, note in plist:
            if TIER_GROUP.get(st) in MAPPED:
                a = parse_asm(note)
                if a:
                    cand[a][p] = {"gold": f, "status": st}
        if not cand:
            continue
        complete = [a for a, s in cand.items() if len(s) == n_all]
        if complete:
            best_asm = v1_asm if v1_asm in complete else min(complete, key=lambda a: (a not in TESTED, a))
        else:
            best_asm = min(cand, key=lambda a: (-len(cand[a]), a not in TESTED, a))
        mdict = cand[best_asm]
        golds = {mdict[p]["gold"] for p in mdict}
        bgc_recs.append({"species": sp, "bgc": bgc, "asm": best_asm, "golds": golds,
                         "excluded": len(mdict) < n_all})

gold_per_asm = defaultdict(set)
for r in bgc_recs:
    gold_per_asm[r["asm"]] |= r["golds"]
tot_gold = sum(len(r["golds"]) for r in bgc_recs)

# ---------- 2. Load stage1 predictions for each assembly ----------
asm_data = {}  # asm -> {rows_by_id, sel, pool:[(ws,is_gold,pred_cls,id)], n_prot}
for asm in sorted(gold_per_asm):
    p_csv = os.path.join(ANA, asm, "stage1", "stage1_predictions.csv")
    p_fa = os.path.join(ANA, asm, "stage1", "predicted_bgc_genes.fasta")
    if asm not in TESTED or not os.path.exists(p_csv):
        asm_data[asm] = None  # no analysis results
        continue
    rows = {}
    for r in csv.DictReader(open(p_csv, encoding="utf-8-sig", newline="")):
        pb, po = float(r["prob_biosynthetic"]), float(r["prob_other"])
        rows[r["id"]] = (r["prediction"], pb, po, max(pb, po))
    sel = set()
    for line in open(p_fa, encoding="utf-8", errors="replace"):
        if line.startswith(">"):
            sel.add(line[1:].split()[0])
    asm_data[asm] = {"rows": rows, "sel": sel}

# Verify that the selection rule is reproduced: sel == {biosynthetic & pb>=0.7} ∪ {other & po>=0.7}
rule_chk = Counter()
for asm, d in asm_data.items():
    if d is None:
        continue
    expect = {i for i, (pc, pb, po, ws) in d["rows"].items()
              if (pc == "biosynthetic" and pb >= 0.7) or (pc == "other" and po >= 0.7)}
    rule_chk["asm"] += 1
    rule_chk["diff"] += len(expect ^ d["sel"])
    rule_chk["gold_in_csv"] += sum(1 for r in bgc_recs if r["asm"] == asm
                                   for g in r["golds"] if g not in d["rows"])

# ---------- 3. Per assembly: detected/missed + unselected pool ----------
# missed gold details
missed_detail = []  # {asm,species,bgc,gold,pred,pb,po,ws,winner}
no_result_gold = 0
per_asm = []
for asm, d in sorted(asm_data.items()):
    sp = next(r["species"] for r in bgc_recs if r["asm"] == asm)
    if d is None:
        no_result_gold += sum(len(r["golds"]) for r in bgc_recs if r["asm"] == asm)
        per_asm.append({"asm": asm, "sp": sp, "n_gold": sum(len(r["golds"]) for r in bgc_recs if r["asm"] == asm),
                        "note": "no analysis result"})
        continue
    rows, sel = d["rows"], d["sel"]
    golds = gold_per_asm[asm]
    detected = {g for g in golds if g in sel}
    missed = {g for g in golds - detected if g in rows}
    no_row = golds - detected - missed
    rule_chk["no_row"] += len(no_row)
    # unselected pool: (ws, is_gold, pred, id)
    pool = []
    for i, (pc, pb, po, ws) in rows.items():
        if i in sel:
            continue
        pool.append((ws, i in golds, pc, i))
    for g in missed:
        pc, pb, po, ws = rows[g]
        missed_detail.append({"asm": asm, "sp": sp, "gold": g, "pred": pc, "pb": pb, "po": po,
                              "ws": ws, "winner": "biosynthetic" if pb >= po else "other"})
    per_asm.append({"asm": asm, "sp": sp, "n_gold": len(golds), "n_det": len(detected),
                    "n_missed": len(missed), "n_no_row": len(no_row), "n_prot": len(rows),
                    "pool_n": len(pool), "pool_gold": sum(1 for _, ig, _, _ in pool if ig)})

n_detected_total = sum(len(gold_per_asm[a] & d["sel"]) for a, d in asm_data.items() if d)
n_gold_with_result = sum(p["n_gold"] for p in per_asm if "note" not in p)

# distribution of miss reasons
missed_pred_ct = Counter(m["pred"] for m in missed_detail)

# ---------- 4. Threshold sweep ----------
# Rule A (user's original rule): for all unselected genes, rescue if max(pb,po)>t
# Rule B (control): only unselected genes with prediction∈{biosynthetic,other} (non-bgc calls are not rescued)
# Rules B1/B2: B split by class (B1=biosynthetic calls only, using pb; B2=other calls only, using po)
pool_all = []     # (ws, is_gold, pred_cls)
for asm, d in asm_data.items():
    if d is None:
        continue
    golds = gold_per_asm[asm]
    sel = d["sel"]
    for i, (pc, pb, po, ws) in d["rows"].items():
        if i in sel:
            continue
        pool_all.append((ws, i in golds, pc))

pool_all.sort(key=lambda x: -x[0])
N = len(pool_all)
# Prefix: ws descending, prefix[i] = cumulative over the first i entries
# (n, gold, nonbgc call, gold and nonbgc call, bio call, gold and bio call, other call, gold and other call)
prefix = [(0,) * 8]
for ws, ig, pc in pool_all:
    p = prefix[-1]
    nb = pc == "non-bgc"
    bio = pc == "biosynthetic"
    oth = pc == "other"
    prefix.append((p[0] + 1, p[1] + (1 if ig else 0), p[2] + (1 if nb else 0),
                   p[3] + (1 if (ig and nb) else 0), p[4] + (1 if bio else 0),
                   p[5] + (1 if (ig and bio) else 0), p[6] + (1 if oth else 0),
                   p[7] + (1 if (ig and oth) else 0)))

n_missed_total = len(missed_detail)

def _lo(t):
    lo, hi = 0, N
    while lo < hi:
        mid = (lo + hi) // 2
        if pool_all[mid][0] > t:
            lo = mid + 1
        else:
            hi = mid
    return lo

tot_sel = sum(len(d["sel"]) for d in asm_data.values() if d)
cur_prec = n_detected_total / tot_sel if tot_sel else 0  # precision of the current stage1 selection set (reference)

def curve_at(t):
    p = prefix[_lo(t)]
    n, ng, nnb, gnb, nbio, gbio, noth, goth = p
    out = {
        "A":  {"rescued": n, "gold": ng},                          # all unselected, max(pb,po)>t
        "B":  {"rescued": n - nnb, "gold": ng - gnb},              # only prediction∈{bio,other}
        "B1": {"rescued": nbio, "gold": gbio},                     # only biosynthetic calls, pb>t
        "B2": {"rescued": noth, "gold": goth},                     # only other calls, po>t
    }
    for v in out.values():
        v["bg"] = v["rescued"] - v["gold"]
        v["rec"] = v["gold"] / n_missed_total if n_missed_total else 0
        v["prec"] = v["gold"] / v["rescued"] if v["rescued"] else 0
        pr, rc = v["prec"], v["rec"]
        v["f1"] = 2 * pr * rc / (pr + rc) if (pr + rc) else 0
    return out

THS = [round(0.25 + 0.005 * i, 3) for i in range(90)]  # 0.25 ~ 0.695
sweep = []
for t in THS:
    r = curve_at(t)
    row = {"t": t, "bgc": {}}
    for v in ("A", "B", "B1", "B2"):
        row[v] = r[v]
    sweep.append(row)

best = {v: max(sweep, key=lambda r: r[v]["f1"]) for v in ("A", "B", "B1", "B2")}

# BGC-level rescue curve: at each threshold, how many of the BGCs with missed genes can have ≥1 gene rescued
def bgc_gain_at(t, rule):
    n_any = n_save = 0
    for r in bgc_recs:
        d = asm_data.get(r["asm"])
        if d is None:
            continue
        missed_g = r["golds"] - (r["golds"] & d["sel"])
        if not missed_g:
            continue
        cnt = 0
        for g in missed_g:
            pc, pb, po, ws = d["rows"][g]
            if rule == "A":
                ok = ws > t
            elif rule == "B":
                ok = pc != "non-bgc" and ws > t
            elif rule == "B1":
                ok = pc == "biosynthetic" and pb > t
            else:
                ok = pc == "other" and po > t
            cnt += 1 if ok else 0
        if cnt:
            n_any += 1
            if not (r["golds"] & d["sel"]):
                n_save += 1
    return n_any, n_save

for row in sweep:
    for rule in ("A", "B", "B1"):
        row["bgc"][rule] = bgc_gain_at(row["t"], rule)

# Histogram: ws distribution of missed gold vs the background pool (0.05 per bin, 0~0.70)
def hist_ws(items):
    h = defaultdict(int)
    for ws in items:
        b = min(int(ws / 0.05), 13)
        h[b] += 1
    return h

gold_missed_ws = [m["ws"] for m in missed_detail]
bg_ws = [ws for ws, ig, pc in pool_all if not ig]
hist_gold = hist_ws(gold_missed_ws)
hist_bg = hist_ws(bg_ws)
bg_n = len(bg_ws)

# Per-assembly FP burden (rule B1, recommended threshold 0.55)
T_REC, RULE_REC = 0.55, "B1"
def rescued_ids(asm, t, rule="B"):
    d = asm_data[asm]
    out = {}
    for i, (pc, pb, po, ws) in d["rows"].items():
        if i in d["sel"]:
            continue
        if rule == "B" and pc == "non-bgc":
            continue
        if rule == "B1" and pc != "biosynthetic":
            continue
        if rule == "B1":
            sc = pb
        elif rule == "B2":
            sc, ok_cls = po, pc == "other"
            if not ok_cls:
                continue
        else:
            sc = ws
        if sc > t:
            out[i] = ("biosynthetic" if pb >= po else "other", ws)
    return out

fp_per_asm = []
sp_of_asm = {}
for r in bgc_recs:
    sp_of_asm.setdefault(r["asm"], r["species"])
for asm, d in sorted(asm_data.items()):
    if d is None:
        continue
    rid = rescued_ids(asm, T_REC, RULE_REC)
    golds = gold_per_asm[asm]
    fp_per_asm.append({"asm": asm, "sp": sp_of_asm.get(asm, "?"), "n_prot": len(d["rows"]),
                       "sel": len(d["sel"]), "pool": len(d["rows"]) - len(d["sel"]),
                       "resc_gold": sum(1 for i in rid if i in golds),
                       "resc_bg": sum(1 for i in rid if i not in golds)})

# BGC-level rescue statistics (recommended parameters)
n_bgc_with_missed = sum(1 for r in bgc_recs if asm_data.get(r["asm"]) and
                        (r["golds"] - (r["golds"] & asm_data[r["asm"]]["sel"])))
rec_any, rec_save = bgc_gain_at(T_REC, RULE_REC)
resc_gold_opt = sum(x["resc_gold"] for x in fp_per_asm)
resc_bg_opt = sum(x["resc_bg"] for x in fp_per_asm)
s1_rec_new = n_detected_total + resc_gold_opt

# Flags for genes rescued under the recommended parameters
for m in missed_detail:
    d = asm_data[m["asm"]]
    m["resc_B1_055"] = m["pred"] == "biosynthetic" and m["pb"] > T_REC
    m["resc_A_050"] = m["ws"] > 0.50
missed_detail.sort(key=lambda m: -m["ws"])

# ---------- Print ----------
print("Rule reproduction check: asm=%d, selection-set differences=%d, gold rows absent from predictions=%d, gold in assemblies without results=%d" %
      (rule_chk["asm"], rule_chk["diff"], rule_chk["no_row"], no_result_gold))
print("Gold standard (deduplicated physical genes): total=%d (v2 including duplicates=297), currently detected=%d (v2=185), missed=%d" %
      (tot_gold, n_detected_total, n_missed_total))
print("Miss reason distribution:", dict(missed_pred_ct))
print("Current selection set: %d genes, precision=%.2f%% (reference)" % (tot_sel, cur_prec * 100))
for v in ("A", "B", "B1", "B2"):
    b = best[v][v]
    print("Rule %s best F1: t=%.3f f1=%.4f rescued gold=%d/%d(%.1f%%) FP=%d precision=%.2f%%" %
          (v, best[v]["t"], b["f1"], b["gold"], n_missed_total, b["rec"] * 100, b["bg"], b["prec"] * 100))
print("Rule B best F1: t=%.3f f1=%.4f rescued gold=%d/%d(%.1f%%) FP=%d precision=%.2f%%" %
      (best["B"]["t"], best["B"]["B"]["f1"], best["B"]["B"]["gold"], n_missed_total,
       best["B"]["B"]["rec"] * 100, best["B"]["B"]["bg"], best["B"]["B"]["prec"] * 100))
print("Rule B1 best F1: t=%.3f f1=%.4f rescued gold=%d/%d(%.1f%%) FP=%d precision=%.2f%%" %
      (best["B1"]["t"], best["B1"]["B1"]["f1"], best["B1"]["B1"]["gold"], n_missed_total,
       best["B1"]["B1"]["rec"] * 100, best["B1"]["B1"]["bg"], best["B1"]["B1"]["prec"] * 100))
print("Recommended option B1@%.2f: rescued gold=%d FP=%d (marginal precision=%.2f%%, current pool=%.2f%%)" %
      (T_REC, resc_gold_opt, resc_bg_opt, resc_gold_opt / (resc_gold_opt + resc_bg_opt) * 100, cur_prec * 100))
print("BGC level: BGCs with missed genes=%d, BGCs with >=1 gene rescuable by B1@%.2f=%d (of which revived from zero detection=%d)" %
      (n_bgc_with_missed, T_REC, rec_any, rec_save))
print("s1 detection rate: %d/%d=%.1f%% -> %d/%d=%.1f%%" %
      (n_detected_total, n_gold_with_result, n_detected_total / n_gold_with_result * 100,
       s1_rec_new, n_gold_with_result, s1_rec_new / n_gold_with_result * 100))
print()
print("Threshold sweep (step 0.025): t | A gold/bg | B gold/bg | B1 gold/bg | B2 gold/bg | BGC rescue A/B/B1")
for row in sweep:
    if abs(row["t"] * 1000) % 25 == 0:
        print("%.3f | %3d/%-7d | %3d/%-7d | %3d/%-6d | %3d/%-6d | %d+%d/%d+%d/%d+%d" %
              (row["t"], row["A"]["gold"], row["A"]["bg"], row["B"]["gold"], row["B"]["bg"],
               row["B1"]["gold"], row["B1"]["bg"], row["B2"]["gold"], row["B2"]["bg"],
               row["bgc"]["A"][0], row["bgc"]["A"][1], row["bgc"]["B"][0], row["bgc"]["B"][1],
               row["bgc"]["B1"][0], row["bgc"]["B1"][1]))

# ---------- HTML report ----------
def pct(x, nd=1):
    return f"{x*100:.{nd}f}%"

def fmt(n):
    return f"{n:,}"

def bar_w(v, mx):
    return int(min(v / mx, 1.0) * 100)

CLR = {"A": "#c94f4f", "B": "#e69b3c", "B1": "#2e9e5b", "B2": "#8a6fbf"}

def svg_line_chart(series, tmin=0.25, tmax=0.70, ymax=None, ylog=False, title="", ylab="", w=760, h=300):
    """series: [(name, color, [(t, val)])]"""
    L, R, T, Bm = 60, 16, 30, 44
    pw, ph = w - L - R, h - T - Bm
    mx = ymax or max(v for _, _, pts in series for _, v in pts) or 1
    def X(t): return L + (t - tmin) / (tmax - tmin) * pw
    if ylog:
        import math
        lmin, lmax = math.log10(max(1e-6, 1)), math.log10(mx)
        def Y(v):
            v = max(v, 1.0)
            return T + (1 - (math.log10(v) - lmin) / (lmax - lmin)) * ph
        yticks = [(10 ** i, f"10^{i}") for i in range(int(lmin), int(lmax) + 1)]
    else:
        def Y(v): return T + (1 - v / mx) * ph
        step = mx / 5
        yticks = [(step * i, f"{step*i:.1f}" if step < 1 else f"{step*i:.0f}") for i in range(6)]
    s = [f'<svg width="{w}" height="{h}" style="background:#fff;border:1px solid #e3e8ef;border-radius:8px">',
         f'<text x="{w/2}" y="18" text-anchor="middle" font-size="13" font-weight="600" fill="#2c3e50">{html.escape(title)}</text>']
    for v, lbl in yticks:
        y = Y(v)
        s.append(f'<line x1="{L}" y1="{y:.1f}" x2="{w-R}" y2="{y:.1f}" stroke="#eef2f7"/>')
        s.append(f'<text x="{L-6}" y="{y+4:.1f}" text-anchor="end" font-size="10" fill="#7b8794">{lbl}</text>')
    for i in range(10):
        t = tmin + (tmax - tmin) * i / 9
        x = X(t)
        s.append(f'<line x1="{x:.1f}" y1="{T}" x2="{x:.1f}" y2="{T+ph}" stroke="#f5f7fa"/>')
        if i % 2 == 0:
            s.append(f'<text x="{x:.1f}" y="{T+ph+16}" text-anchor="middle" font-size="10" fill="#7b8794">{t:.2f}</text>')
    s.append(f'<text x="{L-40}" y="{T+ph/2}" font-size="11" fill="#7b8794" transform="rotate(-90 {L-40} {T+ph/2})" text-anchor="middle">{html.escape(ylab)}</text>')
    s.append(f'<text x="{(L+w-R)/2}" y="{h-8}" text-anchor="middle" font-size="11" fill="#7b8794">Threshold t</text>')
    for name, color, pts in series:
        d = " ".join(f"{X(t):.1f},{Y(v):.1f}" for t, v in pts)
        s.append(f'<polyline points="{d}" fill="none" stroke="{color}" stroke-width="2"/>')
        for t, v in pts:
            s.append(f'<circle cx="{X(t):.1f}" cy="{Y(v):.1f}" r="2.4" fill="{color}"/>')
    lx = L
    for name, color, _ in series:
        s.append(f'<rect x="{lx}" y="{h-30}" width="12" height="4" fill="{color}"/>')
        s.append(f'<text x="{lx+16}" y="{h-24}" font-size="11" fill="#2c3e50">{html.escape(name)}</text>')
        lx += 16 + len(name) * 13 + 18
    s.append("</svg>")
    return "".join(s)

parts = ["""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>stage1 coarse-screening threshold rescue analysis</title><style>
body{font-family:"Segoe UI",system-ui,sans-serif;margin:24px;background:#f7f9fc;color:#2c3e50}
h1{font-size:22px}h2{font-size:17px;margin-top:28px;border-left:4px solid #3b7dd8;padding-left:8px}
.cards{display:flex;flex-wrap:wrap;gap:12px;margin:14px 0}
.card{background:#fff;border:1px solid #e3e8ef;border-radius:8px;padding:10px 16px;min-width:150px;box-shadow:0 1px 3px rgba(0,0,0,.04)}
.card .num{font-size:22px;font-weight:700;color:#3b7dd8}.card .num.g{color:#2e9e5b}.card .num.r{color:#c94f4f}.card .num.o{color:#e69b3c}
.card .lbl{font-size:12px;color:#7b8794;margin-top:2px}
table{border-collapse:collapse;width:100%;background:#fff;font-size:13px;margin:8px 0}
th{background:#eef2f7;text-align:left;padding:6px 8px;border:1px solid #dde4ec}
td{padding:5px 8px;border:1px solid #edf1f6;vertical-align:top}
.badge{display:inline-block;padding:1px 7px;border-radius:9px;font-size:11px;color:#fff;margin:1px 2px}
.badge.ok{background:#2e9e5b}.badge.part{background:#e69b3c}.badge.no{background:#c94f4f}
.note{color:#8a93a0;font-size:12px}
.tier{font-size:12px}.id{font-family:Consolas,monospace;font-size:12px}
tr.rec td{background:#f0faf4}
.concl{background:#fff;border-left:4px solid #c94f4f;border-radius:6px;padding:12px 16px;margin:12px 0;font-size:14px}
.concl.rec{border-left-color:#2e9e5b}
</style></head><body>"""]
parts.append("<h1>stage1 coarse-screening threshold rescue analysis (can missed BGC sequences be rescued by score thresholds)</h1>")
parts.append(f"""<p class="note">Background: the current stage1 selection rule = <b>biosynthetic call with prob_biosynthetic≥0.70</b> or <b>other call with prob_other≥0.70</b>
(reproduced one by one with predicted_bgc_genes.fasta from 16 assemblies, zero differences in the selection set). The unselected pool = all genes with pb&lt;0.7 and po&lt;0.7.
Rule under test: <b>for unselected genes, excluding prob_non_bgc, compare pb vs po, take the higher one and rescue it if &gt; threshold t</b> (rule A, the user's original rule).
Control variants: B=only genes with prediction∈{{biosynthetic,other}}; B1=only biosynthetic calls (using pb); B2=only other calls (using po).<br>
Gold-standard definition: the coordinate mapping of the v2 report is counted on deduplicated physical genes (of the 286 mapped genes, 176 are currently detected and 106 are missed;
the v2 report counted 297/185 including duplicate mappings, the difference comes from 7 BGCs where several MIBiG proteins map to the same assembly gene).
Precision reference: the current stage1 selection set of {fmt(tot_sel)} genes contains {n_detected_total} gold-standard genes, precision {pct(cur_prec, 2)}.</p>""")

parts.append("<div class=\"cards\">" +
             f'<div class="card"><div class="num r">106</div><div class="lbl">missed gold-standard genes (65 non-bgc / 24 biosynthetic / 17 other calls)</div></div>' +
             f'<div class="card"><div class="num r">0.09%</div><div class="lbl">precision at the best F1 of rule A (t=0.69, only 2 rescued)</div></div>' +
             f'<div class="card"><div class="num o">312:1</div><div class="lbl">B1@0.55 marginal FP:rescued ratio (current pool 354:1)</div></div>' +
             f'<div class="card"><div class="num g">+17</div><div class="lbl">gold-standard genes rescuable by B1@0.55 (of 106)</div></div>' +
             f'<div class="card"><div class="num g">{rec_any} (revived from zero detection {rec_save})</div><div class="lbl">affected BGCs ({n_bgc_with_missed} BGCs with missed genes in total)</div></div>' +
             f'<div class="card"><div class="num">{pct(n_detected_total/n_gold_with_result)} → {pct(s1_rec_new/n_gold_with_result)}</div><div class="lbl">stage1 detection rate (after B1@0.55)</div></div>' +
             f'<div class="card"><div class="num o">+{fmt(resc_bg_opt)}</div><div class="lbl">extra background genes entering stage2 (+{pct(resc_bg_opt/tot_sel)} pool inflation)</div></div></div>')

parts.append(f"""<div class="concl"><b>Conclusion: the user's original rule (rule A) is not viable.</b>
The scores of missed genes overlap almost completely with those of background genes — 65/106 missed genes are called non-bgc by the model (their pb/po lie deep inside the background distribution),
and in plant genomes the other-class probabilities are densely distributed in the 0.3~0.7 range (the background pool has about {fmt(bg_n)} unselected genes).
Any threshold that rescues a meaningful number of gold-standard genes will simultaneously drag in tens of thousands of background genes:
rescuing 77/106 requires t≤0.25 (+335k FP, 5.4-fold pool inflation); rescuing 34 requires t=0.50 (+72k FP).<br>
<b>The only cost-effective window is rule B1 (rescuing only genes called biosynthetic):</b>at t≈0.55 the marginal precision of 0.32% is slightly higher than the 0.28% of the existing selection pool,
i.e. "the quality of the added part is comparable to that of the existing pool" — equivalent to lowering the biosynthetic cut-off from 0.70 to 0.55 while leaving the other classes untouched.
Benefit: +17 gold-standard genes, {rec_any} BGCs affected ({rec_save} going from zero detection to detected), stage1 detection rate 61.5%→67.5%;
Cost: the gene pool entering stage2 grows by +8.5% (+5,309). Whether it is worth it depends on the noise tolerance of stage2/3; it is an "optional mild gain" rather than a key improvement.
<br><span class="note">Ceiling note: even at any cost (t→0.25), threshold rules can reach at most 77/106 missed genes;
the remaining 29 (mostly non-bgc calls with pb&lt;0.25) are indistinguishable from background in score space and cannot be rescued by thresholds; they require model improvement or a secondary homology-based screen.</span></div>""")

# threshold sweep table
parts.append("<h2>Threshold sweep (four rules compared)</h2>")
parts.append('<table><tr><th rowspan="2">Threshold t</th><th colspan="3">Rule A (original user rule: max(pb,po)&gt;t)</th><th colspan="3">Rule B (bio/other calls only)</th><th colspan="3">Rule B1 (biosynthetic calls only)</th><th colspan="3">Rule B2 (other calls only)</th><th colspan="2">BGC-level rescue (≥1 gene)</th></tr>')
parts.append('<tr><th>rescued gold</th><th>background FP</th><th>marginal precision</th><th>rescued gold</th><th>background FP</th><th>marginal precision</th><th>rescued gold</th><th>background FP</th><th>marginal precision</th><th>rescued gold</th><th>background FP</th><th>marginal precision</th><th>A</th><th>B1</th></tr>')
for row in sweep:
    if abs(row["t"] * 1000) % 25 != 0:
        continue
    cells = []
    for v in ("A", "B", "B1", "B2"):
        d = row[v]
        pr = f"{d['prec']*100:.2f}%" if d["rescued"] else "—"
        hl = ' style="background:#f0faf4"' if v == "B1" and abs(row["t"] - 0.55) < 1e-9 else ""
        cells.append(f'<td{hl}>{d["gold"]}</td><td{hl}>{fmt(d["bg"])}</td><td{hl}>{pr}</td>')
    ba, bb1 = row["bgc"]["A"], row["bgc"]["B1"]
    parts.append(f'<tr><td><b>{row["t"]:.3f}</b></td>{"".join(cells)}<td>{ba[0]}+{ba[1]}</td><td>{bb1[0]}+{bb1[1]}</td></tr>')
parts.append("</table>")
parts.append('<p class="note">"rescued gold" = number of rescued gold-standard genes (106 missed in total); "background FP" = number of non-gold-standard genes rescued at the same time; '
             '"marginal precision" = rescued gold/(rescued gold+background FP). BGC columns are formatted as "gain+revived from zero detection". Green row = recommended operating point B1@0.55.</p>')

# curves
parts.append("<h2>Curves</h2>")
parts.append('<div style="display:flex;gap:16px;flex-wrap:wrap">')
parts.append(svg_line_chart([("Rule A", CLR["A"], [(r["t"], r["A"]["gold"]) for r in sweep]),
                             ("Rule B", CLR["B"], [(r["t"], r["B"]["gold"]) for r in sweep]),
                             ("Rule B1", CLR["B1"], [(r["t"], r["B1"]["gold"]) for r in sweep]),
                             ("Rule B2", CLR["B2"], [(r["t"], r["B2"]["gold"]) for r in sweep])],
                             title="Gold-standard genes rescued at each threshold (106 missed in total)", ylab="rescued gold count"))
parts.append(svg_line_chart([("Rule A", CLR["A"], [(r["t"], r["A"]["bg"]) for r in sweep]),
                             ("Rule B", CLR["B"], [(r["t"], r["B"]["bg"]) for r in sweep]),
                             ("Rule B1", CLR["B1"], [(r["t"], r["B1"]["bg"]) for r in sweep])],
                             title="Background genes dragged in at each threshold (log axis)", ylab="background FP count", ylog=True))
parts.append("</div>")

# histogram
parts.append("<h2>Score distribution: missed genes vs background pool (overlap means unrescuable)</h2>")
parts.append('<p class="note">x-axis = max(pb,po) (the comparison score of rules A/B); y-axis = percentage of the respective pool. '
             'The distribution peak of the missed gold-standard genes (n=106) almost coincides with that of the background pool (n=' + fmt(bg_n) + '), and the 0.25~0.55 range in particular is completely swamped by background — '
             'this is the fundamental reason why no threshold can achieve both precision and rescue rate. The 24 missed genes called biosynthetic (the part reachable by B1) show a small peak at 0.4~0.7.</p>')
bins = list(range(14))
W, H = 760, 300
L, R, T, Bm = 60, 16, 30, 44
pw, ph = W - L - R, H - T - Bm
mxp = 30.0
bw = pw / 14 / 2 - 2
svg = [f'<svg width="{W}" height="{H}" style="background:#fff;border:1px solid #e3e8ef;border-radius:8px">',
       f'<text x="{W/2}" y="18" text-anchor="middle" font-size="13" font-weight="600" fill="#2c3e50">max(pb,po) distribution (bin width 0.05, % of each pool)</text>']
for i in range(0, 6):
    v = mxp * i / 5
    y = T + (1 - v / mxp) * ph
    svg.append(f'<line x1="{L}" y1="{y:.1f}" x2="{W-R}" y2="{y:.1f}" stroke="#eef2f7"/>')
    svg.append(f'<text x="{L-6}" y="{y+4:.1f}" text-anchor="end" font-size="10" fill="#7b8794">{v:.0f}%</text>')
for b in bins:
    x0 = L + b * pw / 14
    gg = hist_gold.get(b, 0) / max(1, len(gold_missed_ws)) * 100
    bb = hist_bg.get(b, 0) / bg_n * 100
    h1 = gg / mxp * ph
    h2 = bb / mxp * ph
    svg.append(f'<rect x="{x0+3:.1f}" y="{T+ph-h1:.1f}" width="{bw:.1f}" height="{h1:.1f}" fill="#c94f4f" opacity="0.85"/>')
    svg.append(f'<rect x="{x0+6+bw:.1f}" y="{T+ph-h2:.1f}" width="{bw:.1f}" height="{h2:.1f}" fill="#b3c2d6"/>')
    lbl = f"{b*0.05:.2f}"
    svg.append(f'<text x="{x0+pw/28:.1f}" y="{T+ph+16}" text-anchor="middle" font-size="9" fill="#7b8794">{lbl}</text>')
svg.append(f'<text x="{(L+W-R)/2}" y="{H-8}" text-anchor="middle" font-size="11" fill="#7b8794">max(pb,po) bin lower bound</text>')
svg.append(f'<rect x="{L}" y="{H-28}" width="12" height="4" fill="#c94f4f"/><text x="{L+16}" y="{H-22}" font-size="11" fill="#2c3e50">missed gold-standard genes (n=106)</text>')
svg.append(f'<rect x="{L+220}" y="{H-28}" width="12" height="4" fill="#b3c2d6"/><text x="{L+236}" y="{H-22}" font-size="11" fill="#2c3e50">background unselected pool (n={fmt(bg_n)})</text>')
svg.append("</svg>")
parts.append("".join(svg))

# recommended option details
parts.append(f"<h2>Recommended operating point B1@0.55 details (if adopted)</h2>")
parts.append('<h3 style="font-size:14px">Per-assembly FP burden</h3>')
parts.append('<table><tr><th>Species</th><th>Assembly</th><th>Proteome size</th><th>Current stage1 selection</th><th>Unselected pool</th><th>Rescued gold</th><th>New background FP</th><th>Pool inflation</th></tr>')
for x in fp_per_asm:
    parts.append(f'<tr><td>{html.escape(x["sp"])}</td><td class="id">{x["asm"]}</td>'
                 f'<td class="num">{fmt(x["n_prot"])}</td><td class="num">{fmt(x["sel"])}</td>'
                 f'<td class="num">{fmt(x["pool"])}</td><td class="num">{x["resc_gold"] or "—"}</td>'
                 f'<td class="num">{fmt(x["resc_bg"])}</td><td class="num">{pct(x["resc_bg"]/x["sel"])}</td></tr>')
parts.append(f'<tr><td><b>Total</b></td><td>16 assemblies</td><td class="num">{fmt(sum(x["n_prot"] for x in fp_per_asm))}</td>'
             f'<td class="num">{fmt(tot_sel)}</td><td class="num">{fmt(bg_n)}</td>'
             f'<td class="num"><b>{resc_gold_opt}</b></td><td class="num"><b>{fmt(resc_bg_opt)}</b></td>'
             f'<td class="num"><b>{pct(resc_bg_opt/tot_sel)}</b></td></tr>')
parts.append("</table>")

resc_list = [m for m in missed_detail if m["resc_B1_055"]]
gold2rec = {}
for r in bgc_recs:
    for g in r["golds"]:
        gold2rec.setdefault((r["asm"], g), (r["bgc"], r["species"]))
parts.append(f'<h3 style="font-size:14px">{len(resc_list)} gold-standard genes rescued by B1@0.55</h3>')
parts.append('<table><tr><th>BGC</th><th>Species</th><th>Assembly</th><th>Gene (assembly namespace)</th><th>Predicted class</th><th>prob_biosynthetic</th><th>prob_other</th></tr>')
for m in resc_list:
    bgc_id, sp = gold2rec.get((m["asm"], m["gold"]), ("?", "?"))
    parts.append(f'<tr class="rec"><td class="id">{bgc_id}</td><td>{html.escape(sp)}</td><td class="id">{m["asm"]}</td>'
                 f'<td class="id">{m["gold"]}</td><td>{m["pred"]}</td>'
                 f'<td class="num">{m["pb"]:.4f}</td><td class="num">{m["po"]:.4f}</td></tr>')
parts.append("</table>")

# full view of missed genes
parts.append(f"<h2>All missed gold-standard genes ({len(missed_detail)}, sorted by max(pb,po) descending)</h2>")
parts.append('<table><tr><th>BGC</th><th>Species</th><th>Assembly</th><th>Gene</th><th>Predicted class</th><th>prob_biosynthetic</th><th>prob_other</th><th>max(pb,po)</th><th>Rescued by B1@0.55</th><th>Rescued by rule A@0.50</th></tr>')
for m in missed_detail:
    bgc_id, sp = gold2rec.get((m["asm"], m["gold"]), ("?", "?"))
    b1 = '<span class="badge ok">Yes</span>' if m["resc_B1_055"] else '<span class="badge no">No</span>'
    a5 = '<span class="badge ok">Yes</span>' if m["resc_A_050"] else '<span class="badge no">No</span>'
    parts.append(f'<tr><td class="id">{bgc_id}</td><td>{html.escape(sp)}</td><td class="id">{m["asm"]}</td>'
                 f'<td class="id">{m["gold"]}</td><td>{m["pred"]}</td>'
                 f'<td class="num">{m["pb"]:.4f}</td><td class="num">{m["po"]:.4f}</td><td class="num"><b>{m["ws"]:.4f}</b></td>'
                 f'<td>{b1}</td><td>{a5}</td></tr>')
parts.append("</table>")

parts.append(f"""<h2>Recommendations</h2>
<table><tr><th>Option</th><th>Benefit</th><th>Cost</th><th>Assessment</th></tr>
<tr><td><b>Keep the status quo (0.70 cut-off)</b></td><td>—</td><td>—</td><td>Baseline</td></tr>
<tr class="rec"><td><b>B1@0.55: lower the biosynthetic call cut-off to 0.55</b></td><td>+17 gold genes / {rec_any} BGCs affected ({rec_save} revived from zero detection) / stage1 detection rate 61.5%→67.5%</td>
<td>+5,309 FP (pool +8.5%), marginal precision 0.32% ≈ existing pool 0.28%</td><td><b>the only mild gain worth considering</b>; recommend measuring clustering quality and runtime on stage2 after pool inflation before deciding</td></tr>
<tr><td>Rule A (user's original rule, including genes called non-bgc)</td><td>rescues a few more genes than B1 at the same threshold</td><td>background FP increases 5~60-fold (other probabilities are extremely noisy in plants)</td><td>not viable, precision diluted to 0.02~0.1%</td></tr>
<tr><td>Rule B2 (other calls only)</td><td>at most 17 gold</td><td>40k~68k FP</td><td>completely unviable</td></tr>
<tr><td>Lower threshold (&lt;0.5)</td><td>rescue ceiling 77/106</td><td>70k~330k FP</td><td>not viable; the remaining missed genes are indistinguishable from background in score space</td></tr></table>
<p class="note">For the part that thresholds cannot rescue (especially the 65 missed genes called non-bgc), more effective directions are: (1) run a secondary BLAST/DIAMOND homology screen of the whole proteome against known BGC proteins and add the low-score genes with homology hits into the stage1 output (this project already has a MIBiG reference library and a DIAMOND environment); (2) improve the training samples of the stage1 model on plant data (missed genes can be added as hard negatives/positives in iteration).</p>""")

parts.append("</body></html>")
with open(OUT, "w", encoding="utf-8") as fh:
    fh.write("\n".join(parts))
print("\nHTML:", OUT)
