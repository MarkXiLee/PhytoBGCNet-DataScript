# -*- coding: utf-8 -*-
"""
Compare the performance of the "in-house end-to-end deep-learning BGC prediction pipeline" and
"PlantiSMash v2" on 35 plant BGCs from MIBiG, and generate an HTML comparison report.

Data sources:
  1) prediction_test_report.html          —— test performance of the in-house DL pipeline
  2) plantismash_v2_detection_results(1).csv —— PlantiSMash v2 detection/product details
  3) plantismash-bgc-analysis.html        —— PlantiSMash v2 summary analysis
Output:
  dl_vs_plantismash_comparison_report.html
"""
import os
from collections import OrderedDict, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "dl_vs_plantismash_comparison_report.html")

# ---------------------------------------------------------------------------
# Per-BGC aligned data
# ps_avail : species available in PlantiSMash precalc v2 (False if unavailable)
# ps_det   : detected by KnownClusterBlast
# ps_sim   : Best_Similarity_Percent (None means not detected)
# ps_pred  : PlantiSMash subgroup product prediction ("-" means no prediction)
# ps_match : Match / No prediction / No match / Not detected / Cross-species / N/A
# dl_eval  : evaluable by the in-house pipeline (matching assembly proteome + full-pipeline analysis result)
# dl_hit / dl_map : mappable genes covered by the final cluster / total mappable genes
# dl_cov   : gene coverage = hit/map
# dl_best  : best single-cluster coverage
# dl_s1    : (stage1 protein-level coarse-screen detections, denominator = number of mappable genes)
# dl_prod / dl_ok : product type of the main predicted cluster / whether it agrees with the MIBiG class
# ---------------------------------------------------------------------------
B = [
    # id, species, short, compound, class, n, tier,
    # ps_avail, ps_det, ps_sim, ps_ctype, ps_pred, ps_match,
    # dl_eval, dl_hit, dl_map, dl_best, dl_s1a, dl_s1b, dl_prod, dl_ok, dl_conf
    ("BGC0000669", "Arabidopsis thaliana", "A. thaliana", "marneral", "Terpene", 4, "Remote homolog",
     True, True, 75, "Terpene-Lignan", "triterpene", "Match",
     True, 3, 3, 100.0, 2, 3, "terpene", True, 0.75),
    ("BGC0000670", "Arabidopsis thaliana", "A. thaliana", "thalianol; thaliandiol", "Terpene", 6, "Remote homolog",
     True, True, 100, "Terpene", "triterpene", "Match",
     True, 6, 6, 100.0, 4, 6, "terpene", True, 0.73),
    ("BGC0000671", "Oryza sativa Japonica Group", "O. sativa", "momilactone", "Terpene", 7, "Near-duplicate",
     True, True, 85, "Terpene", "-", "No prediction",
     True, 0, 7, 0.0, 4, 7, "-", None, None),
    ("BGC0000672", "Oryza sativa Japonica Group", "O. sativa", "phytocassane; oryzalides", "Terpene", 11, "Near-duplicate",
     True, True, 90, "Terpene", "-", "No prediction",
     True, 10, 10, 40.0, 6, 10, "terpene", True, 0.99),
    ("BGC0000798", "Sorghum bicolor", "S. bicolor", "dhurrin", "Saccharide", 5, "Remote homolog",
     True, True, 40, "Saccharide-Transporter_associated", "cyanogenic glucoside, monoterpenoid", "Match",
     True, 3, 3, 66.7, 3, 3, "saccharide", True, 0.97),
    ("BGC0000810", "Zea mays", "Z. mays", "benzoxazinone DIMBOA", "Alkaloid", 17, "Remote homolog",
     True, True, 64, "Saccharide", "cytokinin, small phenolic", "Match",
     True, 3, 12, 25.0, 9, 12, "saccharide", False, 0.98),
    ("BGC0001313", "Arabidopsis thaliana", "A. thaliana", "arabidiol-baruol", "Terpene", 30, "Remote homolog",
     True, True, 100, "Saccharide-Terpene", "triterpene-3", "Match",
     True, 27, 30, 90.0, 23, 30, "terpene", True, 0.73),
    ("BGC0001314", "Arabidopsis thaliana", "A. thaliana", "tirucalla", "Terpene", 19, "Remote homolog",
     True, True, 100, "Terpene", "triterpene-2", "Match",
     True, 14, 19, 73.7, 11, 19, "terpene", True, 0.72),
    ("BGC0001318", "Manihot esculenta", "M. esculenta", "linamarin; lotaustralin", "Other", 16, "Remote homolog",
     True, True, 68, "Saccharide", "cyanogenic glucoside-2, monoterpenoid-2", "Match",
     True, 0, 9, 0.0, 7, 9, "-", None, None),
    ("BGC0001321", "Solanum habrochaites", "S. habrochaites", "monoterpenes-diterpenes", "Terpene", 14, "Remote homolog",
     False, False, None, "N/A", "N/A", "N/A",
     False, 0, 0, 0.0, 0, 0, "-", None, None),
    ("BGC0001322", "Solanum lycopersicum", "S. lycopersicum", "lycosantalonol", "Terpene", 15, "Close homolog",
     True, True, 93, "Terpene", "-", "No prediction",
     True, 13, 15, 86.7, 10, 15, "terpene", True, 0.94),
    ("BGC0001324", "Solanum pimpinellifolium", "S. pimpinellifolium", "monoterpenes-diterpenes", "Terpene", 14, "Close homolog",
     False, False, 28, "Cross-species", "-", "Cross-species",
     True, 10, 11, 90.9, 7, 11, "terpene", True, 0.96),
    ("BGC0001756", "Arabidopsis thaliana", "A. thaliana", "retigeranin; arathanatriene", "Terpene", 7, "Close homolog",
     True, True, 100, "Sesterterpene", "-", "No prediction",
     True, 7, 7, 100.0, 6, 7, "terpene", True, 0.99),
    ("BGC0001799", "Papaver somniferum", "P. somniferum", "thebaine", "Alkaloid", 12, "Novel/low similarity",
     True, False, None, "Not detected", "Not detected", "Not detected",
     True, 2, 5, 40.0, 5, 5, "alkaloid", True, 0.89),
    ("BGC0001997", "Nicotiana tabacum", "N. tabacum", "capsidiol", "Terpene", 14, "Novel/low similarity",
     False, False, None, "N/A", "N/A", "N/A",
     False, 0, 0, 0.0, 0, 0, "-", None, None),
    ("BGC0002390", "Zea mays", "Z. mays", "zealexin A1", "Terpene", 19, "Close homolog",
     True, False, 10, "Cross-species", "-", "Cross-species",
     True, 0, 19, 0.0, 5, 19, "-", None, None),
    ("BGC0002391", "Zea mays", "Z. mays", "zealexin B2; zealexin C2", "Terpene", 2, "Close homolog",
     True, False, None, "Not detected", "Not detected", "Not detected",
     True, 2, 2, 100.0, 2, 2, "alkaloid", False, 0.57),
    ("BGC0002392", "Oryza sativa Japonica Group", "O. sativa", "5,10-diketo-casbene", "Terpene", 16, "Novel/low similarity",
     True, True, 18, "Terpene", "-", "No prediction",
     True, 2, 16, 12.5, 8, 16, "terpene", True, 0.99),
    ("BGC0002393", "Ricinus communis", "R. communis", "casbene series", "Terpene", 17, "Remote homolog",
     True, True, 82, "Terpene", "-", "No prediction",
     True, 15, 17, 88.2, 15, 17, "terpene", True, 0.99),
    ("BGC0002394", "Taxus chinensis", "T. chinensis", "taxa-4(5),11(12)-diene series", "Terpene", 6, "Novel/low similarity",
     True, True, 100, "Terpene", "-", "No prediction",
     True, 4, 6, 66.7, 5, 6, "terpene", True, 0.78),
    ("BGC0002395", "Hordeum vulgare subsp. vulgare", "H. vulgare", "hordediene; hordetriene", "Terpene", 14, "Remote homolog",
     True, True, 100, "Transporter-Polyketide-Saccharide-Terpene", "*monoterpenoid-2, cyanogenic glucoside-2", "No match",
     True, 4, 14, 21.4, 10, 14, "terpene", True, 0.90),
    ("BGC0002397", "Arabidopsis thaliana", "A. thaliana", "astallatene", "Terpene", 2, "Remote homolog",
     True, True, 100, "Sesterterpene", "-", "No prediction",
     True, 2, 2, 100.0, 2, 2, "terpene", True, 0.98),
    ("BGC0002398", "Arabidopsis thaliana", "A. thaliana", "ent-quiannuatene", "Terpene", 3, "Remote homolog",
     True, False, None, "Not detected", "Not detected", "Not detected",
     True, 3, 3, 100.0, 3, 3, "terpene", True, 0.99),
    ("BGC0002400", "Brassica oleracea var. oleracea", "B. oleracea", "boleracene", "Terpene", 3, "Remote homolog",
     True, True, 100, "Terpene-Sesterterpene", "-", "No prediction",
     True, 3, 3, 100.0, 2, 3, "terpene", True, 0.96),
    ("BGC0002401", "Arabidopsis thaliana", "A. thaliana", "euphol", "Terpene", 9, "Novel/low similarity",
     True, False, None, "Not detected", "Not detected", "Not detected",
     True, 0, 9, 0.0, 0, 9, "-", None, None),
    ("BGC0002402", "Spinacia oleracea", "S. oleracea", "yossosides", "Terpene", 5, "Remote homolog",
     True, True, 100, "Terpene-Fatty_acid", "beta-amyrin, triterpene", "Match",
     True, 3, 5, 60.0, 1, 5, "terpene", True, 0.75),
    ("BGC0002403", "Hordeum vulgare subsp. vulgare", "H. vulgare", "β-Diketones", "Polyketide", 4, "Remote homolog",
     True, True, 100, "Polyketide", "-", "No prediction",
     True, 2, 4, 50.0, 3, 4, "polyketide", True, 0.98),
    ("BGC0002404", "Solanum lycopersicum", "S. lycopersicum", "falcarindiol", "Other", 4, "Near-duplicate",
     True, True, 100, "Fatty_acid-Transporter_associated", "-", "No prediction",
     True, 4, 4, 100.0, 4, 4, "fatty_acid", False, 0.98),
    ("BGC0002405", "Solanum lycopersicum", "S. lycopersicum", "mid-chain acyl sugars", "Saccharide", 4, "Close homolog",
     True, True, 75, "Saccharide-Fatty_acid", "*saccharide, oleananes-3, flavonoid-2", "Match",
     True, 3, 4, 75.0, 3, 4, "fatty_acid", False, 0.51),
    ("BGC0002406", "Oryza sativa Japonica Group", "O. sativa", "hydroxycinnamoyltyramine", "Other", 20, "Remote homolog",
     True, True, 60, "Alkaloid-Phenolamide", "-", "No prediction",
     True, 0, 20, 0.0, 4, 20, "-", None, None),
    ("BGC0002622", "Oryza sativa Japonica Group", "O. sativa", "hydroxycinnamoylputrescine", "Other", 3, "Close homolog",
     True, True, 100, "Phenolamide", "-", "No prediction",
     True, 3, 3, 100.0, 3, 3, "fatty_acid", False, 0.53),
    ("BGC0002721", "Hordeum vulgare subsp. vulgare", "H. vulgare", "hydroxynitrile glucoside", "Saccharide", 4, "Remote homolog",
     True, True, 100, "Saccharide", "cyanogenic glucoside-2, monoterpenoid-2", "Match",
     True, 1, 4, 25.0, 4, 4, "saccharide", True, 0.95),
    ("BGC0002722", "Solanum tuberosum", "S. tuberosum", "α-chaconine; α-solanine", "Alkaloid;Terpene;Saccharide", 22, "Remote homolog",
     True, True, 90, "Saccharide-Terpene-Phenolamide-Alkaloid", "beta-amyrin, flavonoid, triterpene", "Match",
     True, 12, 22, 40.9, 10, 22, "alkaloid", True, 0.42),
    ("BGC0002723", "Jatropha curcas", "J. curcas", "casbene", "Terpene", 2, "Novel/low similarity",
     True, False, None, "Not detected", "Not detected", "Not detected",
     True, 2, 2, 100.0, 2, 2, "terpene", True, 1.00),
    ("BGC0002724", "Jatropha curcas", "J. curcas", "casbene", "Terpene", 4, "Novel/low similarity",
     True, False, None, "Not detected", "Not detected", "Not detected",
     True, 4, 4, 100.0, 4, 4, "terpene", True, 0.97),
]

KEYS = ["id", "species", "short", "compound", "cls", "n", "tier",
        "ps_avail", "ps_det", "ps_sim", "ps_ctype", "ps_pred", "ps_match",
        "dl_eval", "dl_hit", "dl_map", "dl_best", "dl_s1a", "dl_s1b",
        "dl_prod", "dl_ok", "dl_conf"]
BGCS = [dict(zip(KEYS, r)) for r in B]

for b in BGCS:
    b["dl_det"] = bool(b["dl_eval"] and b["dl_hit"] > 0)
    b["dl_cov"] = round(100.0 * b["dl_hit"] / b["dl_map"], 1) if b["dl_map"] else 0.0
    b["comparable"] = bool(b["ps_avail"] and b["dl_eval"])
    if not b["comparable"]:
        b["quad"] = "Not evaluable"
    elif b["dl_det"] and b["ps_det"]:
        b["quad"] = "Both detected"
    elif b["dl_det"]:
        b["quad"] = "DL only"
    elif b["ps_det"]:
        b["quad"] = "PS only"
    else:
        b["quad"] = "Neither detected"

TOTAL = len(BGCS)
PS_EVAL = [b for b in BGCS if b["ps_avail"]]
DL_EVAL = [b for b in BGCS if b["dl_eval"]]
COMMON = [b for b in BGCS if b["comparable"]]
assert len(PS_EVAL) == 32 and len(DL_EVAL) == 33 and len(COMMON) == 32


def rate(k, n):
    return 0.0 if n == 0 else 100.0 * k / n


def fmt(v, d=1):
    return ("%." + str(d) + "f") % v


# --------------------------- Overall metrics ---------------------------------------
C = len(COMMON)
dl_c_det = sum(1 for b in COMMON if b["dl_det"])
ps_c_det = sum(1 for b in COMMON if b["ps_det"])
both = sum(1 for b in COMMON if b["quad"] == "Both detected")
only_dl = sum(1 for b in COMMON if b["quad"] == "DL only")
only_ps = sum(1 for b in COMMON if b["quad"] == "PS only")
neither = sum(1 for b in COMMON if b["quad"] == "Neither detected")
union = both + only_dl + only_ps

# All-35 basis
dl_all_det = sum(1 for b in BGCS if b["dl_det"])
ps_all_det = sum(1 for b in BGCS if b["ps_det"])

# Gene level (DL)
dl_map_genes = sum(b["dl_map"] for b in BGCS)
dl_hit_genes = sum(b["dl_hit"] for b in BGCS)
dl_gene_cov = rate(dl_hit_genes, dl_map_genes)
dl_s1a = sum(b["dl_s1a"] for b in BGCS)
dl_s1b = sum(b["dl_s1b"] for b in BGCS)

# Cluster recovery (DL, evaluable set)
rec50 = sum(1 for b in DL_EVAL if b["dl_cov"] >= 50)
rec80 = sum(1 for b in DL_EVAL if b["dl_cov"] >= 80)
rec100 = sum(1 for b in DL_EVAL if b["dl_cov"] >= 100 - 1e-9)

# Product prediction
dl_pred_n = sum(1 for b in COMMON if b["dl_det"])
dl_pred_ok = sum(1 for b in COMMON if b["dl_det"] and b["dl_ok"])
ps_pred_n = sum(1 for b in COMMON if b["ps_pred"] not in ("-", "N/A", "Not detected", ""))
ps_pred_ok = sum(1 for b in COMMON if b["ps_match"] == "Match")

# Subset of 22 Both detected
BOTH = [b for b in COMMON if b["quad"] == "Both detected"]
both_dl_ok = sum(1 for b in BOTH if b["dl_ok"])
both_ps_has = sum(1 for b in BOTH if b["ps_match"] in ("Match", "No match"))
both_ps_ok = sum(1 for b in BOTH if b["ps_match"] == "Match")

# --------------------------- Stratified statistics functions -----------------------------------
def layer(name_fn, order=None):
    buckets = OrderedDict()
    for b in COMMON:
        buckets.setdefault(name_fn(b), []).append(b)
    if order:
        return OrderedDict((k, buckets.get(k, [])) for k in order)
    return buckets


size_fn = lambda b: ("≤4 genes" if b["n"] <= 4 else ("5–9 genes" if b["n"] <= 9 else "≥10 genes"))
SIZE_ORDER = ["≤4 genes", "5–9 genes", "≥10 genes"]
cls_fn = lambda b: ("Terpene" if b["cls"] == "Terpene" else "Non-terpene (Alkaloid/Saccharide/Polyketide/Other)")
CLS_ORDER = ["Terpene", "Non-terpene (Alkaloid/Saccharide/Polyketide/Other)"]
tier_fn = lambda b: b["tier"]
TIER_ORDER = ["Near-duplicate", "Close homolog", "Remote homolog", "Novel/low similarity"]


def stat_rows(buckets, order):
    rows = []
    for k in order:
        g = buckets.get(k, [])
        if not g:
            rows.append((k, 0, "-", "-", 0, 0))
            continue
        d = sum(1 for x in g if x["dl_det"])
        p = sum(1 for x in g if x["ps_det"])
        rows.append((k, len(g), "%d/%d (%.1f%%)" % (d, len(g), rate(d, len(g))),
                     "%d/%d (%.1f%%)" % (p, len(g), rate(p, len(g))), d, p))
    return rows


def species_rows():
    sp = OrderedDict()
    for b in BGCS:
        sp.setdefault(b["species"], {"short": b["short"], "all": [], "dl": [], "ps": []})
        sp[b["species"]]["all"].append(b)
        sp[b["species"]]["dl"].append(b if b["dl_eval"] else None)
        sp[b["species"]]["ps"].append(b)
    out = []
    for name, v in sp.items():
        n = len(v["all"])
        de = [x for x in v["dl"] if x]
        dd = sum(1 for x in de if x["dl_det"])
        pe = [x for x in v["ps"] if x["ps_avail"]]
        pd = sum(1 for x in pe if x["ps_det"])
        out.append((name, v["short"], n,
                    "%d/%d" % (dd, len(de)) if de else "Not evaluable",
                    rate(dd, len(de)) if de else None,
                    "%d/%d" % (pd, len(pe)) if pe else "Not evaluable",
                    rate(pd, len(pe)) if pe else None))
    out.sort(key=lambda r: (-r[2], r[0]))
    return out


# --------------------------- HTML components --------------------------------------
def bar(p, color="#3b7dd8", w=84):
    p = max(0.0, min(100.0, p))
    return ('<div class="bw" style="width:%dpx"><div class="bf" style="width:%.1f%%;background:%s"></div>'
            '<span class="bt">%.1f%%</span></div>' % (w, p, color, p))


def dual_bar(pd, pp):
    return ('<div class="dual">'
            '<div class="dl-row"><span class="lg">DL</span>%s</div>'
            '<div class="dl-row"><span class="lg ps">PS</span>%s</div></div>'
            % (bar(pd, "#3b7dd8", 120), bar(pp, "#0f766e", 120)))


QUAD_CLS = {"Both detected": "q-both", "DL only": "q-dl", "PS only": "q-ps",
            "Neither detected": "q-none", "Not evaluable": "q-na"}
TIER_CLS = {"Near-duplicate": "t-dup", "Close homolog": "t-close", "Remote homolog": "t-remote", "Novel/low similarity": "t-novel"}


def tier_badge(t):
    return '<span class="badge %s">%s</span>' % (TIER_CLS.get(t, "t-novel"), t)


def quad_badge(q):
    return '<span class="badge %s">%s</span>' % (QUAD_CLS.get(q, "q-na"), q)


def yesno(v, ok="Correct", no="Incorrect"):
    if v is True:
        return '<span class="badge b-ok">%s</span>' % ok
    if v is False:
        return '<span class="badge b-no">%s</span>' % no
    return '<span class="badge b-na">—</span>'


CSS = """
:root{--bg:#F6F8FB;--card:#fff;--ink:#1B2230;--muted:#6B7280;--rule:#E3E8EF;
--dl:#3B7DD8;--ps:#0F766E;--ok:#2E9E5B;--warn:#D97706;--bad:#C94F4F;}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--ink);
font-family:"Segoe UI",system-ui,sans-serif;font-size:14.5px;line-height:1.7}
.wrap{max-width:1400px;margin:0 auto;padding:28px 22px 60px}
h1{font-size:26px;margin:0 0 6px}
h2{font-size:19px;margin:38px 0 12px;padding-left:11px;border-left:5px solid var(--dl)}
h3{font-size:15.5px;margin:24px 0 8px;color:#334}
p{margin:8px 0}
code,.mono{font-family:"JetBrains Mono",Consolas,monospace;font-size:12.5px}
.sub{color:var(--muted);font-size:13px}
.cover{border-bottom:1px solid var(--rule);padding-bottom:18px;margin-bottom:8px}
.cards{display:flex;flex-wrap:wrap;gap:12px;margin:14px 0}
.card{background:var(--card);border:1px solid var(--rule);border-radius:10px;padding:12px 18px;min-width:158px;
box-shadow:0 1px 3px rgba(16,24,40,.05)}
.card .num{font-size:24px;font-weight:700;font-family:"JetBrains Mono",Consolas,monospace}
.card .num.dl{color:var(--dl)}.card .num.ps{color:var(--ps)}.card .num.neu{color:#445}
.card .lbl{font-size:12px;color:var(--muted);margin-top:2px}
table{border-collapse:collapse;width:100%;background:#fff;font-size:12.8px}
.tw{overflow:auto;max-height:760px;border:1px solid var(--rule);border-radius:10px;margin:10px 0;background:#fff}
th{background:#EEF2F7;position:sticky;top:0;text-align:left;padding:7px 9px;border:1px solid #DDE4EC;white-space:nowrap;z-index:2}
td{padding:6px 9px;border:1px solid #EDF1F6;vertical-align:top}
tbody tr:hover{background:#F5F9FF}
.num{text-align:right;font-family:"JetBrains Mono",Consolas,monospace;white-space:nowrap}
.badge{display:inline-block;padding:1px 8px;border-radius:10px;font-size:11px;color:#fff;white-space:nowrap}
.b-ok{background:var(--ok)}.b-no{background:var(--bad)}.b-na{background:#9AA4B2}
.q-both{background:#2E9E5B}.q-dl{background:#3B7DD8}.q-ps{background:#D97706}.q-none{background:#C94F4F}.q-na{background:#8A93A0}
.t-dup{background:#2E9E5B}.t-close{background:#2F6FD6}.t-remote{background:#D08C22}.t-novel{background:#B05656}
.bw{display:inline-block;background:#E8ECF3;border-radius:3px;height:13px;position:relative;vertical-align:middle;min-width:60px}
.bf{height:13px;border-radius:3px}
.bt{position:absolute;left:100%;margin-left:6px;top:-3px;font-size:11px;color:#5B6B7C;font-family:Consolas,monospace}
.dual .dl-row{display:flex;align-items:center;gap:6px;margin:2px 0}
.dual .lg{font-size:11px;font-weight:700;color:var(--dl);width:20px}
.dual .lg.ps{color:var(--ps)}
.callout{background:#EEF4FB;border-left:4px solid var(--dl);padding:12px 15px;margin:14px 0;border-radius:0 8px 8px 0;font-size:13.5px}
.callout.ps{background:#ECFDF5;border-left-color:var(--ps)}
.callout.warn{background:#FFF7ED;border-left-color:var(--warn)}
.callout.key{background:#EFF6FF;border-left-color:#1D4ED8}
.legend{background:#fff;border:1px solid var(--rule);border-radius:10px;padding:11px 15px;margin:12px 0;font-size:12.5px;color:#5B6B7C}
.legend .badge{margin:0 3px}
.note{color:#8A93A0;font-size:12.2px}
.grid2{display:grid;grid-template-columns:1fr 1fr;gap:18px}
@media(max-width:1000px){.grid2{grid-template-columns:1fr}}
.matrix td.c{text-align:center;font-weight:600;font-size:13px}
.m-both{background:#E7F6EC}.m-dl{background:#E6EFFB}.m-ps{background:#FDF1E3}.m-none{background:#FBE9E9}
footer{margin-top:44px;padding-top:16px;border-top:1px solid var(--rule);color:var(--muted);font-size:12.5px}
ol.src{padding-left:20px}ol.src li{margin:4px 0}
"""


def html_escape(s):
    return (str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))


def table(headers, rows, cls="", wrap=True):
    th = "".join("<th>%s</th>" % h for h in headers)
    body = "".join("<tr>%s</tr>" % "".join("<td>%s</td>" % c for c in r) for r in rows)
    t = '<table class="%s"><thead><tr>%s</tr></thead><tbody>%s</tbody></table>' % (cls, th, body)
    return '<div class="tw">%s</div>' % t if wrap else t


P = []
A = P.append

# --------------------------- Cover and overview -------------------------------------
A('<div class="cover"><h1>In-house deep-learning BGC prediction pipeline &nbsp;vs.&nbsp; PlantiSMash v2</h1>'
  '<div class="sub">Cluster-by-cluster comparison report based on <b>35 known plant BGCs</b> from the MIBiG database</div>'
  '<div class="sub">Data sources: '
  '<span class="mono">prediction_test_report.html</span> (in-house end-to-end DL pipeline) · '
  '<span class="mono">plantismash_v2_detection_results(1).csv</span> + '
  '<span class="mono">plantismash-bgc-analysis.html</span> (PlantiSMash v2 baseline)</div></div>')

A('<div class="callout key"><b>Purpose of the comparison:</b> the two methods are placed on the <b>exact same</b> gold standard (35 MIBiG plant BGCs) and '
  '<b>the aligned comparable evaluation set</b>, to quantify the differences between the "homology-search tool (PlantiSMash v2 KnownClusterBlast)" and the '
  '"in-house end-to-end deep-learning pipeline (Stage1 protein screening → Stage2 GNN edge-classification clustering → Stage3 product type)" '
  'across three dimensions: <b>detection ability</b>, <b>boundary quality</b> and <b>product prediction</b>, and to locate the failure modes and complementary space of each.</div>')

# --------------------------- 1 Evaluation set alignment -----------------------------------
A('<h2>1. Alignment of the evaluation-set definition</h2>')
A('<p>The evaluable ranges of the two methods are not identical, so comparing raw percentages directly would be misleading. '
  'After removing cases where each method "cannot produce a result" and taking the intersection, we obtain the <b>mutually comparable set</b>.</p>')
A(table(["Definition", "PlantiSMash v2", "In-house DL pipeline", "Note"],
        [["Total gold-standard BGCs", "35", "35", "Full set of MIBiG plant BGCs"],
         ["Species/data unavailable", "3 (<span class='mono'>BGC0001321</span> S. habrochaites, "
          "<span class='mono'>BGC0001324</span> S. pimpinellifolium, "
          "<span class='mono'>BGC0001997</span> N. tabacum)",
          "2 (<span class='mono'>BGC0001321</span> no proteome data, "
          "<span class='mono'>BGC0001997</span> no full-pipeline analysis result for this assembly)",
          "Not evaluable by each method due to missing genome/proteome"],
         ["Evaluable BGCs", "<b>32</b>", "<b>33</b>", "After removing the unavailable ones"],
         ["<b>Mutually comparable set</b>", "<b>32</b>", "<b>32</b>", "The <b>primary basis</b> of this report: BGCs on which both methods can give a conclusion"]],
        wrap=False))

A('<div class="callout"><b>Definition note:</b> '
  '<span class="mono">BGC0001324</span> (S. pimpinellifolium monoterpene-diterpene) is evaluable on the DL side and fully recovered (10/11 genes, 90.9%), '
  'but PlantiSMash has no genome for this species and only hits 28% cross-species in <i>S. tuberosum</i> —— '
  'this report <b>excludes it from the primary basis</b>, but keeps it separately as a "DL-only evaluable" case. '
  'The other two species-missing BGCs are not evaluable by either method and are removed from all statistics.</div>')

# --------------------------- 2 Core metrics -------------------------------------
A('<h2>2. Core metrics comparison</h2>')
A('<div class="cards">')
A('<div class="card"><div class="num dl">%d/%d</div><div class="lbl">DL-detected BGCs (comparable set %.1f%%)</div></div>' % (dl_c_det, C, rate(dl_c_det, C)))
A('<div class="card"><div class="num ps">%d/%d</div><div class="lbl">PlantiSMash-detected BGCs (%.1f%%)</div></div>' % (ps_c_det, C, rate(ps_c_det, C)))
A('<div class="card"><div class="num neu">%d/%d</div><div class="lbl">Detected by both (%.1f%%)</div></div>' % (both, C, rate(both, C)))
A('<div class="card"><div class="num dl">%d</div><div class="lbl">DL only (complementary gain)</div></div>' % only_dl)
A('<div class="card"><div class="num ps">%d</div><div class="lbl">PlantiSMash only</div></div>' % only_ps)
A('<div class="card"><div class="num neu">%d/%d</div><div class="lbl">Union coverage (%.1f%%)</div></div>' % (union, C, rate(union, C)))
A('<div class="card"><div class="num dl">%.1f%%</div><div class="lbl">DL gene coverage (%d/%d mappable genes)</div></div>' % (dl_gene_cov, dl_hit_genes, dl_map_genes))
A('<div class="card"><div class="num neu">%d/%d</div><div class="lbl">Missed by both (%.1f%%)</div></div>' % (neither, C, rate(neither, C)))
A('</div>')

A('<div class="legend"><b>Legend:</b>'
  '<span class="badge q-both">Both detected</span>'
  '<span class="badge q-dl">DL only</span>'
  '<span class="badge q-ps">PS only</span>'
  '<span class="badge q-none">Neither detected</span>'
  '<span class="badge q-na">Not evaluable</span>'
  '&nbsp;|&nbsp; Homology tier (three CD-HIT 90/70/50 levels against the training set):'
  '<span class="badge t-dup">Near-duplicate</span><span class="badge t-close">Close homolog</span>'
  '<span class="badge t-remote">Remote homolog</span><span class="badge t-novel">Novel/low similarity</span></div>')

# Four-quadrant matrix
A('<h3>2.1 Detection four-quadrant matrix (comparable set n=%d)</h3>' % C)
A('<div class="tw"><table class="matrix" style="min-width:0"><thead><tr>'
  '<th style="position:static">&nbsp;&nbsp;</th><th style="position:static">PlantiSMash detected</th>'
  '<th style="position:static">PlantiSMash not detected</th><th style="position:static">Total</th></tr></thead><tbody>'
  '<tr><th style="position:static;background:#EEF2F7">DL detected</th>'
  '<td class="c m-both">%d&nbsp;&nbsp;<span class="note">%.1f%%</span></td>'
  '<td class="c m-dl">%d&nbsp;&nbsp;<span class="note">%.1f%%</span></td>'
  '<td class="c"><b>%d</b>&nbsp;&nbsp;<span class="note">%.1f%%</span></td></tr>'
  '<tr><th style="position:static;background:#EEF2F7">DL not detected</th>'
  '<td class="c m-ps">%d&nbsp;&nbsp;<span class="note">%.1f%%</span></td>'
  '<td class="c m-none">%d&nbsp;&nbsp;<span class="note">%.1f%%</span></td>'
  '<td class="c"><b>%d</b>&nbsp;&nbsp;<span class="note">%.1f%%</span></td></tr>'
  '<tr><th style="position:static;background:#EEF2F7">Total</th>'
  '<td class="c"><b>%d</b>&nbsp;&nbsp;<span class="note">%.1f%%</span></td>'
  '<td class="c"><b>%d</b>&nbsp;&nbsp;<span class="note">%.1f%%</span></td>'
  '<td class="c"><b>%d</b></td></tr>'
  '</tbody></table></div>'
  % (both, rate(both, C), only_dl, rate(only_dl, C), dl_c_det, rate(dl_c_det, C),
     only_ps, rate(only_ps, C), neither, rate(neither, C), C - dl_c_det, rate(C - dl_c_det, C),
     ps_c_det, rate(ps_c_det, C), C - ps_c_det, rate(C - ps_c_det, C), C))

A('<div class="callout"><b>Conclusion 1 (detection power):</b> on the fully aligned 32 BGCs, '
  'the in-house DL pipeline detects <b>%d (%.1f%%)</b>, while PlantiSMash v2 detects <b>%d (%.1f%%)</b>, '
  'so DL leads by <b>%.1f percentage points</b> (a net gain of %d BGCs). '
  'Note that the 71.4%%/78.1%% in the original PlantiSMash report are values on the same basis with 35/32 as the denominator, '
  'which convert to %.1f%% on the 32 comparable BGCs of this report and can be compared directly with the %.1f%% of DL.</div>'
  % (dl_c_det, rate(dl_c_det, C), ps_c_det, rate(ps_c_det, C),
     rate(dl_c_det, C) - rate(ps_c_det, C), dl_c_det - ps_c_det,
     rate(ps_c_det, C), rate(dl_c_det, C)))

A('<div class="callout ps"><b>Conclusion 2 (complementarity):</b> '
  'the two methods are <b>not redundant</b>. DL alone detects %d (%s), while PlantiSMash alone detects %d (%s). '
  'Their union covers <b>%d/%d = %.1f%%</b>, which is %.1f~%.1f percentage points higher than either method alone, '
  'showing that combining the two routes offers clear room for gain.</div>'
  % (only_dl, ", ".join("<span class='mono'>%s</span>" % b["id"] for b in COMMON if b["quad"] == "DL only"),
     only_ps, ", ".join("<span class='mono'>%s</span>" % b["id"] for b in COMMON if b["quad"] == "PS only"),
     union, C, rate(union, C), rate(union, C) - rate(dl_c_det, C), rate(union, C) - rate(ps_c_det, C)))

# --------------------------- 3 Stratified comparison -------------------------------------
A('<h2>3. Stratified comparison: where are the strengths and weaknesses</h2>')

A('<h3>3.1 By number of BGC genes (cluster size)</h3>')
rows = []
for k, n, d, p, dv, pv in stat_rows(layer(size_fn, SIZE_ORDER), SIZE_ORDER):
    g = layer(size_fn, SIZE_ORDER).get(k, [])
    dc = sum(x["dl_cov"] for x in g) / len(g) if g else 0
    rows.append([k, str(n), d, p,
                 '<span class="note">%s</span>' % (dual_bar(rate(dv, n), rate(pv, n)) if n else "—"),
                 "%.1f%%" % dc])
A(table(["BGC size", "BGC count", "DL detected", "PlantiSMash detected", "Detection rate comparison", "DL mean gene coverage"], rows))
A('<div class="callout warn"><b>Key finding —— small clusters are the watershed:</b> '
  'the detection rate of PlantiSMash on the very small BGCs with ≤4 genes is only <b>%.1f%%</b> (%d/%d), '
  'and its original report also notes that "4 of the 7 undetected BGCs have ≤4 genes, i.e. insufficient sensitivity"; '
  'the in-house DL pipeline reaches <b>%.1f%%</b> (%d/%d) on the same batch of small BGCs, with a mean gene coverage of %.1f%%, '
  'which is essentially "whole-cluster recovery". Conversely, on large clusters with ≥10 genes PlantiSMash (%.1f%%) is slightly better than DL (%.1f%%), '
  'suggesting that Stage2 clustering of DL still suffers from <b>boundary over-expansion/fragmentation</b> on large clusters.</div>'
  % (rate(sum(1 for x in COMMON if x["n"] <= 4 and x["ps_det"]), sum(1 for x in COMMON if x["n"] <= 4)),
     sum(1 for x in COMMON if x["n"] <= 4 and x["ps_det"]), sum(1 for x in COMMON if x["n"] <= 4),
     rate(sum(1 for x in COMMON if x["n"] <= 4 and x["dl_det"]), sum(1 for x in COMMON if x["n"] <= 4)),
     sum(1 for x in COMMON if x["n"] <= 4 and x["dl_det"]), sum(1 for x in COMMON if x["n"] <= 4),
     sum(x["dl_cov"] for x in COMMON if x["n"] <= 4) / sum(1 for x in COMMON if x["n"] <= 4),
     rate(sum(1 for x in COMMON if x["n"] >= 10 and x["ps_det"]), sum(1 for x in COMMON if x["n"] >= 10)),
     rate(sum(1 for x in COMMON if x["n"] >= 10 and x["dl_det"]), sum(1 for x in COMMON if x["n"] >= 10))))

A('<h3>3.2 By product class</h3>')
rows = []
for k, n, d, p, dv, pv in stat_rows(layer(cls_fn, CLS_ORDER), CLS_ORDER):
    rows.append([k, str(n), d, p, dual_bar(rate(dv, n), rate(pv, n))])
A(table(["MIBiG class", "BGC count", "DL detected", "PlantiSMash detected", "Detection rate comparison"], rows))
A('<p class="note">Terpenes are the main body of plant BGCs (%d/%d). The subgroup library of PlantiSMash covers terpenes only to a limited extent '
  '(original report: 8 of the 13 "no prediction" BGCs belong to Terpene/Sesterterpene); DL has a clear detection advantage on terpenes, '
  'but is slightly below PlantiSMash on non-terpenes (alkaloid/saccharide/polyketide/Other).</p>'
  % (sum(1 for x in COMMON if x["cls"] == "Terpene"), C))

A('<h3>3.3 By homology novelty (the most critical dimension)</h3>')
A('<p>Each BGC is graded by its "degree of novelty" relative to the training set using the three CD-HIT 90/70/50 levels: '
  '<span class="badge t-dup">Near-duplicate</span> (almost the same sequence exists in the training set) → '
  '<span class="badge t-close">Close homolog</span> → '
  '<span class="badge t-remote">Remote homolog</span> → '
  '<span class="badge t-novel">Novel/low similarity</span> (no hit even at the 50% level, equivalent to "outside the training set"). '
  'This dimension directly tests <b>generalization ability</b>.</p>')
rows = []
for k, n, d, p, dv, pv in stat_rows(layer(tier_fn, TIER_ORDER), TIER_ORDER):
    g = layer(tier_fn, TIER_ORDER).get(k, [])
    dc = sum(x["dl_cov"] for x in g) / len(g) if g else 0
    rows.append([tier_badge(k), str(n), d, p,
                 '<span class="note">%s</span>' % (dual_bar(rate(dv, n), rate(pv, n)) if n else "—"),
                 "%.1f%%" % dc])
A(table(["Training-set homology tier", "BGC count", "DL detected", "PlantiSMash detected", "Detection rate comparison", "DL mean gene coverage"], rows))

nov = [x for x in COMMON if x["tier"] == "Novel/low similarity"]
rem = [x for x in COMMON if x["tier"] == "Remote homolog"]
A('<div class="callout key"><b>Core conclusion —— the generalization ability is reversed:</b> '
  'on the %d <b>Novel/low similarity</b> BGCs (no homolog even at the 50%% level of the training set), '
  'DL detects <b>%d/%d (%.1f%%)</b> while PlantiSMash detects only <b>%d/%d (%.1f%%)</b>, a gap of %.1f percentage points. '
  'This is exactly the essential difference between the two methods: PlantiSMash relies on <b>homology search against known clusters</b> in MIBiG by KnownClusterBlast '
  '(a loop in which the training set is the test set), and fails on BGCs that have no close cluster in the library; '
  'DL instead performs <b>inductive prediction</b> from sequence to graph structure, and can still give clusters and products for BGCs with unseen homology. '
  'Conversely, in the <b>Remote homolog</b> tier PlantiSMash (%d/%d, %.1f%%) is slightly higher than DL (%d/%d, %.1f%%), '
  'showing that homology search remains the more robust strategy when the library contains a reference cluster of moderate similarity.</div>'
  % (len(nov), sum(1 for x in nov if x["dl_det"]), len(nov), rate(sum(1 for x in nov if x["dl_det"]), len(nov)),
     sum(1 for x in nov if x["ps_det"]), len(nov), rate(sum(1 for x in nov if x["ps_det"]), len(nov)),
     rate(sum(1 for x in nov if x["dl_det"]), len(nov)) - rate(sum(1 for x in nov if x["ps_det"]), len(nov)),
     sum(1 for x in rem if x["ps_det"]), len(rem), rate(sum(1 for x in rem if x["ps_det"]), len(rem)),
     sum(1 for x in rem if x["dl_det"]), len(rem), rate(sum(1 for x in rem if x["dl_det"]), len(rem))))

A('<h3>3.4 By species</h3>')
rows = []
for name, short, n, dtxt, dr, ptxt, pr in species_rows():
    rows.append(['<i>%s</i>' % html_escape(name), str(n),
                 dtxt, bar(dr, "#3B7DD8", 70) if dr is not None else "—",
                 ptxt, bar(pr, "#0F766E", 70) if pr is not None else "—"])
A(table(["Species", "Gold-standard BGCs", "DL detected", "DL", "PlantiSMash detected", "PS"], rows))
A('<p class="note">The three species with the most pronounced differences: <i>Oryza sativa</i>, where PlantiSMash hits all 5/5 while DL hits only 3/5; '
  '<i>Jatropha curcas</i>, where DL hits all 2/2 while PlantiSMash hits 0/2; and <i>Papaver somniferum</i> (thebaine), which DL hits while PlantiSMash does not detect it.</p>')

# --------------------------- 4 Product prediction -------------------------------------
A('<h2>4. Product type prediction comparison</h2>')
A('<p>Product prediction is only meaningful when compared on <b>the same batch of detected BGCs</b>; otherwise "no prediction" would be counted as a high score. '
  'Below we give both the <b>coverage</b> (whether a prediction is made at all) and the <b>accuracy</b> (whether the prediction is right).</p>')

A('<div class="grid2">')
A('<div><h3>4.1 Full comparable set (n=%d)</h3>' % C)
A(table(["Metric", "In-house DL pipeline", "PlantiSMash v2"],
        [["BGCs with a product prediction", "<b>%d</b> / %d" % (dl_pred_n, C), "<b>%d</b> / %d" % (ps_pred_n, C)],
         ["Prediction coverage", "%s" % bar(rate(dl_pred_n, C), "#3B7DD8", 100), "%s" % bar(rate(ps_pred_n, C), "#0F766E", 100)],
         ["BGCs predicted correctly", "<b>%d</b>" % dl_pred_ok, "<b>%d</b>" % ps_pred_ok],
         ["Correct / full set", "%.1f%%" % rate(dl_pred_ok, C), "%.1f%%" % rate(ps_pred_ok, C)],
         ["Accuracy when a prediction is given", "%.1f%% (%d/%d)" % (rate(dl_pred_ok, dl_pred_n), dl_pred_ok, dl_pred_n),
          "%.1f%% (%d/%d)" % (rate(ps_pred_ok, ps_pred_n), ps_pred_ok, ps_pred_n)]],
        wrap=False))
A('</div>')
A('<div><h3>4.2 The %d BGCs detected by both</h3>' % len(BOTH))
A(table(["Metric", "In-house DL pipeline", "PlantiSMash v2"],
        [["BGCs with a product prediction", "<b>%d</b> / %d" % (len(BOTH), len(BOTH)), "<b>%d</b> / %d" % (both_ps_has, len(BOTH))],
         ["Prediction coverage", "%s" % bar(100.0, "#3B7DD8", 100), "%s" % bar(rate(both_ps_has, len(BOTH)), "#0F766E", 100)],
         ["Predicted correctly", "<b>%d</b>" % both_dl_ok, "<b>%d</b>" % both_ps_ok],
         ["Correct / this subset", "%.1f%%" % rate(both_dl_ok, len(BOTH)), "%.1f%%" % rate(both_ps_ok, len(BOTH))],
         ["Accuracy when a prediction is given", "%.1f%% (%d/%d)" % (rate(both_dl_ok, len(BOTH)), both_dl_ok, len(BOTH)),
          "%.1f%% (%d/%d)" % (rate(both_ps_ok, both_ps_has), both_ps_ok, both_ps_has)]],
        wrap=False))
A('</div></div>')

A('<div class="callout"><b>Conclusion 3 (product prediction: DL wins by "daring to predict", PS wins by "being right when it predicts"):</b> '
  'on the %d BGCs detected by both, DL gives a product type for <b>all %d</b> of them, %d of which are correct (%.1f%%); '
  'PlantiSMash gives a subgroup prediction for only <b>%d</b> of them (%.1f%%), with %d correct (%.1f%% when a prediction is given). '
  'In terms of the "absolute number of correct answers", DL is <b>%.1f times</b> PlantiSMash (%d vs %d). '
  'The insufficient coverage of terpenes in the subgroup library of PlantiSMash (8 of the 13 "no prediction" cases in the original report are terpenes) is the direct reason for its low coverage.</div>'
  % (len(BOTH), len(BOTH), both_dl_ok, rate(both_dl_ok, len(BOTH)),
     both_ps_has, rate(both_ps_has, len(BOTH)), both_ps_ok, rate(both_ps_ok, both_ps_has),
     both_dl_ok / both_ps_ok, both_dl_ok, both_ps_ok))

A('<p class="note">Definition remark: the "accuracy when a prediction is given 84.6%" in the original PlantiSMash analysis HTML report differs slightly '
  'from the per-record count based on the CSV (12 records with a prediction → 11/12 = 91.7%); this report relies on the per-record CSV count.</p>')

# Product prediction disagreement details
rows = []
for b in BOTH:
    dlt = "—" if b["dl_ok"] is None else ("%s %s" % (b["dl_prod"], yesno(b["dl_ok"], "Correct", "Incorrect")))
    pst = b["ps_pred"] if b["ps_match"] in ("Match", "No match") else '<span class="note">No prediction</span>'
    agree = ""
    if b["dl_ok"] is not None and b["ps_match"] in ("Match", "No match"):
        agree = '<span class="badge b-ok">Agree</span>' if b["dl_ok"] == (b["ps_match"] == "Match") else '<span class="badge b-no">Disagree</span>'
    rows.append(['<span class="mono">%s</span>' % b["id"], html_escape(b["compound"]),
                 b["cls"], dlt, pst,
                 yesno(b["dl_ok"]), agree])
A('<h3>4.3 Record-by-record product prediction comparison for the BGCs detected by both</h3>')
A(table(["BGC", "Compound", "MIBiG class", "DL prediction (confidence)", "PlantiSMash subgroup prediction", "DL verdict", "Inter-method agreement"], rows))

# --------------------------- 5 Divergent cases -------------------------------------
A('<h2>5. In-depth analysis of the divergent BGCs</h2>')

A('<h3>5.1 The %d BGCs detected by DL only (DL gain)</h3>' % only_dl)
reason = {
    "BGC0001799": "morphinan alkaloid genes (SalSyn/SalAT) do not match the PFAM domain combination rules of PlantiSMash",
    "BGC0002398": "only 3 genes, the sesterterpene cluster is too small to be recognized by KnownClusterBlast",
    "BGC0002391": "only 2 genes, the cluster is too small",
    "BGC0002723": "the cluster was detected but KnownClusterBlast preferentially matched BGC0002393 of R. communis (58%)",
    "BGC0002724": "same as above, located in the same cluster as BGC0002723",
}
rows = []
for b in COMMON:
    if b["quad"] != "DL only":
        continue
    rows.append(['<span class="mono">%s</span>' % b["id"], '<i>%s</i>' % html_escape(b["short"]),
                 html_escape(b["compound"]), b["cls"], str(b["n"]), tier_badge(b["tier"]),
                 reason.get(b["id"], "—"),
                 "%d/%d" % (b["dl_hit"], b["dl_map"]), "%.1f%%" % b["dl_cov"],
                 "%s conf %.2f" % (b["dl_prod"], b["dl_conf"]) if b["dl_conf"] else "—",
                 yesno(b["dl_ok"])])
A(table(["BGC", "Species", "Compound", "Class", "Gene count", "Homology tier", "Reason for PlantiSMash non-detection",
         "DL hit genes", "DL coverage", "DL product prediction", "Verdict"], rows))
A('<div class="callout"><b>Diagnosis:</b> of these %d, <b>%d have ≤4 genes</b> '
  '(<span class="mono">2391</span>=2, <span class="mono">2723</span>=2, <span class="mono">2398</span>=3, '
  '<span class="mono">2724</span>=4), which is exactly the sensitivity blind spot of PlantiSMash; '
  'in addition, <span class="mono">BGC0001799</span> (thebaine, 12 genes) is a "novel alkaloid not covered by the rule library", '
  'for which DL still partially hits 2/5 genes and correctly predicts alkaloid (conf 0.89). '
  '<span class="mono">BGC0002723/2724</span> are typical cases of "wrong homology-search assignment": the cluster was found, '
  'but it was labelled with the BGC of a related species, whereas DL correctly identifies it as terpene with 100%% coverage in both cases.</div>'
  % (only_dl, sum(1 for b in COMMON if b["quad"] == "DL only" and b["n"] <= 4)))

A('<h3>5.2 The %d BGCs detected by PlantiSMash only (DL failure mode)</h3>' % only_ps)
rows = []
for b in COMMON:
    if b["quad"] != "PS only":
        continue
    rows.append(['<span class="mono">%s</span>' % b["id"], '<i>%s</i>' % html_escape(b["short"]),
                 html_escape(b["compound"]), b["cls"], str(b["n"]), tier_badge(b["tier"]),
                 "%d%%" % b["ps_sim"] if b["ps_sim"] else "—",
                 "%d/%d" % (b["dl_s1a"], b["dl_s1b"]),
                 "%d/%d" % (b["dl_hit"], b["dl_map"]),
                 quad_badge("PS only")])
A(table(["BGC", "Species", "Compound", "Class", "Gene count", "Homology tier", "PS similarity",
         "DL Stage1 protein-level coarse-screen detection", "Genes covered by the final DL cluster", "Conclusion"], rows))
A('<div class="callout warn"><b>Diagnosis —— the most valuable finding of this comparison:</b> '
  'for these %d BGCs, <b>the Stage1 protein-level coarse screen actually detected a considerable fraction of the genes</b> '
  '(<span class="mono">BGC0000671</span> 4/7, <span class="mono">BGC0001318</span> 7/9, '
  '<span class="mono">BGC0002406</span> 4/20), but <b>the final cluster coverage is 0 in all cases</b>. '
  'This shows that the failure is not in "whether the BGC proteins can be found", but in the <b>Stage2 clustering/boundary step</b>: '
  'these genes were split into different predicted clusters, or the region they lie in was not judged to be a single BGC. '
  'In other words, the <b>recall ceiling (Stage1)</b> of the DL pipeline is clearly higher than its <b>final output (Stage2/3)</b>, '
  'so optimizing the edge-classification threshold and the cluster-merging strategy of Stage2 is the improvement direction with the highest return on investment.</div>' % only_ps)

A('<h3>5.3 The %d BGCs missed by both</h3>' % neither)
rows = []
for b in COMMON:
    if b["quad"] != "Neither detected":
        continue
    rows.append(['<span class="mono">%s</span>' % b["id"], '<i>%s</i>' % html_escape(b["short"]),
                 html_escape(b["compound"]), str(b["n"]), tier_badge(b["tier"]),
                 "%d/%d" % (b["dl_s1a"], b["dl_s1b"]),
                 "PlantiSMash not detected" + (" (cross-species H. vulgare only 10%)" if b["id"] == "BGC0002390" else " (no KnownClusterBlast match)")])
A(table(["BGC", "Species", "Compound", "Gene count", "Homology tier", "DL Stage1 coarse screen", "PlantiSMash status"], rows))
A('<p class="note"><span class="mono">BGC0002401</span> (euphol, 9 genes) shows no signal at all (0/9) in Stage1 of DL, '
  'and is a hard case for both routes; <span class="mono">BGC0002390</span> (zealexin A1, 19 genes) has a 5/19 signal in Stage1 but failed to form a cluster.</p>')

# --------------------------- 6 Boundary quality -------------------------------------
A('<h2>6. Boundary quality comparison (detected ≠ detected correctly)</h2>')
A('<p>PlantiSMash gives the "similarity to the MIBiG reference cluster", while DL gives the "proportion of gold-standard genes covered by the best single cluster", '
  'both of which are proxy indicators of boundary/completeness. A scatter-style comparison on the %d BGCs detected by both:</p>' % len(BOTH))
rows = []
for b in sorted(BOTH, key=lambda x: -x["dl_best"]):
    gap = ""
    if b["ps_sim"] is not None:
        d = b["dl_best"] - b["ps_sim"]
        if d >= 30:
            gap = '<span class="badge b-ok">DL more complete +%.0f</span>' % d
        elif d <= -30:
            gap = '<span class="badge b-no">PS more complete %.0f</span>' % d
        else:
            gap = '<span class="badge b-na">Comparable (%+.0f)</span>' % d
    rows.append(['<span class="mono">%s</span>' % b["id"], html_escape(b["compound"]),
                 "%d/%d" % (b["dl_hit"], b["dl_map"]),
                 "%s" % bar(b["dl_best"], "#3B7DD8", 90),
                 "%s%%" % b["ps_sim"] if b["ps_sim"] is not None else "—",
                 "%s" % bar(b["ps_sim"], "#0F766E", 90) if b["ps_sim"] is not None else "—",
                 gap])
A(table(["BGC", "Compound", "DL hit/mappable", "DL best cluster coverage", "PS similarity", "PS similarity bar", "Boundary quality comparison"], rows))

dl_better = sum(1 for b in BOTH if b["ps_sim"] is not None and b["dl_best"] - b["ps_sim"] >= 30)
ps_better = sum(1 for b in BOTH if b["ps_sim"] is not None and b["dl_best"] - b["ps_sim"] <= -30)
A('<div class="callout"><b>Conclusion 4 (boundary quality):</b> among the %d BGCs detected by both, '
  'the DL best-cluster coverage is significantly higher (by more than +30 percentage points) for <b>%d</b> of them, '
  'and PlantiSMash is significantly higher for <b>%d</b>. '
  'In many cases PlantiSMash hits with 100%% similarity but <b>gives no product prediction</b> '
  '(<span class="mono">BGC0001756</span>, <span class="mono">BGC0002400</span>, '
  '<span class="mono">BGC0002403</span>, <span class="mono">BGC0002404</span>, '
  '<span class="mono">BGC0002622</span>, etc.), showing that its "high similarity" comes from directly re-posting known MIBiG clusters '
  'and is not equivalent to independent predictive ability; the DL coverage, in contrast, is a genuine indicator of genomic localization completeness.</div>' % (len(BOTH), dl_better, ps_better))

# --------------------------- 7 Full comparison table -----------------------------------
A('<h2>7. Record-by-record comparison table of all 35 BGCs</h2>')
rows = []
for b in BGCS:
    ps_state = ('<span class="badge b-na">Species unavailable</span>' if not b["ps_avail"]
                else ('<span class="badge b-ok">Detected</span>' if b["ps_det"] else '<span class="badge b-no">Not detected</span>'))
    dl_state = ('<span class="badge b-na">Not evaluable</span>' if not b["dl_eval"]
                else ('<span class="badge b-ok">Detected</span>' if b["dl_det"] else '<span class="badge b-no">Not detected</span>'))
    rows.append([
        '<span class="mono">%s</span>' % b["id"],
        '<i>%s</i>' % html_escape(b["short"]),
        html_escape(b["compound"]),
        b["cls"], str(b["n"]), tier_badge(b["tier"]),
        ps_state,
        ("%d%%" % b["ps_sim"]) if b["ps_sim"] is not None else "—",
        ('<span class="note">%s</span>' % html_escape(b["ps_pred"])) if b["ps_pred"] not in ("-",) else '<span class="note">No prediction</span>',
        dl_state,
        "%d/%d" % (b["dl_hit"], b["dl_map"]) if b["dl_eval"] else "—",
        "%.1f%%" % b["dl_cov"] if b["dl_eval"] else "—",
        "%.1f%%" % b["dl_best"] if b["dl_eval"] else "—",
        ("%s <span class='note'>%.2f</span>" % (b["dl_prod"], b["dl_conf"])) if b["dl_conf"] else "—",
        yesno(b["dl_ok"]),
        quad_badge(b["quad"]),
    ])
A(table(["BGC", "Species", "Compound", "Class", "Genes", "Homology tier",
         "PS status", "PS similarity", "PS product prediction",
         "DL status", "DL hit/mappable", "DL gene coverage", "DL best cluster", "DL product prediction (confidence)", "DL verdict",
         "Comparison conclusion"], rows))

# --------------------------- 8 Conclusions and recommendations -----------------------------------
A('<h2>8. Conclusions and recommendations for improvement</h2>')
A('<h3>8.1 Summary in three sentences</h3>')
A('<div class="callout key">'
  '<p><b>1. Detection power:</b> aligned to the 32 comparable BGCs, DL <b>%d (%.1f%%)</b> vs PlantiSMash <b>%d (%.1f%%)</b>, '
  'so DL wins by a net %d; the union reaches <b>%d (%.1f%%)</b>.</p>'
  '<p><b>2. Generalization:</b> on the novel BGCs outside the training set, DL <b>%.1f%%</b> vs PS <b>%.1f%%</b> (a gap of %.0f percentage points), '
  'which is the <b>essential advantage</b> of DL over homology-search tools; on small clusters (≤4 genes) DL <b>%.0f%%</b> vs PS <b>%.0f%%</b>.</p>'
  '<p><b>3. Product prediction:</b> DL coverage <b>%.0f%%</b> (a prediction is given for every case) but accuracy %.1f%%; '
  'PlantiSMash coverage is only <b>%.0f%%</b> but accuracy is %.1f%%. '
  'In terms of the number of correct answers, DL is <b>%.1f times</b> PS.</p></div>'
  % (dl_c_det, rate(dl_c_det, C), ps_c_det, rate(ps_c_det, C), dl_c_det - ps_c_det, union, rate(union, C),
     rate(sum(1 for x in nov if x["dl_det"]), len(nov)), rate(sum(1 for x in nov if x["ps_det"]), len(nov)),
     rate(sum(1 for x in nov if x["dl_det"]), len(nov)) - rate(sum(1 for x in nov if x["ps_det"]), len(nov)),
     rate(sum(1 for x in COMMON if x["n"] <= 4 and x["dl_det"]), sum(1 for x in COMMON if x["n"] <= 4)),
     rate(sum(1 for x in COMMON if x["n"] <= 4 and x["ps_det"]), sum(1 for x in COMMON if x["n"] <= 4)),
     100.0, rate(both_dl_ok, len(BOTH)), rate(both_ps_has, len(BOTH)), rate(both_ps_ok, both_ps_has),
     both_dl_ok / both_ps_ok))

A('<h3>8.2 Recommendations for improving the in-house DL pipeline (by priority)</h3>')
A('<ol>'
  '<li><b>Fix Stage2 clustering first (highest ROI):</b> for the 3 BGCs detected by PS only (<span class="mono">BGC0000671</span>, '
  '<span class="mono">BGC0001318</span>, <span class="mono">BGC0002406</span>) the Stage1 coarse screen already hit '
  '4/7, 7/9 and 4/20 genes respectively, yet the result drops to zero after clustering. Suggested actions: (1) lower the positive-class threshold of the GNN edge classification or add a "weak edge" recall channel; '
  '(2) perform <b>adjacency-distance-constrained cluster merging</b> on high-confidence Stage1 genes; (3) add a post-processing merge rule for "the same BGC across clusters".</li>'
  '<li><b>Fix large-cluster boundaries (in the ≥10 genes tier DL %.1f%% &lt; PS %.1f%%):</b> '
  '<span class="mono">BGC0002392</span> (12.5%%), <span class="mono">BGC0002395</span> (28.6%%), '
  '<span class="mono">BGC0000810</span> (25%%) behave as "the genes were found but the cluster boundary is fragmented", '
  'showing that large clusters are cut into several predicted clusters. Introduce <b>cluster-size-adaptive</b> boundary expansion and hierarchical clustering.</li>'
  '%s'
  '<li><b>Fix product type confusion:</b> of the 5 DL errors, 3 misclassify Other/Saccharide as '
  'fatty_acid (<span class="mono">BGC0002404</span> falcarindiol, '
  '<span class="mono">BGC0002405</span> acyl sugars, <span class="mono">BGC0002622</span> '
  'hydroxycinnamoylputrescine), and the confidence of <span class="mono">BGC0002404</span> is as high as 0.98. '
  'This suggests that the over-representation of acyl/fatty_acid samples in the Stage3 training set causes a <b>class prior skew</b>, '
  'so class re-weighting/resampling is recommended, along with adding phenolamide and sugar ester samples.</li>'
  '<li><b>Close the evaluation blind spots:</b> <span class="mono">BGC0001321</span> (S. habrochaites) has no proteome and '
  '<span class="mono">BGC0001997</span> (N. tabacum) has no full-pipeline result for its assembly, which overlaps heavily '
  'with the 3 species missing for PlantiSMash. Prioritize completing the genome/proteome of these 3 species so that the evaluation set is truly aligned to 35/35.</li>'
  '</ol>'
  % (rate(sum(1 for x in COMMON if x["n"] >= 10 and x["dl_det"]), sum(1 for x in COMMON if x["n"] >= 10)),
     rate(sum(1 for x in COMMON if x["n"] >= 10 and x["ps_det"]), sum(1 for x in COMMON if x["n"] >= 10)),
     ""))

A('<h3>8.3 Recommendations for combining the two routes</h3>')
A('<div class="callout ps"><p>Because the <b>failure modes of the two methods barely overlap</b> '
  '(DL loses on cluster integration, PlantiSMash loses on small clusters and novel clusters outside the training set), the union coverage of %.1f%% is far higher than that of either method alone. '
  'The recommended three-layer integration strategy:</p>'
  '<ol style="margin:6px 0 0 18px">'
  '<li><b>Take the union at the candidate-generation layer:</b> use the Stage1 protein-level screening result of DL + the PlantiSMash KnownClusterBlast hit regions '
  'together as candidate BGC regions, to maximize recall.</li>'
  '<li><b>Pick the better one at the boundary-determination layer:</b> for the same region, compare the boundary of the DL predicted cluster with that of the PlantiSMash cluster, '
  'and keep the one that covers the core enzyme genes (e.g. TPS/CYP/UGT) more completely.</li>'
  '<li><b>Vote at the product layer:</b> use the PlantiSMash subgroup prediction (high accuracy, low coverage) as a "high-confidence prior", '
  'and the DL Stage3 prediction (high coverage, medium accuracy) as the "default output"; when they conflict, weight them by confidence, '
  'and keep the fallback path of directly adopting the DL result when PlantiSMash gives no prediction.</li>'
  '</ol></div>' % rate(union, C))

A('<h3>8.4 Points that require careful interpretation</h3>')
A('<ul>'
  '<li><b>PlantiSMash has an evaluation loop:</b> the MIBiG BGCs are themselves in the reference library of KnownClusterBlast, '
  'so its "detection" is essentially re-posting and is naturally favourable to BGCs already in the library; whereas among the 33 BGCs evaluable by DL, '
  'only 3 are "Near-duplicate", 7 are "Close homolog", 17 are "Remote homolog" and 6 are "Novel/low similarity", '
  'so the vast majority have low similarity and the evaluation is actually harder.</li>'
  '<li><b>The DL denominator is stricter:</b> DL excludes the tier-D genes that have no ≥70% homologous copy in the genome '
  '(<span class="mono">BGC0001318</span> only 9 of 16 genes mappable, '
  '<span class="mono">BGC0000810</span> 12 of 17, '
  '<span class="mono">BGC0001799</span> 5 of 12; genes were excluded in all cases), so the gene coverage is on a "mappable genes" basis '
  'and is not directly interchangeable with the cluster similarity of PlantiSMash.</li>'
  '<li><b>The product accuracy criteria differ:</b> DL judges by the major MIBiG Biosynthetic_Class '
  '(terpene/polyketide/saccharide/alkaloid/fatty_acid), while PlantiSMash judges by the semantic association of compounds; '
  'the former is stricter and the latter more lenient, which should be kept in mind when comparing accuracy across methods.</li>'
  '</ul>')

A('<footer><b>Data sources</b><ol class="src">'
  '<li><span class="mono">MibigData/plant_BGC/prediction_test_report.html</span> —— '
  'test report of the in-house end-to-end deep-learning pipeline (CD-HIT v2 homology tiering · multi-assembly genome mapping, 35 gold-standard BGCs)</li>'
  '<li><span class="mono">MibigData/plant_BGC/plantismash_v2_detection_results(1).csv</span> —— '
  'record-by-record detection and product prediction details of PlantiSMash v2 for the 35 MIBiG plant BGCs</li>'
  '<li><span class="mono">MibigData/plant_BGC/plantismash-bgc-analysis.html</span> —— '
  'PlantiSMash v2 summary analysis (983 clusters, species coverage, subgroup product distribution)</li>'
  '<li><span class="mono">MibigData/plant_BGC/plant_BGC_info.csv</span> —— MIBiG plant BGC gold-standard metadata</li>'
  '</ol><p class="note">Generating script: <span class="mono">build_dl_vs_plantismash_report.py</span>; '
  'all statistics are computed automatically by the script from the per-BGC aligned data table, avoiding manual transcription errors.</p></footer>')

HTML = ('<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width,initial-scale=1">'
        '<title>In-house DL pipeline vs PlantiSMash v2 · Plant BGC comparison report</title>'
        '<style>%s</style></head><body><div class="wrap">%s</div></body></html>' % (CSS, "".join(P)))

with open(OUT, "w", encoding="utf-8") as f:
    f.write(HTML)

# --------------------------- Console self-check -------------------------------------
print("OUT:", OUT)
print("Comparable set n=%d | DL %d (%.1f%%) | PS %d (%.1f%%)" % (C, dl_c_det, rate(dl_c_det, C), ps_c_det, rate(ps_c_det, C)))
print("Four quadrants: both %d, DL only %d, PS only %d, neither %d | union %d (%.1f%%)" % (both, only_dl, only_ps, neither, union, rate(union, C)))
print("Products: DL %d/%d correct %d (%.1f%%) | PS %d/%d correct %d (%.1f%%)"
      % (dl_pred_n, C, dl_pred_ok, rate(dl_pred_ok, dl_pred_n), ps_pred_n, C, ps_pred_ok, rate(ps_pred_ok, ps_pred_n)))
print("Both-detected subset n=%d: DL correct %d, PS with prediction %d, correct %d" % (len(BOTH), both_dl_ok, both_ps_has, both_ps_ok))
for t in TIER_ORDER:
    g = [x for x in COMMON if x["tier"] == t]
    print("  %s n=%d DL %d PS %d" % (t, len(g), sum(1 for x in g if x["dl_det"]), sum(1 for x in g if x["ps_det"])))
for s in SIZE_ORDER:
    g = [x for x in COMMON if size_fn(x) == s]
    print("  %s n=%d DL %d PS %d" % (s, len(g), sum(1 for x in g if x["dl_det"]), sum(1 for x in g if x["ps_det"])))
