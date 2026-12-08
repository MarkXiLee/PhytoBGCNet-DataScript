# -*- coding: utf-8 -*-
"""In-depth analysis: GFF genes within the predicted cluster interval vs the cluster gene list, to find exclusion patterns"""
import gzip, json, csv, os

GFF = os.path.join(os.environ['TEMP'], 'TAIR10.gff.gz')
PRED_CSV = os.environ.get("PHYTOBGC_PRED_CSV", "MibigData/testData/final_bgc_predictions.csv")
BGC_JSON = os.environ.get("PHYTOBGC_BGC_JSON", "MibigData/high_completeness_bgcs_info.json")

# GFF: protein_id -> (contig, start, end, locus)
gene_info = {}
with gzip.open(GFF, 'rt', encoding='utf-8') as f:
    for line in f:
        if line.startswith('#'):
            continue
        parts = line.rstrip('\n').split('\t')
        if len(parts) < 9 or parts[2] != 'CDS':
            continue
        attrs = parts[8]
        pid = locus = None
        for kv in attrs.split(';'):
            if kv.startswith('protein_id='):
                pid = kv.split('=', 1)[1]
            elif kv.startswith('locus_tag='):
                locus = kv.split('=', 1)[1]
        if not pid:
            continue
        g = gene_info.get(pid)
        if g:
            g['start'] = min(g['start'], int(parts[3]))
            g['end'] = max(g['end'], int(parts[4]))
        else:
            gene_info[pid] = {'contig': parts[0], 'start': int(parts[3]),
                              'end': int(parts[4]), 'locus': locus}

# Group by contig and sort (by start)
contig_genes = {}
for pid, g in gene_info.items():
    contig_genes.setdefault(g['contig'], []).append((g['start'], g['end'], pid, g['locus']))
for c in contig_genes:
    contig_genes[c].sort()

preds = []
with open(PRED_CSV, newline='', encoding='utf-8') as f:
    for row in csv.DictReader(f):
        genes = [g.strip() for g in row['gene_ids'].split(',') if g.strip()]
        preds.append({'id': row['Predicted_Cluster_ID'], 'contig': row['contig_id'],
                      'start': int(row['bgc_start']), 'end': int(row['bgc_end']),
                      'genes': genes, 'n_genes': int(row['n_genes']),
                      'labels': row['stage1_labels'].split(',')})

bgcs = json.load(open(BGC_JSON, encoding='utf-8'))
bgc_genes = {}
for b in bgcs:
    bgc_genes.update({g: b['bgc_id'] for g in b['matched_np_ids']})

targets = {'BGC0001313': 'Pred_Cluster_0273', 'BGC0001314': 'Pred_Cluster_0350', 'BGC0002906': 'Pred_Cluster_0332'}
for bgc_id, cid in targets.items():
    p = next(x for x in preds if x['id'] == cid)
    bgc = next(b for b in bgcs if b['bgc_id'] == bgc_id)
    bgc_set = set(bgc['matched_np_ids'])
    print('\n' + '=' * 110)
    print(f"### {bgc_id} vs {cid}  {p['contig']}:{p['start']}-{p['end']}  n_genes={p['n_genes']} (actual list {len(p['genes'])})")
    # All genes in the GFF that fall within the interval
    in_interval = [(s, e, pid, loc) for (s, e, pid, loc) in contig_genes.get(p['contig'], [])
                   if p['start'] <= s and e <= p['end']]
    print(f"Total genes in this interval in the GFF: {len(in_interval)}")
    pred_set = set(p['genes'])
    missing_from_list = [x for x in in_interval if x[2] not in pred_set]
    print(f"In the interval but not in the cluster gene list: {len(missing_from_list)}")
    # Genes in the cluster gene list that are not within this interval (evidence that list != interval)
    outside = [g for g in p['genes'] if g in gene_info and not (p['start'] <= gene_info[g]['start'] and gene_info[g]['end'] <= p['end'])]
    print(f"In the cluster gene list but outside the interval: {len(outside)} {outside[:5]}")
    # Print each gene in the interval: position, whether in the list, whether a BGC gene
    print(f"{'':4s}{'locus':12s} {'protein_id':18s} {'start':>9s} {'end':>9s} {'in list':6s} {'BGC gene':8s}")
    for s, e, pid, loc in in_interval:
        in_list = pid in pred_set
        is_bgc = pid in bgc_set
        mark = ''
        if is_bgc and not in_list:
            mark = ' <-- BGC gene not included'
        flag = 'Y' if in_list else '-'
        bgc_flag = bgc_genes.get(pid, '')[:11] if is_bgc else ''
        print(f"{'':4s}{str(loc):12s} {pid:18s} {s:9d} {e:9d} {flag:6s} {bgc_flag:8s}{mark}")
