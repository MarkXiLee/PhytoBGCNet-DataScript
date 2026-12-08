# -*- coding: utf-8 -*-
"""Parse the TAIR10.1 GFF to get BGC gene coordinates and analyze the positional relationship between missing genes and predicted clusters"""
import gzip, json, csv, os

GFF = os.path.join(os.environ['TEMP'], 'TAIR10.gff.gz')
PRED_CSV = os.environ.get("PHYTOBGC_PRED_CSV", "MibigData/testData/final_bgc_predictions.csv")
BGC_JSON = os.environ.get("PHYTOBGC_BGC_JSON", "MibigData/high_completeness_bgcs_info.json")

# Parse the GFF: extract protein_id -> (contig, start, end, strand, locus_tag, product)
gene_info = {}
with gzip.open(GFF, 'rt', encoding='utf-8') as f:
    for line in f:
        if line.startswith('#'):
            continue
        parts = line.rstrip('\n').split('\t')
        if len(parts) < 9 or parts[2] not in ('CDS', 'gene', 'mRNA'):
            continue
        attrs = parts[8]
        if 'protein_id=' not in attrs:
            continue
        # Extract protein_id
        pid = None
        for kv in attrs.split(';'):
            if kv.startswith('protein_id='):
                pid = kv.split('=', 1)[1]
                break
        if not pid:
            continue
        contig, start, end, strand, ftype = parts[0], int(parts[3]), int(parts[4]), parts[6], parts[2]
        locus = ''
        for kv in attrs.split(';'):
            if kv.startswith('locus_tag='):
                locus = kv.split('=', 1)[1]
        # Keep the CDS range (take the minimum start / maximum end)
        if pid in gene_info:
            g = gene_info[pid]
            g['start'] = min(g['start'], start)
            g['end'] = max(g['end'], end)
        else:
            gene_info[pid] = {'contig': contig, 'start': start, 'end': end,
                              'strand': strand, 'locus': locus, 'type': ftype}

print(f'Extracted {len(gene_info)} protein IDs from the GFF')

# Read the predicted clusters
preds = []
with open(PRED_CSV, newline='', encoding='utf-8') as f:
    for row in csv.DictReader(f):
        genes = set(g.strip() for g in row['gene_ids'].split(',') if g.strip())
        preds.append({'id': row['Predicted_Cluster_ID'], 'contig': row['contig_id'],
                      'start': int(row['bgc_start']), 'end': int(row['bgc_end']),
                      'genes': genes, 'ptype': row['product_type']})

bgcs = json.load(open(BGC_JSON, encoding='utf-8'))

for bgc in bgcs:
    np_ids = bgc['matched_np_ids']
    print('\n' + '=' * 105)
    print(f"### {bgc['bgc_id']} ({','.join(bgc['product_info']['compounds'])})")
    # Find the main predicted clusters covering this BGC
    main_clusters = {}
    for g in np_ids:
        for p in preds:
            if g in p['genes']:
                main_clusters[p['id']] = p
                break
    for cid, p in main_clusters.items():
        print(f"Main covering cluster: {cid} {p['contig']}:{p['start']}-{p['end']} predicted type={p['ptype']}")
    
    # Output each gene: coordinates, whether in a cluster gene list, whether within a cluster coordinate interval
    print(f"{'Gene ID':18s} {'Coordinates':38s} {'In cluster':10s} {'In interval ±5kb':16s} Note")
    for g in np_ids:
        info = gene_info.get(g)
        if not info:
            print(f'{g:18s} {"not found in GFF!":38s}')
            continue
        loc = f"{info['contig']}:{info['start']}-{info['end']}"
        # Whether in some cluster's gene list
        in_list = [p['id'] for p in preds if g in p['genes']]
        # Whether within some cluster's coordinate interval (with a ±5kb buffer)
        in_range = [p['id'] for p in preds
                    if p['contig'] == info['contig']
                    and p['start'] - 5000 <= info['start'] and info['end'] <= p['end'] + 5000]
        note = ''
        if not in_list and not in_range:
            note = 'completely missing'
        elif not in_list and in_range:
            note = '!! interval overlap but gene not included'
        status = ','.join(in_list) if in_list else 'no'
        rng = ','.join(in_range) if in_range else 'no'
        print(f"{g:18s} {loc:38s} {status:10s} {rng:16s} {note}")
