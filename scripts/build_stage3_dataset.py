# -*- coding: utf-8 -*-
import os
import re
import csv
from collections import defaultdict, Counter

ROOT = os.environ.get("PHYTOBGC_ROOT", "plantismashList")
OUT_DIR = os.environ.get("PHYTOBGC_OUT_DIR", "dataset_stage3_product_type_v1")
FAA_DIR = os.path.join(OUT_DIR, "faa")

PRIMARY_6 = ["alkaloid", "terpene", "polyketide", "saccharide", "fatty_acid"]
OTHER_TYPES = {"lignan", "phenolamide", "cyclopeptide"}
DROP_TYPES = {"putative", "transporter_associated", "sesterterpene"}


def parse_attrs(attr_str):
    out = {}
    for item in attr_str.split(';'):
        if '=' in item:
            k, v = item.split('=', 1)
            out[k] = v
    return out


def normalize_species(folder_name):
    m = re.search(r"\(([^()]+?)_(GC[AF]_\d+\.\d+)\)", folder_name)
    if m:
        return m.group(1), m.group(2)
    m = re.search(r"\(([^()]+)\)", folder_name)
    if m:
        s = m.group(1)
        return s, "NA"
    return folder_name, "NA"


def label6(raw_type):
    toks = raw_type.split('-')
    # Explicit exclusions: drop the cluster if it consists only of drop types
    informative = [t for t in toks if t not in DROP_TYPES]
    if not informative:
        return None
    for x in PRIMARY_6:
        if x in toks:
            return x
    if any(t in OTHER_TYPES for t in toks):
        return 'other'
    return None


def find_single_file(sp_dir, suffix):
    hits = [os.path.join(sp_dir, x) for x in os.listdir(sp_dir) if x.endswith(suffix)]
    return hits[0] if hits else None


def read_fasta(path):
    seqs = {}
    header = None
    parts = []
    with open(path, 'r', encoding='utf-8', errors='ignore') as f:
        for line in f:
            line = line.rstrip('\n')
            if not line:
                continue
            if line.startswith('>'):
                if header is not None:
                    seqs[header] = ''.join(parts)
                header = line[1:].split()[0]
                parts = []
            else:
                parts.append(line.strip())
    if header is not None:
        seqs[header] = ''.join(parts)
    return seqs


def parse_gff(path):
    protein_meta = {}
    with open(path, 'r', encoding='utf-8', errors='ignore') as f:
        for line in f:
            if not line or line.startswith('#'):
                continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) != 9:
                continue
            seqid, source, ftype, start, end, score, strand, phase, attrs = parts
            if ftype != 'CDS':
                continue
            ad = parse_attrs(attrs)
            protein_id = ad.get('protein_id') or ad.get('Name')
            gene_id = ad.get('gene', 'NA')
            if not protein_id:
                continue
            start_i = int(start)
            end_i = int(end)
            rec = protein_meta.get(protein_id)
            if rec is None:
                protein_meta[protein_id] = {
                    'contig_id': seqid,
                    'start': start_i,
                    'end': end_i,
                    'strand': strand if strand in ['+', '-'] else 'NA',
                    'gene_id': gene_id,
                    'product': ad.get('product', 'NA'),
                }
            else:
                rec['start'] = min(rec['start'], start_i)
                rec['end'] = max(rec['end'], end_i)
    return protein_meta


def parse_clusters(path):
    rows = []
    with open(path, 'r', encoding='utf-8', errors='ignore') as f:
        for line in f:
            line = line.rstrip('\n')
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) < 6:
                continue
            contig_id, desc, cid, raw_type, gene_str, prot_str = parts[:6]
            genes = [x for x in gene_str.split(';') if x]
            prots = [x for x in prot_str.split(';') if x]
            rows.append({
                'contig_id': contig_id,
                'cluster_id': cid,
                'cluster_type_raw': raw_type,
                'gene_ids': genes,
                'protein_ids': prots,
            })
    return rows


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    os.makedirs(FAA_DIR, exist_ok=True)

    metadata_path = os.path.join(OUT_DIR, 'metadata.csv')
    proteins_path = os.path.join(OUT_DIR, 'proteins.csv')
    summary_path = os.path.join(OUT_DIR, 'summary.txt')

    metadata_fields = [
        'sample_id','cluster_id','species','genome_accession','contig_id','bgc_start','bgc_end',
        'product_label_level1','product_label_level2','label_mode','evidence_level','source_db','source_ref',
        'protein_count','core_protein_count','max_protein_len','total_aa_length','stage2_source_file',
        'stage2_model_version','split','notes'
    ]
    protein_fields = [
        'sample_id','protein_id','gene_id','gene_order','strand','gene_type','pfam','sequence',
        'length_full','length_used','is_truncated'
    ]

    label_counter = Counter()
    total_clusters = 0
    kept_clusters = 0
    missing_seq_clusters = 0
    missing_coord_clusters = 0

    with open(metadata_path, 'w', encoding='utf-8-sig', newline='') as mf, \
         open(proteins_path, 'w', encoding='utf-8-sig', newline='') as pf:
        mw = csv.DictWriter(mf, fieldnames=metadata_fields)
        pw = csv.DictWriter(pf, fieldnames=protein_fields)
        mw.writeheader()
        pw.writeheader()

        for folder in sorted(os.listdir(ROOT)):
            sp_dir = os.path.join(ROOT, folder)
            if not os.path.isdir(sp_dir):
                continue
            cluster_file = os.path.join(sp_dir, 'plantgeneclusters.txt')
            faa_file = find_single_file(sp_dir, '_protein.faa')
            gff_file = find_single_file(sp_dir, '_genomic.gff')
            if not (os.path.exists(cluster_file) and faa_file and gff_file):
                continue

            species, genome_acc = normalize_species(folder)
            fasta = read_fasta(faa_file)
            gff = parse_gff(gff_file)
            clusters = parse_clusters(cluster_file)

            for c in clusters:
                total_clusters += 1
                label = label6(c['cluster_type_raw'])
                if label is None:
                    continue

                protein_rows = []
                for idx, pid in enumerate(c['protein_ids'], start=1):
                    seq = fasta.get(pid)
                    meta = gff.get(pid)
                    if not seq or not meta:
                        continue
                    protein_rows.append({
                        'protein_id': pid,
                        'gene_id': meta.get('gene_id', 'NA'),
                        'gene_order': idx,
                        'strand': meta.get('strand', 'NA'),
                        'gene_type': 'unknown',
                        'pfam': 'NA',
                        'sequence': seq,
                        'length_full': len(seq),
                        'length_used': len(seq),
                        'is_truncated': '0',
                        'start': meta['start'],
                        'end': meta['end'],
                        'contig_id': meta['contig_id'],
                    })

                if not protein_rows:
                    missing_seq_clusters += 1
                    continue

                contigs = {r['contig_id'] for r in protein_rows}
                if len(contigs) != 1:
                    missing_coord_clusters += 1
                    continue

                protein_rows.sort(key=lambda x: (x['start'], x['end'], x['protein_id']))
                for i, r in enumerate(protein_rows, start=1):
                    r['gene_order'] = i

                sample_id = f"S3_{kept_clusters + 1:04d}"
                faa_out = os.path.join(FAA_DIR, sample_id + '.faa')
                with open(faa_out, 'w', encoding='utf-8') as fw:
                    for r in protein_rows:
                        header = '|'.join([
                            sample_id,
                            r['protein_id'],
                            r['gene_id'] if r['gene_id'] else 'NA',
                            str(r['gene_order']),
                            r['strand'],
                            r['gene_type'],
                            r['pfam'],
                            species.replace(' ', '_'),
                            c['cluster_id'],
                        ])
                        fw.write(f'>{header}\n')
                        seq = r['sequence']
                        for i in range(0, len(seq), 80):
                            fw.write(seq[i:i+80] + '\n')
                        pw.writerow({
                            'sample_id': sample_id,
                            'protein_id': r['protein_id'],
                            'gene_id': r['gene_id'],
                            'gene_order': r['gene_order'],
                            'strand': r['strand'],
                            'gene_type': r['gene_type'],
                            'pfam': r['pfam'],
                            'sequence': r['sequence'],
                            'length_full': r['length_full'],
                            'length_used': r['length_used'],
                            'is_truncated': r['is_truncated'],
                        })

                starts = [r['start'] for r in protein_rows]
                ends = [r['end'] for r in protein_rows]
                lens = [r['length_full'] for r in protein_rows]
                kept_clusters += 1
                label_counter[label] += 1
                mw.writerow({
                    'sample_id': sample_id,
                    'cluster_id': c['cluster_id'],
                    'species': species,
                    'genome_accession': genome_acc,
                    'contig_id': protein_rows[0]['contig_id'],
                    'bgc_start': min(starts),
                    'bgc_end': max(ends),
                    'product_label_level1': label,
                    'product_label_level2': 'NA',
                    'label_mode': 'single_label',
                    'evidence_level': 'medium',
                    'source_db': 'plantiSMASH',
                    'source_ref': folder,
                    'protein_count': len(protein_rows),
                    'core_protein_count': 'NA',
                    'max_protein_len': max(lens),
                    'total_aa_length': sum(lens),
                    'stage2_source_file': 'NA',
                    'stage2_model_version': 'NA',
                    'split': 'train',
                    'notes': f"cluster_type_raw={c['cluster_type_raw']}",
                })

    with open(summary_path, 'w', encoding='utf-8') as f:
        f.write('dataset_stage3_product_type_v1\n')
        f.write(f'total_clusters_seen={total_clusters}\n')
        f.write(f'kept_clusters={kept_clusters}\n')
        f.write(f'missing_seq_clusters={missing_seq_clusters}\n')
        f.write(f'missing_coord_clusters={missing_coord_clusters}\n')
        for k, v in label_counter.most_common():
            f.write(f'label::{k}={v}\n')

    print('DONE')
    print('OUT_DIR=', OUT_DIR)
    print('KEPT=', kept_clusters)
    for k, v in label_counter.most_common():
        print(k, v)


if __name__ == '__main__':
    main()
