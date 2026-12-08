"""DEPRECATED UTILITY.

This script performs a random 80/10/10 stratified split and is retained only for
sequence extraction. The species-level partitions used in the paper are produced by
build_stage1_dataset.py and build_stage2_dataset.py in the companion
data-preparation repository; do not use this script to regenerate the reported splits.
"""
import os

# Fix potentially invalid OMP_NUM_THREADS environment variable
if "OMP_NUM_THREADS" in os.environ:
    try:
        int(os.environ["OMP_NUM_THREADS"])
    except ValueError:
        os.environ["OMP_NUM_THREADS"] = "1"

import argparse
import random
import pandas as pd
from Bio import SeqIO

def parse_args():
    parser = argparse.ArgumentParser(description="Prepare dataset for plant BGC sub-gene prediction")
    parser.add_argument("--pos_fasta", type=str, default="dataset/positive_bgc.fasta", help="Path to positive fasta file")
    parser.add_argument("--neg_fasta", type=str, default="dataset/negative_bgc.fasta", help="Path to negative fasta file")
    parser.add_argument("--output_dir", type=str, default="dataset/processed", help="Directory to save the processed dataset")
    parser.add_argument("--neg_ratio", type=float, default=2.0, help="Ratio of negative samples to positive samples (default 2.0, 0 means keep all)")
    parser.add_argument("--max_len", type=int, default=1022, help="Maximum sequence length (ESM-2 max is 1024, including CLS and EOS)")
    parser.add_argument("--seed", type=int, default=42, help="Random seed for reproducibility")
    return parser.parse_args()

def extract_label_from_header(header, is_positive):
    if is_positive:
        # Example: >NP_171698.1|AT1G01960|NC_003070.9(Arabidopsis_thaliana_GCF_000001735.4)|cluster-1|other
        parts = header.split("|")
        orf_type = parts[-1].strip().lower()
        if orf_type == "biosynthetic":
            return 1
        elif orf_type == "other":
            return 2
        else:
            return 2 # fallback to other
    else:
        # Example: >NP_001030613.1|NC_003070.9(Arabidopsis_thaliana_GCF_000001735.4)|non-bgc
        return 0

def process_fasta(fasta_path, is_positive, max_len):
    records = []
    print(f"Parsing {fasta_path}...")
    for record in SeqIO.parse(fasta_path, "fasta"):
        seq = str(record.seq)
        # truncate sequence if too long
        if len(seq) > max_len:
            seq = seq[:max_len]
        
        label = extract_label_from_header(record.description, is_positive)
        records.append({
            "id": record.id,
            "sequence": seq,
            "label": label
        })
    print(f"Extracted {len(records)} sequences from {fasta_path}")
    return records

def main():
    args = parse_args()
    random.seed(args.seed)

    if not os.path.exists(args.output_dir):
        os.makedirs(args.output_dir)

    pos_records = process_fasta(args.pos_fasta, is_positive=True, max_len=args.max_len)
    neg_records = process_fasta(args.neg_fasta, is_positive=False, max_len=args.max_len)

    num_pos = len(pos_records)
    if args.neg_ratio > 0:
        target_neg_size = int(num_pos * args.neg_ratio)
        if target_neg_size < len(neg_records):
            print(f"Downsampling negative sequences from {len(neg_records)} to {target_neg_size} (ratio {args.neg_ratio})")
            neg_records = random.sample(neg_records, target_neg_size)
    
    all_records = pos_records + neg_records
    random.shuffle(all_records)

    # Convert to dataframe
    df = pd.DataFrame(all_records)
    
    # Split train, val, test (80%, 10%, 10%)
    from sklearn.model_selection import train_test_split
    
    # Stratified split to keep class distribution
    train_df, temp_df = train_test_split(df, test_size=0.2, stratify=df['label'], random_state=args.seed)
    val_df, test_df = train_test_split(temp_df, test_size=0.5, stratify=temp_df['label'], random_state=args.seed)

    print(f"Dataset split summary:")
    print(f"Train: {len(train_df)} sequences")
    print(f"Validation: {len(val_df)} sequences")
    print(f"Test: {len(test_df)} sequences")

    print("\nClass distribution (0: non-bgc, 1: biosynthetic, 2: other):")
    print("Train:\n", train_df['label'].value_counts())
    
    # Save to CSV
    train_path = os.path.join(args.output_dir, "train.csv")
    val_path = os.path.join(args.output_dir, "val.csv")
    test_path = os.path.join(args.output_dir, "test.csv")
    
    train_df.to_csv(train_path, index=False)
    val_df.to_csv(val_path, index=False)
    test_df.to_csv(test_path, index=False)
    
    # Save test.fasta for inference example
    test_fasta_path = os.path.join(args.output_dir, "test.fasta")
    with open(test_fasta_path, "w") as f:
        for _, row in test_df.iterrows():
            f.write(f">{row['id']}\n{row['sequence']}\n")
    
    print(f"\nDatasets saved to {args.output_dir}")

if __name__ == "__main__":
    main()
