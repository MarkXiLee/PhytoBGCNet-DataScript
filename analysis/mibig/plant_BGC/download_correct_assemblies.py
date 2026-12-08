#!/usr/bin/env python3
"""
Download the correct genome assembly FAA and GFF files for MIBiG plant BGCs.

This script downloads 5 assemblies that are needed because the user's current
reference genomes are from different assembly versions than the MIBiG BGC records.

Usage:
    python download_correct_assemblies.py [--output-dir DIR] [--faa-only] [--gff-only]
"""

import os
import sys
import argparse
import urllib.request
import hashlib

OUTPUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "faa_files")

ASSEMBLIES = [
    {
        "species": "Oryza sativa Japonica Group",
        "assembly_name": "IRGSP-1.0",
        "assembly_acc": "GCA_001433935.1",
        "bgc_ids": ["BGC0000671", "BGC0000672", "BGC0002392", "BGC0002406", "BGC0002622"],
        "locus_accessions": ["AP008210.2", "AP008208.2", "AP014963.1", "AP014966.1", "AP014965.1"],
        "current_wrong_assembly": "GCF_034140825.1_ASM3414082v1",
        "base_url": "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/001/433/935/GCA_001433935.1_IRGSP-1.0",
        "prefix": "GCA_001433935.1_IRGSP-1.0",
    },
    {
        "species": "Zea mays (BGC0000810 only)",
        "assembly_name": "B73 RefGen_v3",
        "assembly_acc": "GCF_000005005.1",
        "bgc_ids": ["BGC0000810"],
        "locus_accessions": ["CM000780.3"],
        "current_wrong_assembly": "GCF_902167145.1_Zm-B73-REFERENCE-NAM-5.0 (correct for BGC0002390/2391)",
        "base_url": "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/005/GCF_000005005.1_B73_RefGen_v3",
        "prefix": "GCF_000005005.1_B73_RefGen_v3",
    },
    {
        "species": "Solanum lycopersicum",
        "assembly_name": "SL3.0",
        "assembly_acc": "GCF_000188115.4",
        "bgc_ids": ["BGC0002404", "BGC0002405"],
        "locus_accessions": ["GPC_000003970.1", "GPC_000003965.1"],
        "current_wrong_assembly": "GCF_036512215.1_SLM_r2.1",
        "base_url": "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/188/115/GCF_000188115.4_SL3.0",
        "prefix": "GCF_000188115.4_SL3.0",
    },
    {
        "species": "Ricinus communis",
        "assembly_name": "JCVI_RCG_1.1",
        "assembly_acc": "GCA_000151685.2",
        "bgc_ids": ["BGC0002393"],
        "locus_accessions": ["EQ973781.1"],
        "current_wrong_assembly": "GCF_019578655.1_ASM1957865v1",
        "base_url": "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/151/685/GCA_000151685.2_JCVI_RCG_1.1",
        "prefix": "GCA_000151685.2_JCVI_RCG_1.1",
    },
    {
        "species": "Spinacia oleracea",
        "assembly_name": "Spinach-1.0.3",
        "assembly_acc": "GCA_000510995.2",
        "bgc_ids": ["BGC0002402"],
        "locus_accessions": ["KQ150485.1"],
        "current_wrong_assembly": "GCF_020520425.1_BTI_SOV_V1",
        "base_url": "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/510/995/GCA_000510995.2_Spinach-1.0.3",
        "prefix": "GCA_000510995.2_Spinach-1.0.3",
    },
]


def download_file(url, dest_path):
    if os.path.exists(dest_path):
        print(f"  [SKIP] File already exists: {os.path.basename(dest_path)}")
        return True
    print(f"  [DOWNLOAD] {url}")
    try:
        urllib.request.urlretrieve(url, dest_path)
        size_mb = os.path.getsize(dest_path) / (1024 * 1024)
        print(f"  [OK] Saved {dest_path} ({size_mb:.1f} MB)")
        return True
    except Exception as e:
        print(f"  [ERROR] Failed to download: {e}")
        return False


def main():
    parser = argparse.ArgumentParser(description="Download correct genome assemblies for MIBiG plant BGCs")
    parser.add_argument("--output-dir", default=OUTPUT_DIR, help="Output directory for downloaded files")
    parser.add_argument("--faa-only", action="store_true", help="Download only FAA files")
    parser.add_argument("--gff-only", action="store_true", help="Download only GFF files")
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    print("=" * 80)
    print("MIBiG Plant BGC - Correct Genome Assembly Downloader")
    print("=" * 80)
    print(f"Output directory: {args.output_dir}")
    print()

    download_faa = not args.gff_only
    download_gff = not args.faa_only

    success_count = 0
    fail_count = 0
    skip_count = 0

    for asm in ASSEMBLIES:
        print(f"\n{'─' * 70}")
        print(f"Species: {asm['species']}")
        print(f"Assembly: {asm['assembly_name']} ({asm['assembly_acc']})")
        print(f"BGCs: {', '.join(asm['bgc_ids'])}")
        print(f"Locus accessions: {', '.join(asm['locus_accessions'])}")
        print(f"Current (wrong) assembly: {asm['current_wrong_assembly']}")
        print(f"{'─' * 70}")

        prefix = asm["prefix"]
        base = asm["base_url"]

        if download_faa:
            faa_url = f"{base}/{prefix}_protein.faa.gz"
            faa_dest = os.path.join(args.output_dir, f"{prefix}_protein.faa.gz")
            if download_file(faa_url, faa_dest):
                success_count += 1
            else:
                fail_count += 1

        if download_gff:
            gff_url = f"{base}/{prefix}_genomic.gff.gz"
            gff_dest = os.path.join(args.output_dir, f"{prefix}_genomic.gff.gz")
            if download_file(gff_url, gff_dest):
                success_count += 1
            else:
                fail_count += 1

    print(f"\n{'=' * 80}")
    print(f"Summary: {success_count} downloaded, {fail_count} failed, {skip_count} skipped")
    print()
    print("NOTE: The following BGCs have NO downloadable FAA/GFF for their assembly version:")
    print("  - BGC0001997 (Nicotiana tabacum, Ntab-K326 v1/GCA_000715075.1) - scaffold-level, no annotation")
    print("    => Extract proteins from MIBiG GBK file, or use v2 (GCF_000715075.1) with sequence matching")
    print("  - BGC0002394 (Taxus chinensis, Ta-2019/GCA_019776745.1) - no annotation files")
    print("    => Check if KAH9297xxx proteins exist in Ta-2021 FAA, or extract from MIBiG GBK")
    print()
    print("NOTE: The following BGCs are standalone locus submissions with NO genome assembly:")
    print("  - BGC0001321 (S. habrochaites, KC807998.1)")
    print("  - BGC0001322 (S. lycopersicum, KC807995.1)")
    print("  - BGC0001324 (S. pimpinellifolium, KC807996.1)")
    print("  - BGC0001799 (P. somniferum, MH011344.1)")
    print("    => Use protein sequences directly from MIBiG GBK files")
    print("=" * 80)


if __name__ == "__main__":
    main()
