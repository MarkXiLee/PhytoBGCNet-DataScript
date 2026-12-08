import os
import sys

def analyze():
    faa_path = os.environ.get("PHYTOBGC_FAA_PATH", "plantismashList/NC_003070.9(Arabidopsis_thaliana_GCF_000001735.4)/GCF_000001735.4_TAIR10.1_protein.faa")
    clusters_path = os.environ.get("PHYTOBGC_CLUSTERS_PATH", "plantismashList/NC_003070.9(Arabidopsis_thaliana_GCF_000001735.4)/plantgeneclusters.txt")

    # Read FAA to get all protein IDs
    faa_protein_ids = set()
    total_faa_sequences = 0
    with open(faa_path, 'r', encoding='utf-8') as f:
        for line in f:
            if line.startswith('>'):
                # Extract the ID, e.g., ">NP_001030613.1 hypothetical protein 1..."
                protein_id = line.split()[0][1:]
                faa_protein_ids.add(protein_id)
                total_faa_sequences += 1

    # Read plantgeneclusters.txt to get BGC protein IDs
    bgc_protein_ids = set()
    try:
        with open(clusters_path, 'r', encoding='utf-8') as f:
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) >= 6:
                    # 6th column contains protein IDs separated by ';'
                    p_ids = parts[5].split(';')
                    for p_id in p_ids:
                        if p_id:  # ignore empty
                            bgc_protein_ids.add(p_id)
    except Exception as e:
        print(f"Error reading clusters file: {e}")

    # Calculate intersection
    bgc_in_faa = faa_protein_ids.intersection(bgc_protein_ids)
    
    positive_count = len(bgc_in_faa)
    positive_rate = (positive_count / total_faa_sequences) * 100 if total_faa_sequences > 0 else 0

    print(f"Total proteins in FAA: {total_faa_sequences}")
    print(f"Total unique BGC proteins in plantgeneclusters.txt: {len(bgc_protein_ids)}")
    print(f"BGC proteins found in FAA (Positive Count): {positive_count}")
    print(f"Positive Rate: {positive_rate:.2f}%")

if __name__ == "__main__":
    analyze()
