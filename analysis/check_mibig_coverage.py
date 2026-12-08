import json
import os
import sys

def check_coverage():
    clusters_path = os.environ.get("PHYTOBGC_CLUSTERS_PATH", "plantismashList/NC_003070.9(Arabidopsis_thaliana_GCF_000001735.4)/plantgeneclusters.txt")
    json_path = os.environ.get("PHYTOBGC_JSON_PATH", "reference/high_completeness_bgcs_info.json")

    # 1. Get predicted BGC proteins from plantiSMASH output
    predicted_bgc_proteins = set()
    try:
        with open(clusters_path, 'r', encoding='utf-8') as f:
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) >= 6:
                    # The 6th column (index 5) has the protein IDs
                    p_ids = parts[5].split(';')
                    for p_id in p_ids:
                        if p_id:
                            predicted_bgc_proteins.add(p_id)
    except Exception as e:
        print(f"Error reading {clusters_path}: {e}")
        sys.exit(1)

    # 2. Read the known BGCs JSON
    try:
        with open(json_path, 'r', encoding='utf-8') as f:
            known_bgcs = json.load(f)
    except Exception as e:
        print(f"Error reading {json_path}: {e}")
        sys.exit(1)

    # 3. Calculate and print coverage for each known BGC
    print("=" * 60)
    print("MIBiG Known BGCs Detection Coverage Analysis")
    print("=" * 60)
    
    for bgc in known_bgcs:
        bgc_id = bgc.get("bgc_id", "Unknown")
        compounds = bgc.get("product_info", {}).get("compounds", [])
        bgc_class = bgc.get("product_info", {}).get("biosynthesis_classes", [])
        matched_nps = bgc.get("matched_np_ids", [])
        
        if not matched_nps:
            print(f"BGC: {bgc_id} - No matched NP IDs found in JSON.")
            continue
            
        # Check intersection
        detected_nps = [np_id for np_id in matched_nps if np_id in predicted_bgc_proteins]
        coverage = (len(detected_nps) / len(matched_nps)) * 100
        
        print(f"BGC ID:     {bgc_id}")
        print(f"Compounds:  {', '.join(compounds)}")
        print(f"Class:      {', '.join(bgc_class)}")
        print(f"Total NPs:  {len(matched_nps)}")
        print(f"Detected:   {len(detected_nps)}")
        print(f"Coverage:   {coverage:.2f}%")
        if len(detected_nps) < len(matched_nps) and len(detected_nps) > 0:
            missed = set(matched_nps) - set(detected_nps)
            print(f"Missed NPs: {', '.join(missed)}")
        elif len(detected_nps) == 0:
            print("Missed NPs: All")
        print("-" * 60)

if __name__ == "__main__":
    check_coverage()
