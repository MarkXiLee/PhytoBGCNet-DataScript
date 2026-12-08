# MibigData Test Set Homology Analysis Report

## Analysis Overview

- **Training set A (Stage1)**: `dataset_stage1_weak_supervised_v2` (train+val+test, ~130K proteins, weakly supervised)

- **Training set B (Stage3)**: `dataset_stage3_product_type_v1` (30838 proteins, 1291 clusters, product type)

- **Test set**: `MibigData/testBGC/` (23 BGCs)

- **Method**: 6-mer inverted index screening + LCS (longest common subsequence) similarity calculation

> Note: LCS_identity is an order-preserving match similarity, slightly higher than standard BLAST percent identity, and is used as an upper-bound reference for homology

> Criteria: >95% data leakage; 80-95% elevated homology; 70-80% moderate homology; <70% family-level homology (normal)


## Overview

### Stage1 (`dataset_stage1_weak_supervised_v2`, ~130K proteins)

| BGC | Proteins | Max similarity | Mean similarity | Whole-cluster coverage | Best-hit training cluster |
|---|---|---|---|---|---|
| BGC0000669.3 | 4 | 88.6% | 73.6% | 3/4 | NA|Capsella_rubella |
| BGC0000670.4 | 6 | 71.6% | 67.4% | 4/6 | c28|Capsella_rubella |
| BGC0001313.3 | 30 | 97.7% | 77.2% | 18/30 | c42|Capsella_rubella |
| BGC0001314.3 | 19 | 90.2% | 75.0% | 4/19 | NA|Camellia_sinensis |
| BGC0001321.3 | 14 | 100.0% | 82.7% | 10/14 | c39|Solanum_lycopersicum |
| BGC0001324.3 | 14 | 100.0% | 97.9% | 13/14 | c39|Solanum_lycopersicum |
| BGC0001756.3 | 7 | 89.8% | 85.0% | 7/7 | c17|Capsella_rubella |
| BGC0001974.2 | 5 | 84.6% | 67.1% | 2/5 | NA|Vitis_vinifera |
| BGC0001997.3 | 14 | 96.2% | 76.7% | 4/14 | NA|Solanum_lycopersicum |
| BGC0002393.2 | 17 | 98.3% | 64.3% | 6/17 | NA|Manihot_esculenta |
| BGC0002394.2 | 6 | 71.5% | 59.4% | 3/6 | c39|Cryptomeria_japonica |
| BGC0002395.2 | 14 | 75.0% | 67.5% | 8/14 | c17|Oryza_sativa_Japonica_Group |
| BGC0002397.2 | 2 | 84.1% | 74.2% | 2/2 | c17|Capsella_rubella |
| BGC0002398.2 | 3 | 87.1% | 75.8% | 2/3 | NA|Capsella_rubella |
| BGC0002400.2 | 3 | 82.5% | 69.0% | 1/3 | c17|Capsella_rubella |
| BGC0002401.2 | 9 | 84.4% | 61.4% | 2/9 | NA|Sorghum_bicolor |
| BGC0002402.2 | 5 | 79.4% | 73.0% | 1/5 | c72|Tripterygium_wilfordii |
| BGC0002403.2 | 4 | 68.8% | 62.9% | 2/4 | NA|Sorghum_bicolor |
| BGC0002644.2 | 3 | 88.6% | 62.7% | 1/3 | NA|Cryptomeria_japonica |
| BGC0002721.2 | 4 | 73.1% | 64.8% | 2/4 | c1|Sorghum_bicolor |
| BGC0002722.2 | 22 | 100.0% | 90.1% | 13/22 | c57|Solanum_lycopersicum |
| BGC0002723.2 | 2 | 57.2% | 56.9% | 2/2 | c65|Tripterygium_wilfordii |
| BGC0002724.2 | 4 | 57.1% | 53.8% | 1/4 | c69|Tripterygium_wilfordii |

### Stage3 (`dataset_stage3_product_type_v1`, 30838 proteins, 1291 clusters)

| BGC | Proteins | Max similarity | Mean similarity | Whole-cluster coverage | Best-hit training cluster |
|---|---|---|---|---|---|
| BGC0000669.3 | 4 | 91.4% | 73.7% | 2/4 | S3_1171 |
| BGC0000670.4 | 6 | 71.6% | 67.3% | 5/6 | S3_1171 |
| BGC0001313.3 | 30 | 97.7% | 76.2% | 21/30 | S3_1184 |
| BGC0001314.3 | 19 | 88.6% | 70.9% | 4/19 | S3_0697 |
| BGC0001321.3 | 14 | 100.0% | 75.6% | 10/14 | S3_1125 |
| BGC0001324.3 | 14 | 100.0% | 98.3% | 13/14 | S3_1125 |
| BGC0001756.3 | 7 | 75.0% | 62.3% | 4/7 | S3_1187 |
| BGC0001974.2 | 5 | 66.1% | 53.5% | 1/5 | S3_0477 |
| BGC0001997.3 | 14 | 93.6% | 74.7% | 1/14 | S3_1068 |
| BGC0002393.2 | 17 | 100.0% | 63.0% | 3/17 | S3_0483 |
| BGC0002394.2 | 6 | 71.5% | 59.2% | 3/6 | S3_0734 |
| BGC0002395.2 | 14 | 95.7% | 68.8% | 8/14 | S3_1038 |
| BGC0002397.2 | 2 | 67.0% | 62.5% | 1/2 | S3_1187 |
| BGC0002398.2 | 3 | 67.7% | 59.7% | 2/3 | S3_1187 |
| BGC0002400.2 | 3 | 68.2% | 62.2% | 1/3 | S3_1282 |
| BGC0002401.2 | 9 | 95.3% | 61.4% | 2/9 | S3_0436 |
| BGC0002402.2 | 5 | 79.4% | 71.3% | 2/5 | S3_1255 |
| BGC0002403.2 | 4 | 62.5% | 57.0% | 1/4 | S3_0646 |
| BGC0002644.2 | 3 | 54.6% | 49.6% | 1/3 | S3_1068 |
| BGC0002721.2 | 4 | 73.1% | 64.8% | 2/4 | S3_0059 |
| BGC0002722.2 | 22 | 98.6% | 87.8% | 14/22 | S3_1143 |
| BGC0002723.2 | 2 | 57.9% | 57.2% | 1/2 | S3_0483 |
| BGC0002724.2 | 4 | 57.1% | 53.7% | 1/4 | S3_0487 |

## Level Classification

### By maximum similarity across both training sets (max of the two)

- **Data leakage (>95%)**: 8 BGCs
  - BGC0001313.3, BGC0001321.3, BGC0001324.3, BGC0001997.3, BGC0002393.2, BGC0002395.2, BGC0002401.2, BGC0002722.2
- **Elevated homology (80-95%)**: 8 BGCs  — BGC0000669.3, BGC0001314.3, BGC0001756.3, BGC0001974.2, BGC0002397.2, BGC0002398.2, BGC0002400.2, BGC0002644.2
- **Moderate homology (70-80%)**: 4 BGCs  — BGC0000670.4, BGC0002394.2, BGC0002402.2, BGC0002721.2
- **Low homology (<70%)**: 3 BGCs  — BGC0002403.2, BGC0002723.2, BGC0002724.2

### Comparison by training set

| Level | Stage1 | Stage3 |
|---|---|---|
| Data leakage (>95%) | 6 | 7 |
| Elevated homology (80-95%) | 9 | 3 |
| Moderate homology (70-80%) | 5 | 5 |
| Low homology (<70%) | 3 | 8 |

## Conclusions

🚨 **Data leakage**: 8 BGCs have a maximum similarity >95% in at least one training set

  - BGC0001313.3: Stage1=97.7%, Stage3=97.7% | S1 cluster coverage=18/30 S3 cluster coverage=21/30
  - BGC0001321.3: Stage1=100.0%, Stage3=100.0% | S1 cluster coverage=10/14 S3 cluster coverage=10/14
  - BGC0001324.3: Stage1=100.0%, Stage3=100.0% | S1 cluster coverage=13/14 S3 cluster coverage=13/14
  - BGC0001997.3: Stage1=96.2% | S1 cluster coverage=4/14 S3 cluster coverage=1/14
  - BGC0002393.2: Stage1=98.3%, Stage3=100.0% | S1 cluster coverage=6/17 S3 cluster coverage=3/17
  - BGC0002395.2: Stage3=95.7% | S1 cluster coverage=8/14 S3 cluster coverage=8/14
  - BGC0002401.2: Stage3=95.3% | S1 cluster coverage=2/9 S3 cluster coverage=2/9
  - BGC0002722.2: Stage1=100.0%, Stage3=98.6% | S1 cluster coverage=13/22 S3 cluster coverage=14/22

⚠️ **Elevated homology**: 8 BGCs (BGC0000669.3, BGC0001314.3, BGC0001756.3, BGC0001974.2, BGC0002397.2, BGC0002398.2, BGC0002400.2, BGC0002644.2) with maximum similarity 80-95%; evaluation results may be overly optimistic


**Safe test set** (both training sets <70%): 
3 — BGC0002403.2, BGC0002723.2, BGC0002724.2


## Recommendations

- 🚫 **Do not use for generalization evaluation**: predictions for data-leakage BGCs cannot serve as evidence of model generalization ability

- ⚠️ **Stratified reporting required**: results for elevated-homology BGCs (80-95%) must be annotated to avoid inflating the overall metrics

- ✅ **Use preferentially**: low-homology BGCs for evaluating the model's true generalization ability

- 📊 **Comparative analysis**: Stage1 (weakly supervised, ~130K proteins) has broader coverage than Stage3 (product type, 30K), so leakage may be greater

- Plant secondary metabolic enzymes (P450, OSC, glycosyltransferases, etc.) are highly conserved across species; family-level homology (<70%) is a normal biological phenomenon and does not affect test validity


## Detailed Results

Full per-protein alignment results (with both Stage1 and Stage3 columns) are written to `homology_results.csv` by the analysis run; that file is a generated artifact and is not distributed with this repository.

---

## searchBGC (literature-derived) Homology Detection

- **Training set**: `dataset_stage3_product_type_v1` (30838 proteins, 1291 clusters)

- **Test set**: `MibigData/searchBGC/` (4 literature-derived BGCs)

- **Method**: 6-mer inverted index screening + LCS similarity calculation

> Criteria: >95% data leakage; 80-95% elevated homology; 70-80% moderate homology; <70% family-level homology (normal)

> Note: Centella_asiatica has been curated: 42 plastid/mitochondrial housekeeping genes were removed, retaining 35 BGC-related proteins


### Data Curation

| File | Original proteins | After curation | Removed | Notes |
|---|---|---|---|---|
| Centella_asiatica | 77 | 35 | 42 | Removed NADH oxidoreductase (36), cytochrome c oxidase (4), acetyl-CoA carboxylase (1), GAPDH (1) |
| Ar_rugosa_BGC | 8 | 8 | 0 | No curation needed |
| Osativa_MBGC_core6_proteins | 6 | 6 | 0 | No curation needed |
| Pgrisea_withanolide_BGC | 31 | 31 | 0 | No curation needed |


### Overview

| BGC file | Proteins | Max similarity | Mean similarity | Whole-cluster coverage | Best-hit training cluster |
|---|---|---|---|---|---|
| Ar_rugosa_BGC | 8 | 78.4% | 59.4% | 2/8 | S3_1128 |
| Centella_asiatica_cleaned | 35 | 93.8% | 67.7% | 3/35 | S3_0812 |
| Osativa_MBGC_core6_proteins | 6 | 100.0% | 100.0% | 6/6 | S3_1038 |
| Pgrisea_withanolide_BGC | 31 | 100.0% | 67.6% | 6/31 | S3_1143 |

### Level Classification

- **Data leakage (>95%)**: 2  — Osativa_MBGC_core6_proteins, Pgrisea_withanolide_BGC
- **Elevated homology (80-95%)**: 1  — Centella_asiatica_cleaned
- **Moderate homology (70-80%)**: 1  — Ar_rugosa_BGC
- **Low homology (<70%)**: 0  None

### Conclusions

🚨 **Data leakage**: 2 BGCs with maximum similarity >95%

  - Osativa_MBGC_core6_proteins: max=100.0%, cluster coverage=6/6, hit S3_1038
  - Pgrisea_withanolide_BGC: max=100.0%, cluster coverage=6/31, hit S3_1143

⚠️ **Elevated homology**: 1 BGC (Centella_asiatica_cleaned) at 80-95%; results may be overly optimistic


**Safe test set** (<70%): 
None


### Centella Before/After Curation Comparison

| Metric | Before curation (77 proteins) | After curation (35 proteins) |
|---|---|---|
| Max similarity | 93.8% | See table above |
| Non-BGC gene proportion | 56% | 0% |
| Notes | Contained many plastid/mitochondrial genes | Retains only BGC proteins such as triterpene synthases and glycosyltransferases |

> Per-protein alignment details are written to `searchBGC_homology.csv` by the analysis run; that file is a generated artifact and is not distributed with this repository.
