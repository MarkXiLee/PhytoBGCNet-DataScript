# Stage 3 Model Training Dataset Specification

## 1. Objective

This dataset is used to train the Stage 3 cluster-level product classification model, which predicts the likely natural product type of a complete plant BGC that has been output by the Stage 2 model and assembled.

Unlike the models of the first two stages:

- Stage 1 model: takes a single protein sequence as input and outputs `non-bgc / biosynthetic / other`
- Stage 2 model: takes a gene graph with genomic coordinates and neighbourhood structure as input and outputs whether a single gene belongs to a complete BGC region
- Stage 3 model: takes the set of protein sequences within one complete BGC as input and outputs the product type label of that BGC

This stage plans to use a `Transformer + ESM-2` architecture, so the training dataset must be organised around "BGC-level samples"; single-gene tables or node-level graph data can no longer be used as direct input.

---

## 2. Dataset Design Principles

### 2.1 General Principles

- The dataset serves the "Stage 3 model"; all rules are designed around "improving the ability to discriminate product types from complete BGCs"
- One training sample must correspond to one complete BGC, not a single protein or a single gene node
- Prefer reducing the number of samples over introducing BGCs with ambiguous product type labels, unclear boundaries or insufficient evidence
- Randomly splitting the training, validation and test sets by protein is not allowed
- Leakage of the same BGC, the same species, the same family or highly similar core enzymes into different data subsets must be prevented
- Prefer coarse-grained, stable product type classification; predicting overly specific compound names directly in the first version is not recommended
- The original FAA sequences must be retained; any truncation, cropping or sampling must be traceable

### 2.2 Issues Not Addressed at This Stage

- Not responsible for re-judging whether a single gene belongs to a BGC
- Not responsible for recovering BGC boundaries
- Not responsible for re-assembling complete BGCs
- Does not directly predict exact compound structures, SMILES or specific molecule names
- Does not automatically equate "contains a certain enzyme family" with "belongs to a certain product type"

These issues should be handled separately by the Stage 2 model, manual curation or subsequent finer-grained structure prediction models.

---

## 3. Basic Sample Unit

The basic sample unit of the Stage 3 model is:

> One complete plant BGC that has been assembled and confirmed by manual or database evidence.

Each sample should contain at least three parts of information:

1. BGC-level label information
2. FAA sequences of all proteins within the BGC
3. Metadata and label evidence corresponding to that BGC

The recommended organisation is:

- `one BGC = one sample_id`
- `one BGC = one .faa file`
- `one BGC = one metadata / labels record`

Mixing multiple BGCs into the same FAA file and splitting them later with a script is not recommended.

---

## 4. Label Definitions

## 4.1 Task Definition

The supervised task of the Stage 3 model is:

> Given the set of protein sequences of one complete plant BGC, predict its major product type.

**Single-label cluster-level classification** is recommended as the first-version task.

If it is later found that one BGC corresponds to multiple stable product classes, the task can be extended to multi-label learning.

## 4.2 Recommended Level-1 Labels

Coarse-grained level-1 labels are recommended for the first version, for example:

```text
terpenoid
alkaloid
polyketide
peptide
phenylpropanoid
flavonoid
steroid
hybrid
other
unknown
```

Notes:

- `hybrid`: BGCs that simultaneously have two or more distinct biosynthetic logics
- `other`: not suitable for the mainstream classes, but with a product type supported by relatively strong evidence
- `unknown`: the product type is unreliable or only putative, and should not enter the first-version supervised training set

## 4.3 Recommended Level-2 Labels

If the sample size is sufficient later, level-2 labels can be added, for example:

```text
triterpenoid
diterpenoid
sesquiterpenoid
monoterpenoid
steroidal_glycoside
benzoxazinoid
cyanogenic_glycoside
```

Rules:

- First-version training prioritises stable level-1 labels
- Level-2 labels can be stored in the dataset, but the first-version model is not required to train level-2 classification directly
- If the number of samples for a level-2 label is too small, it should first be stored as an analysis field

## 4.4 Label Admission Principles

Only BGCs meeting at least one of the following conditions are recommended for inclusion in the training set:

- The product type of the BGC has been explicitly reported in the literature
- The database already provides a reliable product class annotation
- Functional experiments, metabolomics or genetic evidence support its product classification
- After high-quality manual curation it can be stably mapped to a major product class

Data that should not be directly included in training:

- BGCs with only a "putative product type" and no clear evidence
- Samples with clear BGC boundaries but an unclear product type
- Samples where one BGC corresponds to multiple mutually conflicting label sources that cannot be adjudicated

These samples are recommended to be marked as `uncertain` or `unknown` and stored separately.

---

## 5. Positive Sample Construction Rules

## 5.1 Positive Sample Admission Criteria

Each positive sample must come from a known or high-confidence plant BGC and contain at least:

- `sample_id`
- `cluster_id`
- `species`
- `genome_accession`
- `product_label_level1`
- `evidence_level`
- `source_db` or a literature source
- The complete FAA sequence set of that BGC

## 5.2 Boundary Requirements for Input BGCs

The Stage 3 model directly depends on the Stage 2 output or on manually curated complete BGCs, so the following must be guaranteed:

- The input FAA corresponds to a complete BGC, not a partial fragment
- The order of member genes within the BGC is clear
- No upstream or downstream background genes that clearly do not belong to the cluster are mixed in
- No key core enzymes or major tailoring enzymes are missed

If the boundary of a BGC is still ambiguous:

- It is not recommended to enter the first-version training set directly
- It may enter the `uncertain` set for subsequent review

## 5.3 Keep Only One Representative Cluster Version

If multiple nearly identical assembly versions, annotation versions or isoform versions exist for the same known BGC:

- By default only one representative version is kept in the training set
- Prefer the version directly used in the literature
- If none is explicitly specified, prefer the version with the clearest boundaries, the most complete members and the most consistent annotation

Treating multiple near-duplicate versions of the same cluster as independent samples to inflate the count is not allowed.

---

## 6. Input File Specification

## 6.1 FAA File Organisation

One independent FAA file per BGC is recommended:

```text
sample_id.faa
```

For example:

```text
BGC0001.faa
BGC0002.faa
BGC0003.faa
```

Each FAA file contains all protein sequences of that BGC, and the order should match the actual arrangement of the genes in the BGC.

## 6.2 FASTA Header Format Specification

The recommended uniform format is as follows:

```text
>sample_id|protein_id|gene_id|gene_order|strand|gene_type|pfam|species|cluster_id
```

Example:

```text
>BGC0001|XP_001234567.1|AT5G12345|1|+|core|PF01397;PF03936|Arabidopsis_thaliana|BGC0001
MST...
>BGC0001|XP_001234568.1|AT5G12346|2|-|tailoring|PF00067|Arabidopsis_thaliana|BGC0001
MTA...
```

Requirements:

- The order of all fields is fixed
- Missing information is uniformly written as `NA`
- `gene_order` must be the actual order within the BGC
- Proteins from other BGCs are not allowed within the same FAA file
- `sample_id` must match the FAA file name

## 6.3 Required and Recommended Fields

The recommended fields in the FAA header are as follows:

| Field | Required | Description |
|---|---:|---|
| `sample_id` | Required | Unique ID of the BGC sample |
| `protein_id` | Required | Unique protein ID |
| `gene_id` | Recommended | Gene ID |
| `gene_order` | Required | Order within the BGC |
| `strand` | Recommended | `+` or `-` |
| `gene_type` | Recommended | `core / tailoring / regulator / transporter / accessory / unknown` |
| `pfam` | Recommended | Pfam or domain annotation |
| `species` | Strongly recommended | Species name |
| `cluster_id` | Strongly recommended | Real BGC identifier |

---

## 7. Label File and Metadata Specification

A single main table `metadata.csv` is recommended to manage all BGC samples.

Each row corresponds to one BGC sample, not one protein.

Recommended fields:

```csv
sample_id,cluster_id,species,genome_accession,contig_id,bgc_start,bgc_end,product_label_level1,product_label_level2,label_mode,evidence_level,source_db,source_ref,protein_count,core_protein_count,max_protein_len,total_aa_length,stage2_source_file,stage2_model_version,split,notes
```

Field descriptions:

- `sample_id`: unique sample ID, matching the FAA file name
- `cluster_id`: real or curated BGC identifier
- `species`: species name
- `genome_accession`: genome accession
- `contig_id`: the contig or chromosome ID it is located on
- `bgc_start` / `bgc_end`: BGC boundary coordinates
- `product_label_level1`: level-1 product label
- `product_label_level2`: level-2 product label, may be `NA`
- `label_mode`: `single_label` / `multi_label`
- `evidence_level`: `high` / `medium` / `low`
- `source_db`: such as `MIBiG` / `literature` / `manual`
- `source_ref`: literature DOI, PMID or internal identifier
- `protein_count`: number of proteins within the BGC
- `core_protein_count`: number of core enzymes
- `max_protein_len`: length of the longest protein
- `total_aa_length`: total amino acid length of all proteins
- `stage2_source_file`: the file derived from the Stage 2 output, such as `predicted_complete_bgcs.csv`
- `stage2_model_version`: Stage 2 model version
- `split`: `train` / `val` / `test` / `external_test` / `uncertain`
- `notes`: supplementary notes

If a multi-label task is adopted, the following can be added:

```csv
product_labels_multihot
```

For example:

```text
terpenoid;glycosylated
```

However, the first version is still recommended to prioritise single-label training with `product_label_level1`.

---

## 8. Input Requirements for Transformer + ESM-2

## 8.1 Input Level

The Stage 3 model should not concatenate the entire BGC directly into one ultra-long amino acid sequence and feed it into ESM-2.

A more reasonable approach is:

1. Encode each protein within the BGC separately
2. Use ESM-2 to extract the embedding of each protein
3. Arrange the protein embeddings into a BGC sequence by `gene_order`
4. Then use a Transformer for BGC-level aggregation and classification

Therefore, the dataset must explicitly retain:

- The protein order within the BGC
- The independent sequence of each protein
- The number of proteins in each BGC

## 8.2 Sequence Length Recording

Because ESM-2 has a maximum input length limit, the following fields must be retained:

- `length_full`
- `length_used`
- `is_truncated`

If this information is not placed in the FAA header, it must be stored in a protein-level supplementary table.

A protein-level index table `proteins.csv` is recommended:

```csv
sample_id,protein_id,gene_id,gene_order,strand,gene_type,pfam,sequence,length_full,length_used,is_truncated
```

Notes:

- `sequence` is the original protein sequence or the normalised valid sequence
- `length_full` is the original length
- `length_used` is the actual input length for ESM-2
- `is_truncated` is `0/1`

## 8.3 Maximum Protein Count and Padding

Because the number of proteins differs greatly between BGCs, it is recommended to record the following in the metadata:

- `protein_count`
- `effective_protein_count`
- `is_padded`

Rules:

- A fixed maximum protein count can be set during training
- BGCs exceeding the upper limit must explicitly record the cropping strategy
- BGCs below the upper limit should use padding and retain the attention mask

Recommended fields to retain:

- `protein_crop_strategy`: such as `keep_all` / `head_tail` / `core_first` / `confidence_ranked`
- `protein_max_count_used`

---

## 9. Data Cleaning Rules

The following samples are removed by default or moved to `uncertain`:

- The FAA file is empty
- No core enzyme within the BGC and the product type cannot be confirmed
- Key protein sequences are missing
- Multiple mutually conflicting product labels exist for the same BGC
- The BGC boundary is clearly wrong or inconsistent with the literature
- The same protein ID is duplicated and isoforms cannot be distinguished
- The sequence contains many illegal characters
- Samples whose product label was assigned based only on speculation

Protein-level cleaning rules:

- Remove the trailing `*`
- Unify the strategy for handling illegal characters
- Proteins containing many `X` should be flagged separately
- Very short protein fragments should be included with caution
- By default only the representative protein is kept for multiple isoforms at the same gene locus

The following quality fields are recommended to be retained:

- `contains_many_X`
- `missing_core_gene`
- `boundary_confidence`
- `label_conflict`

---

## 10. Deduplication and Redundancy Removal Rules

## 10.1 Basic Principles

BGC-level redundancy removal must be performed to avoid the model learning "duplicate cluster memorisation".

## 10.2 Redundancy Removal Requirements

- Only one representative is kept among duplicate versions of the same known BGC in the same species
- Highly similar BGCs that differ only slightly in boundaries should not appear repeatedly across sets
- Near-duplicate clusters containing highly similar core enzyme combinations should be clustered and then assigned to sets as a whole
- Different assembly versions of the same BGC are not allowed to enter the training set and the test set separately

## 10.3 Leakage Control

The following situations must be prevented:

- The same `cluster_id` appearing across sets
- Homologous near-duplicate BGCs within the same species being split into different sets
- Highly similar core enzyme sequences across sets inflating the test results
- Leakage across sets of multiple manual versions of the same cluster from the same publication

If conditions allow, it is recommended to add:

- Core enzyme sequence cluster ID
- BGC family cluster ID
- Homologous cluster family identifier

---

## 11. Data Split Rules

## 11.1 General Requirements

Random splitting by protein is not allowed.

Stage 3 must be split at the **BGC sample level**.

Recommended priority:

1. Split by `species`
2. Split by `genome_accession`
3. Split by `cluster_id`
4. Split by BGC family or core enzyme homologous cluster

## 11.2 Species-Level Split

Ideal approach:

- `train`, `val` and `test` are partitioned by species
- The same species appears in only one set

Advantages:

- Closest to a real generalisation scenario
- Avoids same-species leakage
- Better tests the ability to discriminate product types across species

## 11.3 Cluster-Level Split

If there are too few species with known plant BGCs, a cluster-level split can be used:

- All files and records of the same `cluster_id` must enter the same set as a whole
- It is not allowed for the FAA of a BGC to be in the training set while its metadata is in the test set

## 11.4 External Test Set

It is recommended to retain `external_test`:

- Completely excluded from hyperparameter tuning
- Derived from plant taxa not used in training or from newly curated literature
- Used to report generalisation performance finally

Recommended proportions:

| Subset | Proportion |
|---|---:|
| train | 70% |
| val | 15% |
| test | 15% |
| external_test | Kept separately |

---

## 12. Class Proportions and Label Balance

Stage 3 is usually BGC-level multi-class classification, and a common problem is extreme class imbalance.

Recommendations:

- The first version should first ensure that every major class has at least a basic number of trainable samples
- If some labels have very few samples, they can first be merged into the parent class
- It is not recommended to keep too many fine classes that appear only 1 to 2 times in the first version
- Class weights or focal loss can be used during model training, but the loss function cannot be relied upon entirely to solve label sparsity

Recommended practice:

- Balance the level-1 labels first
- Retain level-2 labels only as analysis fields
- Use `hybrid` and `other` conservatively
- `unknown` does not enter the supervised training set

---

## 13. Recommended Field List

## 13.1 Recommended Fields for the BGC-Level Main Table

```text
sample_id
cluster_id
species
genome_accession
contig_id
bgc_start
bgc_end
product_label_level1
product_label_level2
label_mode
evidence_level
source_db
source_ref
protein_count
core_protein_count
max_protein_len
total_aa_length
stage2_source_file
stage2_model_version
split
notes
```

## 13.2 Recommended Fields for the Protein-Level Supplementary Table

```text
sample_id
protein_id
gene_id
gene_order
strand
gene_type
pfam
sequence
length_full
length_used
is_truncated
```

## 13.3 Current Minimum Viable Fields

If a minimum trainable version is built first, at least the following are needed:

### BGC-Level Main Table

```text
sample_id,cluster_id,species,product_label_level1,protein_count,split
```

### FAA Files

- One `.faa` per `sample_id`
- Each sequence can be matched to at least `protein_id` and `gene_order`

However, this is only the minimum viable version, not the recommended complete version.

---

## 14. Quality Control Checklist

Before generating the final training set, the following checks must be completed:

- Whether every `sample_id` has one and only one FAA file
- Whether the FAA file name is exactly consistent with the `sample_id` in `metadata.csv`
- Whether every sample has a definite `product_label_level1`
- Whether multiple conflicting labels exist for the same BGC
- Whether species leakage exists between train/test
- Whether cluster leakage exists between train/test
- Whether highly similar core enzymes leak across sets
- Whether incomplete clusters missing key core enzymes exist
- Whether long protein truncation information has been recorded
- Whether the maximum protein count cropping strategy has been recorded
- Whether `unknown` and `uncertain` have been wrongly mixed into the training set

---

## 15. Explicitly Prohibited Practices

The following practices are prohibited:

- Randomly partitioning train/val/test by protein
- Splitting one complete BGC into multiple sub-fragments as independent labelled samples
- Simply concatenating all proteins of an entire BGC into one ultra-long sequence without recording boundaries
- Training directly without redundancy removal
- Putting near-duplicate BGCs into both the training set and the test set
- Forcibly assigning samples with an unclear product type to a major class
- Automatically assigning a product label based only on a core enzyme family name without verifying the evidence
- Directly using all low-confidence Stage 2 assembly results as supervised positive samples

---

## 16. Recommended Directory Structure

```text
dataset_stage3_transformer_esm2/
├── raw/
│   ├── predicted_complete_bgcs.csv
│   ├── known_bgcs_metadata.csv
│   ├── source_references.tsv
│   └── faa_by_cluster/
├── intermediate/
│   ├── metadata_raw.csv
│   ├── proteins_raw.csv
│   ├── deduplicated_clusters.csv
│   ├── filtered_metadata.csv
│   └── family_cluster_map.csv
├── processed/
│   ├── metadata.csv
│   ├── proteins.csv
│   ├── train.csv
│   ├── val.csv
│   ├── test.csv
│   ├── external_test.csv
│   ├── uncertain.csv
│   └── faa/
├── embeddings/
│   ├── esm2_token_cache/
│   └── esm2_protein_embeddings/
└── docs/
    ├── labeling_notes.md
    ├── source_references.md
    └── dataset_statistics.md
```

Notes:

- `raw/` stores the Stage 2 output and the original curation results
- `intermediate/` stores intermediate results such as cleaning, redundancy removal and family clustering
- `processed/` stores the final training input
- `embeddings/` can cache ESM-2 precomputed results
- `docs/` stores manual labelling notes and evidence sources

---

## 17. Recommended Construction Workflow

It is recommended to build the Stage 3 model dataset following this workflow:

1. Screen complete BGC candidates from `predicted_complete_bgcs.csv` and the manual curation results
2. Determine a unique `sample_id` for each BGC
3. Extract all protein FAA sequences of that BGC and save them in gene order
4. Curate the level-1 product labels and evidence sources
5. Remove samples with unclear boundaries, conflicting labels or severe incompleteness
6. Perform BGC-level redundancy removal and homologous family clustering
7. Split the dataset according to the `species / cluster / family` rules
8. Generate `metadata.csv` and `proteins.csv`
9. Check the consistency among FAA, metadata and labels
10. Export the final `train / val / test / external_test / uncertain`

---

## 18. Final Goal

A high-quality Stage 3 training dataset should satisfy the following characteristics:

- Every sample is a complete, traceable plant BGC
- Product labels are stable and supported by sufficient evidence
- FAA sequences, protein order and sample metadata are consistent
- There is no obvious species, cluster or homology leakage between data subsets
- It can directly support BGC-level modelling with `Transformer + ESM-2`
- It can later be extended to hierarchical classification, multi-label learning and finer-grained product prediction

The goal of this dataset is not to blindly expand the number of samples, but to first guarantee:

- Trustworthy labels
- Trustworthy boundaries
- Trustworthy order
- Trustworthy generalisation evaluation

---
