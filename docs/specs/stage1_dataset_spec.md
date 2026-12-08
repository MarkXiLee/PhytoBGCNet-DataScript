# Stage 1 Model Dataset Construction Specification

## 1. Objective

This dataset is used to train the stage 1 protein sequence classification model, which determines whether a plant protein is a member gene of a plant biosynthetic gene cluster (Plant BGC).

The model at this stage uses only the protein sequence itself as input; it does not use genome coordinates, GFF3, synteny, or graph structure information.

The model output is a three-class classification:

- `non-bgc`: an ordinary gene that does not belong to a plant BGC
- `biosynthetic`: a core biosynthetic gene in a plant BGC
- `other`: other member genes in a plant BGC, such as modification, regulatory, transport, or accessory-related genes

---

## 2. Dataset Design Principles

### 2.1 General Principles

- The dataset serves the "stage 1 model", so all rules are designed around "improving protein sequence-level discriminative ability"
- Prefer reducing the number of samples over introducing large numbers of samples with ambiguous boundaries or unreliable labels
- Random splitting by gene is not allowed when constructing the training, validation, and test sets
- It is mandatory to prevent the same BGC, the same species, or highly similar sequences from leaking into different data subsets
- The `other` class must be defined conservatively; otherwise model precision will drop significantly
- Negative samples must not rely solely on random sampling; they must include hard negatives

### 2.2 Problems Not Addressed at This Stage

- Not responsible for recovering complete BGC boundaries
- Not responsible for joining gene clusters based on physical distance
- Not responsible for predicting graph structure relationships between candidate genes
- "Adjacent to a BGC" is not automatically treated as "belonging to a BGC"

These problems are handled by the subsequent GNN or cluster-level models.

---

## 3. Label Definitions

## 3.1 `biosynthetic`

Defined as core biosynthetic genes in plant BGCs that directly participate in natural product backbone synthesis, key modifications, or determine the structural characteristics of the product.

Inclusion criteria:

- There is clear literature, database, or manually curated evidence supporting it as a BGC core member
- The gene function directly participates in metabolite production
- It plays an irreplaceable or clearly defined functional role in that BGC

Typical examples:

- terpene synthase
- cytochrome P450
- glycosyltransferase
- methyltransferase
- acyltransferase
- oxidoreductase
- scaffold-forming enzyme

Notes:

- If a gene is only "possibly involved" but lacks sufficient evidence, it should not be labeled directly as `biosynthetic`
- If the literature explicitly marks it as a cluster core gene, it should be included preferentially

## 3.2 `other`

Defined as genes located inside a known plant BGC, with strong evidence supporting them as functional members of that BGC, but that are not core biosynthetic genes.

Inclusion criteria — at least one must be met:

- The literature explicitly regards it as a member of that BGC
- Functional experiments show that it affects the yield, structure, or regulation of the target metabolite
- There is strong evidence of co-expression, co-inheritance, co-deletion, or functional dependence with core genes
- It is defined as an accessory member of that BGC in high-quality manual curation

Common types:

- transporter
- regulator
- accessory enzyme
- tailoring-related support gene
- cofactor-related associated gene

Restriction rules:

- A gene cannot be automatically labeled `other` merely because it is "within the cluster boundary"
- A gene cannot be automatically labeled `other` merely because it is "close to core genes"
- Adjacent genes with ambiguous boundaries or insufficient evidence must not be placed directly into `other`

## 3.3 `non-bgc`

Defined as genes known not to belong to a plant BGC.

Sources include:

- Ordinary genes in complete plant proteomes that are not within any known BGC region
- Genes similar to BGC-related families but known not to belong to a BGC
- False positive genes in external species that were misclassified with high scores by the model and manually confirmed not to belong to a BGC

Notes:

- `non-bgc` must contain both random negatives and hard negatives
- It cannot rely solely on large numbers of random negatives to pad the count

## 3.4 `uncertain`

Defined as samples that cannot be reliably assigned to any of the three classes above.

Rules:

- `uncertain` does not participate in the first-version model training
- Store separately, for later manual review or for semi-supervised/weakly supervised analysis
- Any sample whose label is clearly disputed should preferentially be placed into `uncertain`

---

## 4. Data Source Rules

Allowed data sources:

- MIBiG or equivalent high-quality BGC databases
- Known plant BGCs from high-quality literature
- Manually curated plant BGC lists
- Complete plant proteome data
- Hard negatives from proteomes of external species

Every positive sample must be traceable to the following information:

- `species`
- `genome_accession`
- `cluster_id`
- `protein_id`
- `gene_type`
- `evidence_source`

Disallowed sources:

- Manually guessed labels with no evidence source at all
- Large numbers of `other` samples labeled automatically based solely on positional proximity
- Records with unclear sources, incomplete sequences, or severe annotation conflicts

---

## 5. Positive Sample Construction Rules

## 5.1 Positive Sample Admission Criteria

Positive samples must come from known plant BGCs.

Each positive sample should contain at least:

- Protein sequence
- Protein ID
- The species it belongs to
- The BGC ID it belongs to
- Label `biosynthetic` or `other`
- Evidence level
- Source description

## 5.2 `biosynthetic` Admission Rules

The following samples should be included preferentially:

- Core enzymes explicitly validated by literature
- Genes explicitly annotated as biosynthetic core in databases
- Core functional proteins repeatedly confirmed across multiple sources

The following samples should be handled with caution:

- Enzymes classified solely on the basis of putative function
- Genes without direct functional evidence but suspected to be core members

## 5.3 `other` Admission Rules

The `other` class must be tightened; the following rules are recommended:

- High-evidence `other`: can enter the training set directly
- Medium-evidence `other`: can enter the training set, but the evidence level must be recorded
- Low-evidence `other`: goes into `uncertain` and does not participate in the first-version training

If a BGC only has clear evidence for core genes while the remaining members are unclear:

- Keep only `biosynthetic`
- Do not forcibly fill in `other`

## 5.4 Isoform Handling Rules

When there are multiple transcripts for the same gene locus:

- By default keep only one representative protein
- Preferentially choose the protein directly used in the literature
- If the literature does not specify, preferentially choose the primary transcript or the longest reliable transcript
- It is not allowed to use multiple highly similar isoforms of the same locus all as independent training samples

---

## 6. Negative Sample Construction Rules

## 6.1 Negative Sample Categories

Negative samples fall into three categories:

- `random negatives`
- `family-matched hard negatives`
- `external hard negatives`

All three categories should be retained.

## 6.2 Random Negatives

Definition:

- Come from complete plant proteomes
- Do not belong to any known BGC
- Are far enough from the boundaries of known BGCs

Recommended filtering conditions:

- Not within any known BGC region
- Not within the immediate upstream/downstream neighborhood of a known BGC
- No direct manually supported relationship with known BGC core members

It is recommended to define the neighborhood exclusion range conservatively, for example:

- Exclude within `10` genes upstream or downstream of a known BGC
- Or exclude the proteins corresponding to the region within `50 kb` upstream or downstream of a known BGC

## 6.3 Same-Family Hard Negatives

Definition:

- Similar to BGC genes functionally, structurally, or by family
- But known not to belong to a BGC

Families recommended for prioritized collection:

- CYP
- UGT
- methyltransferase
- acyltransferase
- oxidoreductase
- transferase
- transporter
- transcription factor
- terpene-related enzyme
- membrane-associated enzyme

Purpose:

- Improve model precision
- Reduce false positives that "look like BGC but actually are not"

## 6.4 External Hard Negatives

Definition:

- Come from plant species unrelated to the training positive samples
- Predicted as `biosynthetic` or `other` with high scores by the old model
- Genes that, after manual inspection, do not belong to a known or credible BGC

Rules:

- Such samples should be individually marked `is_hard_negative = 1`
- They are one of the most important negative sample sources for improving model precision later

---

## 7. Data Cleaning Rules

The following samples are removed by default:

- Obviously incorrect or incomplete protein sequences
- Protein fragments with sequences that are too short, e.g. `< 80 aa`
- Sequences containing many unknown amino acid characters, such as many `X`
- Samples with severe annotation conflicts
- Samples whose source species or protein ID cannot be determined
- Samples that simultaneously carry multiple mutually contradictory labels
- Samples with insufficient evidence that were forcibly labeled `other`

The following samples are recommended to enter `uncertain`:

- Adjacent genes in BGCs with ambiguous boundaries
- Accessory genes that are suspected to be related but have insufficient evidence
- Suspicious samples with unclear function within the same family

---

## 8. Deduplication and Redundancy Removal Rules

## 8.1 Basic Principles

Sequence redundancy removal must be performed to avoid the model learning "duplicate sequence memorization".

## 8.2 Redundancy Removal Requirements

- For duplicate proteins from the same species, the same BGC, and the same locus, keep only one representative
- Highly similar sequences should be clustered and then de-duplicated
- `90%` or `95%` identity is recommended for preliminary clustering
- High-similarity leakage between the training, validation, and test sets is not allowed

## 8.3 Leakage Control

The following situations must be prevented:

- Different members of the same BGC being split into different data subsets
- The same class of known BGC from the same species appearing in both the training set and the external test set
- Highly similar proteins being distributed across sets, inflating test results

---

## 9. Data Split Rules

## 9.1 General Requirements

Random splitting by single gene is not allowed.

Recommended priority:

- First priority: split by `species`
- Second priority: split by `cluster`

## 9.2 Species-Level Split

Recommended approach:

- `train`, `val`, `test` are partitioned by species
- A single species may appear in only one set

Advantages:

- Closest to the real generalization scenario
- Avoids same-species leakage
- Better evaluates the model's cross-species discriminative ability

## 9.3 Cluster-Level Split

If the number of species with known plant BGCs is insufficient, a cluster-level split can be used:

- All members of the same BGC must enter the same set as a whole
- The same `cluster_id` is not allowed to appear across the training and test sets

## 9.4 External Test Set

It is recommended to additionally reserve an `external_test`:

- Does not participate in hyperparameter tuning at all
- Comes from external plant species unrelated to the training positive samples
- Used to finally report the generalization performance of the model

---

## 10. Class Ratio Rules

It is recommended to keep the negative-to-positive ratio of the initial dataset within a reasonable range.

Recommended range:

- `non-bgc : (biosynthetic + other) = 2:1` to `4:1`

Recommendations:

- At least `30%` of negative samples should come from hard negatives
- If precision is insufficient, increase hard negatives first rather than continuing to pile up random negatives
- If `other` label noise is large, the proportion of `other` can be reduced appropriately to improve label purity

---

## 11. Long Sequence Handling Rules

The model at this stage is based on protein language models such as ESM-2, which have a maximum length limit.

Rules:

- The dataset must retain the original full-length protein sequence
- At the same time record the length actually used in training
- Truncation of overlong proteins must be traceable

Recommended fields to retain:

- `length_full`
- `length_used`
- `is_truncated`

Not recommended:

- Keeping only the truncated sequence and losing the original full-length information
- Truncating directly without any record

Recommended strategies:

- Use a uniform maximum length during training
- Later support `center crop`, `multi-crop`, or other more robust long-sequence inference strategies

---

## 12. Metadata Specification

Each sample should contain at least the following fields:

```csv
protein_id,gene_id,species,genome_accession,cluster_id,label,evidence_level,source_db,is_hard_negative,sequence,length_full,length_used,is_truncated,split
```

Field descriptions:

- `protein_id`: protein ID
- `gene_id`: gene ID, may be empty
- `species`: species name
- `genome_accession`: genome accession
- `cluster_id`: the BGC ID it belongs to; may be `NA` for negative samples
- `label`: `non-bgc` / `biosynthetic` / `other`
- `evidence_level`: `high` / `medium` / `low`
- `source_db`: e.g. `MIBiG` / `literature` / `manual`
- `is_hard_negative`: `0` or `1`
- `sequence`: protein sequence
- `length_full`: original length
- `length_used`: length used during training
- `is_truncated`: `0` or `1`
- `split`: `train` / `val` / `test` / `external_test` / `uncertain`

---

## 13. FASTA Header Format Specification

The recommended unified FASTA header format is as follows:

```text
>protein_id|gene_id|species|genome_accession|cluster_id|label|evidence_level|source_db
```

Example:

```text
>NP_199609.1|AT5G47980|Arabidopsis_thaliana|GCF_000001735.4|BGC0000670|biosynthetic|high|MIBiG
>NP_001030613.1|NA|Arabidopsis_thaliana|GCF_000001735.4|NA|non-bgc|high|proteome_random
```

Requirements:

- The order of all fields is fixed
- The number of fields must not be changed arbitrarily
- Missing information is uniformly written as `NA`

---

## 14. Recommended Directory Structure

```text
dataset_stage1/
  raw/
    positive_high_confidence.fasta
    negative_random.fasta
    negative_hard.fasta
    uncertain.fasta
    metadata_raw.csv
  intermediate/
    deduplicated.csv
    clustered_identity90.csv
    filtered_metadata.csv
  processed/
    train.csv
    val.csv
    test.csv
    external_test.csv
    uncertain.csv
  docs/
    labeling_notes.md
    source_references.md
```

Description:

- `raw/` stores the original collection results
- `intermediate/` stores intermediate results such as redundancy removal, filtering, and clustering
- `processed/` stores the final modeling input data
- `docs/` stores manual annotation notes and evidence sources

---

## 15. Recommended Sample Admission Strategy

## 15.1 First-Version Training Set

The first-version training set should follow the principle of "few but accurate":

- `biosynthetic`: include all high-confidence samples preferentially
- `other`: include only high-confidence and medium-confidence samples
- `non-bgc`: combine random negatives with hard negatives
- `uncertain`: none of them enter the training set

## 15.2 Second and Subsequent Versions

Subsequent versions can be expanded gradually:

- Add high-quality `other`
- Add external hard negatives
- Expand to more species
- Introduce uncertain samples after manual review

---

## 16. Data Quality Checklist

Before generating the final `train.csv / val.csv / test.csv`, the following checks must be completed:

- Whether any empty sequences exist
- Whether any duplicate protein IDs exist
- Whether the same protein has multiple conflicting labels
- Whether cluster leakage exists between train/test
- Whether species leakage exists between train/test
- Whether highly similar sequences leak across sets
- Whether `other` is mixed with a large number of low-evidence samples
- Whether hard negatives account for a reasonable proportion of negative samples
- Whether truncation information is recorded for long sequences
- Whether the external test set is completely independent

---

## 17. Explicitly Prohibited Practices

The following practices are prohibited:

- Randomly splitting train/val/test by gene
- Treating "close to a BGC" directly as `other`
- Training directly without redundancy removal
- Training with known BGCs from a species and then using the whole proteome of the same species as the main generalization conclusion
- Using multiple isoforms all as independent positive samples to pad the count
- Masking the shortage of hard negatives with large numbers of random negatives
- Mixing low-confidence and high-confidence samples together without marking them

---

## 18. Recommended Construction Workflow

It is recommended to build the stage 1 model dataset with the following workflow:

1. Collect high-quality known plant BGCs
2. Curate the core members and label them `biosynthetic`
3. Keep only accessory members supported by evidence and label them `other`
4. Collect random negatives far from known BGCs
5. Collect same-family hard negatives
6. Run the old model on external species to mine hard negatives
7. Deduplicate, remove redundancy, and filter low-quality sequences
8. Split the dataset by `species` or `cluster`
9. Generate standardized `metadata.csv`
10. Export the final `train.csv / val.csv / test.csv / external_test.csv`

---

## 19. Final Goal

A high-quality stage 1 training dataset should satisfy the following characteristics:

- Clear label definitions
- High confidence in `biosynthetic`
- `other` is conservative and supported by sufficient evidence
- `non-bgc` contains both random negatives and hard negatives
- No obvious leakage between data subsets
- Able to support subsequent threshold optimization, hard negative mining, and cross-species generalization evaluation

The goal of this dataset is not to be as "large" as possible, but to be as "clean, interpretable, and generalizable" as possible.

---