# dataset_stage1_weak_supervised_v2

This version is the official Stage 1 weakly supervised training set for plant BGC protein three-class classification, built from the updated local `plantiSMASH` results.

## Dataset Positioning

- Task: protein sequence-level three-class classification
- Labels: `non-bgc` / `biosynthetic` / `other`
- Source: plantiSMASH results and the corresponding complete proteomes in the local `plantismashList/`
- Purpose: full training, validation, testing and external testing
- Version focus: re-clarifying the label semantics; unknown, neighbouring, regulatory, transport, tailoring or accessory proteins within a cluster all go into `other`

## v2 Label Semantics

| Label | Meaning |
|---|---|
| `biosynthetic` | Core catalytic enzymes within a BGC, such as TPS, P450, transferase, oxidase, oxidoreductase, monooxygenase, dioxygenase, etc. |
| `other` | Neighbouring, regulatory, transport, unknown, tailoring or accessory proteins within a BGC |
| `non-bgc` | Ordinary background proteins, including out-of-cluster hard negatives that are putative positives but are currently not used as positives |

## File Structure

```text
dataset_stage1_weak_supervised_v2/
  raw/
    metadata_raw.csv
    positive_high_confidence.fasta
    negative_random.fasta
    negative_hard.fasta
    uncertain.fasta
  intermediate/
    filtered_metadata.csv
    deduplicated.csv
    clustered_identity90.csv
  processed/
    train.csv
    val.csv
    test.csv
    external_test.csv
    uncertain.csv
  docs/
    labeling_notes.md
    source_references.md
    manual_curation_template.csv
  VERSION_INFO.md
```

## Official Modelling Files

Prefer the CSVs under `processed/`:

| File | Purpose |
|---|---|
| `processed/train.csv` | Training set |
| `processed/val.csv` | Validation set |
| `processed/test.csv` | Test set |
| `processed/external_test.csv` | External test set |
| `processed/uncertain.csv` | Low-confidence or quality-control-failed samples not used for training for now |

## Current Scale

| split | Total | non-bgc | biosynthetic | other |
|---|---:|---:|---:|---:|
| train | 122951 | 92240 | 8784 | 21927 |
| val | 3975 | 2818 | 299 | 858 |
| test | 3710 | 2824 | 263 | 623 |
| external_test | 2288 | 1811 | 212 | 265 |
| uncertain | 240 | 0 | 25 | 215 |

Total official training data: 132924

Official positive samples: 33231

Official negative samples: 99693

## FASTA File Record Counts

| File | Records |
|---|---:|
| `raw/positive_high_confidence.fasta` | 33231 |
| `raw/negative_random.fasta` | 64800 |
| `raw/negative_hard.fasta` | 34893 |
| `raw/uncertain.fasta` | 240 |

## Construction Parameters

- `negative_ratio=3.0`
- `hard_negative_fraction=0.35`
- `max_length_used=1022`
- `seed=20260601`
- `include_low_information_other=False`

## Data Sources and Scale

- Number of input species: 22
- Number of positive sample candidate clusters: 1443
- Number of official training samples: 132924
- hard negatives: 34893
- uncertain: 240

## Note

This version is not a literature gold-standard dataset; it is a weakly supervised high-confidence training set screened from plantiSMASH prediction results in order to meet the data volume requirements of model training.

v2 does not write all out-of-cluster background proteins into `raw/metadata_raw.csv`, but instead writes the official positive samples, the sampled official negative samples and the uncertain samples, to avoid an excessively large single file caused by the full negative pool. The complete out-of-cluster background negative pool can be recomputed from `plantismashList/` using `scripts/build_stage1_dataset.py`.
