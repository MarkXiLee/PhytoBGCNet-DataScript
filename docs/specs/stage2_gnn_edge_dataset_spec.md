# Stage 2 GNN Edge Classification/Clustering Training Dataset Specification

## 1. Objective

The new stage 2 model no longer performs the node binary classification of "whether all gene nodes belong to a BGC"; instead it performs:

> Among the BGC member gene candidates already identified by the stage 1 model, determine whether any two candidate genes belong to the same complete BGC.

Therefore the task of the stage 2 GNN becomes:

```text
Stage 1 model outputs candidate BGC member genes
        ↓
Build the candidate gene graph by genome coordinates
        ↓
GNN determines whether candidate genes belong to the same cluster
        ↓
Cluster into connected components by high-probability same-cluster edges
        ↓
Output complete BGC regions
```

Core training objective:

```text
edge_label = 1: the two candidate genes belong to the same true BGC
edge_label = 0: the two candidate genes do not belong to the same true BGC
```

---

## 2. Basic Unit of the Dataset

The new training data is still recommended to use node-level CSV as input.

Each row represents one gene or protein-coding gene.

However, during GNN training only nodes determined by the stage 1 model to be candidate BGC member genes are retained, for example:

```text
Stage1_Label in ["biosynthetic", "other"]
```

`non-bgc` nodes do not enter the stage 2 candidate graph by default.

---

## 3. Core Fields Required by the Current Code

The current new `src/gnn_dataset.py` requires at least the following fields:

| Field | Required | Description |
|---|---:|---|
| `ProteinID` | Required | unique protein or gene ID |
| `Contig_ID` | Required | chromosome, contig, or scaffold ID |
| `Start` | Required | gene start coordinate |
| `End` | Required | gene end coordinate |
| `Strand` | Recommended | `+` or `-` |
| `Stage1_Label` | Required | stage 1 model output class |
| `Cluster_ID` | Required for training | true BGC ID from PlantiSMASH or manual curation |
| `Prob_non_bgc` | Optional | stage 1 non-bgc probability or one-hot |
| `Prob_biosynthetic` | Optional | stage 1 biosynthetic probability or one-hot |
| `Prob_other` | Optional | stage 1 other probability or one-hot |

Among them:

- `Stage1_Label` is used to filter candidate member genes
- `Cluster_ID` is used to generate edge labels
- `Start / End / Contig_ID` are used to construct candidate edges
- `Prob_*` can be true probabilities or one-hot encodings

---

## 4. Recommended Complete Fields

The new training CSV is recommended to use the following fields:

```text
ProteinID
GeneID
TranscriptID
Species
Genome_ID
Contig_ID
Start
End
Strand
Gene_Length
Stage1_Label
Prob_non_bgc
Prob_biosynthetic
Prob_other
Stage1_Confidence
Cluster_ID
Cluster_Type
BGC_Start
BGC_End
BGC_Gene_Type
Evidence_Level
Source
Split
Notes
```

---

## 5. Stage 1 Input Definition

The input of the stage 2 model should come from the prediction results of the stage 1 model.

Recommended `Stage1_Label` values:

```text
non-bgc
biosynthetic
other
```

The stage 2 candidate nodes retain only the following by default:

```text
biosynthetic
other
```

That is:

```text
non-bgc       → does not enter the stage 2 candidate graph
biosynthetic  → enters the candidate graph
other         → enters the candidate graph
```

If the stage 1 model outputs only classes and no probabilities, one-hot can be used:

| `Stage1_Label` | `Prob_non_bgc` | `Prob_biosynthetic` | `Prob_other` |
|---|---:|---:|---:|
| `non-bgc` | 1 | 0 | 0 |
| `biosynthetic` | 0 | 1 | 0 |
| `other` | 0 | 0 | 1 |

Notes:

- In this case `Prob_*` are actually one-hot features, not true probabilities
- It must be ensured that the training and prediction stages use a consistent encoding scheme
- Do not disguise PlantiSMASH ground-truth classes as stage 1 model output, otherwise label leakage will occur

---

## 6. Use of PlantiSMASH Results

PlantiSMASH or manual curation results are used to build the training supervision signal.

It should provide:

| Field | Description |
|---|---|
| `Cluster_ID` | true or reference BGC ID |
| `Cluster_Type` | BGC type, such as terpene, saccharide, etc. |
| `BGC_Start` | BGC start coordinate |
| `BGC_End` | BGC end coordinate |
| `BGC_Gene_Type` | the role of the gene in the BGC |
| `Source` | source, such as `plantiSMASH_predicted_cluster` |
| `Evidence_Level` | evidence level |

PlantiSMASH should not replace the stage 1 model output.

The correct relationship is:

```text
Stage 1 model: tells stage 2 which genes are candidate member genes
PlantiSMASH: tells the training process which candidate genes truly belong to the same cluster
```

---

## 7. Edge Label Construction Rules

The training label of the new GNN is the edge label, not the node label.

For candidate genes within the same `Contig_ID`, sort by `Start`.

If the distance between two candidate genes is less than or equal to `dist_threshold`, a candidate edge is constructed.

Default distance threshold:

```text
dist_threshold = 50000
```

Edge label rules:

```text
if gene_i.Cluster_ID == gene_j.Cluster_ID and Cluster_ID is not empty:
    edge_label = 1
else:
    edge_label = 0
```

That is:

| Case | `edge_label` |
|---|---:|
| The two candidate genes belong to the same PlantiSMASH cluster | 1 |
| The two candidate genes belong to different clusters | 0 |
| One or both candidate genes have no `Cluster_ID` | 0 |
| The distance between the two candidate genes exceeds the threshold | no edge is constructed |

---

## 8. Node Features

The current new GNN node features include:

```text
Prob_non_bgc
Prob_biosynthetic
Prob_other
Length_norm
Strand
```

Among them:

- `Prob_*` can be true probabilities or one-hot
- `Length_norm` is automatically generated and normalized by the code from `End - Start`
- `Strand` is converted to `+ = 1.0`, others to `-1.0`

If one-hot is used, it is recommended to explicitly record:

```text
Stage1_Feature_Type = one_hot
```

If true probabilities are used, it is recommended to record:

```text
Stage1_Feature_Type = probability
Stage1_Model_Version = xxx
Stage1_Checkpoint = xxx
```

---

## 9. Edge Features

The current new GNN edge features include:

```text
normalized_distance
same_strand
```

Definition:

```text
normalized_distance = distance_between_genes / dist_threshold
same_strand = 1.0 if strand_i == strand_j else 0.0
```

where `distance_between_genes` is:

```text
max(0, Start_j - End_i)
```

---

## 10. Positive Sample Requirements

Positive edges come from candidate gene pairs within the same true BGC.

Requirements:

- Both genes must be stage 1 candidate member genes
- Both genes must be in the same `Contig_ID`
- Both genes must have the same and non-empty `Cluster_ID`
- The distance between the two genes must be less than or equal to `dist_threshold`

Positive sample quality depends directly on the reliability of `Cluster_ID`.

It is recommended to preferentially use:

- High-quality PlantiSMASH results
- PlantiSMASH clusters after manual review
- Plant BGCs confirmed by literature
- Plant BGCs in MIBiG or equivalent databases

---

## 11. Negative Sample Requirements

Negative edges come from the following situations:

1. Between candidate genes of different true BGCs
2. Between a BGC candidate gene and a candidate gene from a different cluster
3. Between genes outside PlantiSMASH clusters that were misjudged as candidates by the stage 1 model
4. Between adjacent candidate genes that do not belong to the same cluster

The most important negative samples are:

```text
Candidate gene pairs that are close in distance but do not belong to the same BGC
```

Because the model must learn "which candidate member genes should be joined together and which should not".

---

## 12. Data Split Requirements

Random splitting by edge is prohibited.

Splitting must preferentially follow these levels:

1. Split by species
2. Split by genome
3. Split by `Cluster_ID`
4. Split by contig

Recommended ratios:

| Subset | Ratio |
|---|---:|
| train | 70% |
| val | 15% |
| test | 15% |
| external_test | reserved separately |

Note:

If candidate gene pairs of the same `Cluster_ID` appear in both the training set and the test set, leakage will occur.

---

## 13. Data Quality Checks

The following must be checked before formal training:

### 13.1 Coordinate Checks

- `Start < End`
- `Start` and `End` have no missing values
- Coordinates can be sorted within the same `Contig_ID`
- `ProteinID` should not be abnormally duplicated

### 13.2 Stage 1 Label Checks

- `Stage1_Label` may only contain the expected classes
- The `Stage1_Label` naming must be consistent between the training and inference stages
- one-hot or probability features must be consistent with `Stage1_Label`

### 13.3 Cluster Checks

- Positive samples must have a non-empty `Cluster_ID`
- The same `Cluster_ID` should not be mixed across different species or different genomes
- `BGC_Start / BGC_End` should cover the coordinates of the corresponding member genes

### 13.4 Edge Label Checks

After generating the graph, the following should be computed:

```text
candidate_nodes
candidate_edges
positive_edges
negative_edges
positive_edge_ratio
```

If `positive_edges = 0`, the edge classification model cannot be trained.

---

## 14. Recommended Directory Structure

```text
dataset_stage2_gnn_v1/
├── raw/
│   ├── plantismash_results/
│   ├── known_bgcs.tsv
│   ├── genome_annotations/
│   └── stage1_predictions/
├── processed/
│   ├── gnn_nodes_all.csv
│   ├── train.csv
│   ├── val.csv
│   ├── test.csv
│   └── external_test.csv
├── graph_edge/
│   ├── graphs.pt
│   └── scaler.pkl
└── docs/
    ├── dataset_statistics.md
    ├── labeling_notes.md
    └── source_references.md
```

---

## 15. Command for Building Graph Data

Use the current new code to build the edge classification graph:

```bash
python src/gnn_dataset.py \
    --csv_file dataset_stage2_gnn_v1/processed/gnn_nodes_all.csv \
    --output_dir dataset_stage2_gnn_v1/graph_edge \
    --dist_threshold 50000 \
    --candidate_label_col Stage1_Label \
    --candidate_labels biosynthetic,other
```

Output:

```text
dataset_stage2_gnn_v1/graph_edge/graphs.pt
dataset_stage2_gnn_v1/graph_edge/scaler.pkl
```

---

## 16. Training Command

```bash
python src/gnn_train.py \
    --graph_path dataset_stage2_gnn_v1/graph_edge/graphs.pt \
    --output_dir checkpoints/gnn \
    --epochs 100 \
    --hidden_channels 64 \
    --batch_size 16
```

Output model:

```text
checkpoints/gnn/best_gat_edge_model.pth
```

---

## 17. Inference Stage Input Requirements

Inference requires:

1. Stage 1 model output CSV
2. Target species GFF3
3. Stage 2 GNN model
4. The scaler saved during training

The stage 1 CSV must contain at least:

```text
ProteinID
Stage1_Label or prediction
```

If `Prob_*` is absent, the inference code will automatically generate one-hot features from `Stage1_Label` or `prediction`.

If `Prob_*` is present, the existing fields are used directly.

---

## 18. Inference Command

```bash
python src/gnn_inference.py \
    --model_path checkpoints/gnn/best_gat_edge_model.pth \
    --scaler_path dataset_stage2_gnn_v1/graph_edge/scaler.pkl \
    --esm2_csv stage1_predictions.csv \
    --gff3_file target_species.gff3 \
    --id_attribute protein_id \
    --candidate_label_col prediction \
    --candidate_labels biosynthetic,other \
    --dist_threshold 50000 \
    --edge_threshold 0.5 \
    --output_csv predicted_complete_bgcs.csv
```

---

## 19. Output Result Fields

The inference output CSV contains:

```text
ProteinID
Contig_ID
Start
End
Stage1_Label
Predicted_Cluster_ID
Cluster_Start
Cluster_End
Cluster_Edge_Score
```

Meaning:

| Field | Description |
|---|---|
| `Predicted_Cluster_ID` | the predicted BGC ID obtained by GNN clustering |
| `Cluster_Start` | predicted BGC start |
| `Cluster_End` | predicted BGC end |
| `Cluster_Edge_Score` | average probability of same-cluster edges within that cluster |

---

## 20. Minimum Viable Dataset Criteria

The minimum trainable CSV contains at least:

```text
ProteinID
Contig_ID
Start
End
Strand
Stage1_Label
Cluster_ID
Prob_non_bgc
Prob_biosynthetic
Prob_other
```

Among them:

- `Stage1_Label` is used to filter candidate nodes
- `Cluster_ID` is used to generate edge labels
- `Prob_*` may be one-hot
- `Start / End / Contig_ID` are used for graph construction

---

## 21. Key Considerations

1. Do not define the stage 2 task as `Is_BGC` node binary classification anymore.
2. The stage 2 training label should be the `edge_label` between candidate gene pairs.
3. The stage 1 output is used to determine which nodes enter the candidate graph.
4. PlantiSMASH results are used to supervise which candidate genes belong to the same BGC.
5. The training and inference stages must use consistent `Stage1_Label` naming.
6. If one-hot is used, true probabilities are not needed, but training and inference must be consistent.
7. If there are too few positive edges, relax `dist_threshold` or check whether `Cluster_ID` / `Stage1_Label` are correct.

---

## 22. Conclusion

The core of the new stage 2 GNN dataset is not determining whether a single gene is a BGC, but learning:

```text
Whether two stage 1 candidate BGC member genes should be joined into the same complete BGC
```

Therefore dataset construction must revolve around three kinds of information:

```text
Stage 1 candidate class: Stage1_Label
True cluster membership: Cluster_ID
Genomic spatial position: Contig_ID / Start / End / Strand
```

As long as these three kinds of information are accurate, the stage 2 GNN can learn the connection relationships between candidate member genes and recover complete BGCs through edge probability clustering.
