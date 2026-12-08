# Labelling Notes

The official training set in this directory is built from the local `plantiSMASH` candidate cluster results, and is positioned as a weakly supervised, relatively high-confidence plant BGC protein sequence classification dataset.

## Automatic Labelling Strategy

- `biosynthetic`: core catalytic enzymes within a BGC, including plantiSMASH `type=biosynthetic` ORFs, as well as in-cluster proteins whose annotation hits core catalytic keywords such as TPS, P450, transferase, oxidase, oxidoreductase, monooxygenase, dioxygenase, etc.
- `other`: neighbouring, regulatory, transport, unknown, tailoring or accessory proteins within a BGC. As long as a protein is located within a plantiSMASH candidate cluster and passes sequence quality control, it enters the official positive samples.
- `non-bgc`: ordinary background proteins, derived from proteins of the same plant proteome that are not within any local `plantiSMASH` candidate cluster; these include background samples that are putative positives but are currently not used as positives.
- `hard negative`: putative-positive but non-positive samples within `non-bgc` whose annotation hits BGC-similar family keywords such as CYP, UGT, transferase, transporter, terpene, oxidoreductase, etc.
- `uncertain`: mainly samples within candidate clusters that cannot be used stably because they fail sequence quality control, their sequence is missing or the cluster structure is too small.

## Construction Parameters

- negative_ratio=3.0
- hard_negative_fraction=0.35
- max_length_used=1022
- seed=20260601
- include_low_information_other=False

## Current Scale

- Number of input species: 22
- Number of positive sample candidate clusters: 1443
- Number of official training samples: 132924
- `biosynthetic`: 9558
- `other`: 23673
- `non-bgc`: 99693
- hard negatives: 34893
- uncertain: 240

## Data Split

A species-level split is used; the same species enters only one set.

- `train`: total=122951, non-bgc=92240, biosynthetic=8784, other=21927
- `val`: total=3975, non-bgc=2818, biosynthetic=299, other=858
- `test`: total=3710, non-bgc=2824, biosynthetic=263, other=623
- `external_test`: total=2288, non-bgc=1811, biosynthetic=212, other=265

## Species Assignment

- Amborella trichopoda: `val`
- Camellia sinensis: `train`
- Cannabis sativa: `train`
- Capsella rubella: `train`
- Citrus sinensis: `train`
- Cryptomeria japonica: `train`
- Cucumis sativus: `test`
- Helianthus annuus: `train`
- Lotus japonicus: `train`
- Macleaya cordata GCA 002174775.1: `external_test`
- Magnolia sinica: `train`
- Manihot esculenta: `train`
- Musa acuminata AAA Group: `train`
- Oryza sativa Japonica Group: `train`
- Papaver somniferum: `train`
- Salvia miltiorrhiza: `train`
- Solanum lycopersicum: `train`
- Sorghum bicolor: `train`
- Sphagnum fallax GCA 021442195.1: `train`
- Tripterygium wilfordii: `train`
- Vitis vinifera: `train`
- Zea mays: `train`

## Notes

This is not a literature gold-standard dataset, but a weakly supervised high-confidence dataset based on `plantiSMASH`. It is suitable for pre-training or initial training of the first-version protein sequence classification model; it is recommended to continue adding manual review, external hard negatives and sequence-similarity clustering-based redundancy removal later.
