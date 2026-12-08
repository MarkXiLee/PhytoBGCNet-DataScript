# Expected input layout

The scripts read from the working directory and do not assume any absolute path: each path constant falls back to a relative default and can be overridden with a `PHYTOBGC_*` environment variable (see the top of each script). Place the inputs as follows before running anything:

```
working_dir/
├── plantismashList/                 # plantiSMASH v2.0.4 output, one sub-directory per genome
│   └── <Species_name>(<assembly>)/  # plantgeneclusters.txt, geneclusters.js, *_protein.faa
├── hmm/
│   └── mibig_json_4.0/              # MIBiG v4.0.1 JSON release (3,013 files)
├── geneData/                        # proteome FASTA, one file per assembly
└── dataset_stage1*/ dataset_stage2*/ dataset_stage3*/   # written by the build scripts
```

Downloads:

- plantiSMASH v2.0.4 — https://github.com/plantismash/plantismash
- MIBiG v4.0.1 — https://mibig.secondarymetabolites.org/

## Minimal smoke test

```bash
# 1. build the Stage 1 dataset (writes dataset_stage1_weak_supervised_v2/)
python scripts/build_stage1_dataset.py --help

# 2. inspect the labelling rules that will be applied
cat docs/labeling_notes.md
```

Almost no sequence data is shipped with this repository: the `reference/` directory contains small tables, and only `reference/uncertain_240.csv` carries sequences (the 240 QC-failed proteins, each shorter than 80 aa or empty).
