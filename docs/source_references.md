# Data Source Notes

## Currently Used Sources

- `plantgeneclusters.txt` in the local `plantismashList/` directory
- `geneclusters.js` in the local `plantismashList/` directory
- `*_protein.faa` in the local `plantismashList/` directory

## Evidence Interpretation

- `source_db=plantiSMASH_high_confidence`: in-cluster proteins that come from candidate clusters, pass sequence quality control and enter the official positive samples according to the v2 label semantics.
- `source_db=proteome_plantiSMASH_excluded_random`: random background negative samples that come from the complete proteome and are not within any local candidate cluster.
- `source_db=proteome_plantiSMASH_excluded_hard`: putative-positive but non-positive samples that come from the complete proteome, are not within any local candidate cluster and simultaneously hit BGC-similar functional family keywords.
- `source_db=plantiSMASH_predicted_uncertain`: samples that are within candidate clusters but do not enter official training for now due to sequence quality control or cluster structure reasons.

## Risks

`plantiSMASH` predicted clusters may still contain false positives, and `non-bgc` may also contain true BGC members that were not detected by `plantiSMASH`. Therefore, this dataset should be regarded as a weakly supervised training set rather than a final manual gold standard.
