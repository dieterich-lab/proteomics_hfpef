# Differential Expression Summary

Feature type: transcripts.

| Comparison | Tested transcripts | Significant | Upregulated | Downregulated | Unavailable |
| --- | ---: | ---: | ---: | ---: | ---: |
| LV_Day03_HFD_vs_LV_Day03_Ctrl | 17223 | 0 | 0 | 0 | 0 |
| RV_Day03_HFD_vs_RV_Day03_Ctrl | 17223 | 1 | 1 | 0 | 0 |
| AT_Day03_HFD_vs_AT_Day03_Ctrl | 17223 | 5 | 4 | 1 | 0 |
| LV_Day07_HFD_vs_LV_Day07_Ctrl | 17223 | 1 | 0 | 1 | 0 |
| RV_Day07_HFD_vs_RV_Day07_Ctrl | 17223 | 0 | 0 | 0 | 0 |
| AT_Day07_HFD_vs_AT_Day07_Ctrl | 17223 | 0 | 0 | 0 | 0 |
| LV_Day35_HFD_vs_LV_Day35_Ctrl | 17223 | 1 | 1 | 0 | 0 |
| RV_Day35_HFD_vs_RV_Day35_Ctrl | 17223 | 6 | 3 | 3 | 0 |
| AT_Day35_HFD_vs_AT_Day35_Ctrl | 17223 | 4 | 3 | 1 | 0 |
| LV_Day63_HFD_vs_LV_Day63_Ctrl | 17223 | 8 | 6 | 2 | 0 |
| RV_Day63_HFD_vs_RV_Day63_Ctrl | 17223 | 14 | 10 | 4 | 0 |
| AT_Day63_HFD_vs_AT_Day63_Ctrl | 17223 | 2 | 2 | 0 | 0 |

Significance criteria: FDR < 0.05 and |log2FC| >= 1. Zero log2FC is excluded.

For A_vs_B, upregulated means higher in A than B; downregulated means lower in A than B.

Tested counts rows with finite log2FC and valid FDR in the supplied result object. Unavailable counts retained rows without usable results. Rows removed before analysis are not counted.

Counts are feature rows; identifiers are not deduplicated. For protein groups, each row counts as one protein group rather than one individual protein.

FDR values are read from the existing result columns without recalculation. For test_diff_block(), BH adjustment is performed separately within each comparison.
