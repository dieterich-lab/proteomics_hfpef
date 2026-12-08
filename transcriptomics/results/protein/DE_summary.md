# Differential Abundance Summary

Feature type: proteins.

| Comparison | Tested proteins | Significant | Upregulated | Downregulated | Unavailable |
| --- | ---: | ---: | ---: | ---: | ---: |
| LV_Day03_HFD_vs_LV_Day03_Ctrl | 4093 | 0 | 0 | 0 | 369 |
| AT_Day03_HFD_vs_AT_Day03_Ctrl | 4373 | 0 | 0 | 0 | 89 |
| RV_Day03_HFD_vs_RV_Day03_Ctrl | 4186 | 0 | 0 | 0 | 276 |
| LV_Day07_HFD_vs_LV_Day07_Ctrl | 4284 | 1 | 0 | 1 | 178 |
| AT_Day07_HFD_vs_AT_Day07_Ctrl | 4350 | 0 | 0 | 0 | 112 |
| RV_Day07_HFD_vs_RV_Day07_Ctrl | 4182 | 0 | 0 | 0 | 280 |
| RV_Day35_HFD_vs_RV_Day35_Ctrl | 4264 | 130 | 71 | 59 | 198 |
| LV_Day35_HFD_vs_LV_Day35_Ctrl | 4225 | 11 | 10 | 1 | 237 |
| AT_Day35_HFD_vs_AT_Day35_Ctrl | 4384 | 5 | 5 | 0 | 78 |
| RV_Day63_HFD_vs_RV_Day63_Ctrl | 4326 | 8 | 8 | 0 | 136 |
| AT_Day63_HFD_vs_AT_Day63_Ctrl | 4369 | 21 | 21 | 0 | 93 |
| LV_Day63_HFD_vs_LV_Day63_Ctrl | 4235 | 12 | 9 | 3 | 227 |

Significance criteria: FDR < 0.05 and |log2FC| >= 1. Zero log2FC is excluded.

For A_vs_B, upregulated means higher in A than B; downregulated means lower in A than B.

Tested counts rows with finite log2FC and valid FDR in the supplied result object. Unavailable counts retained rows without usable results. Rows removed before analysis are not counted.

Counts are feature rows; identifiers are not deduplicated. For protein groups, each row counts as one protein group rather than one individual protein.

FDR values are read from the existing result columns without recalculation. For test_diff_block(), BH adjustment is performed separately within each comparison.
