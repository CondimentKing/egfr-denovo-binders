# Derived data

| File | What it holds |
|---|---|
| `final_design_stats.csv` | all metrics for the 20 accepted designs |
| `failure_csv.csv` | per-filter rejection counts across the campaign (n = 980) |
| `erbb_specificity.csv` | per-residue conservation of contacted surface across ErbB family |
| `domain3_background.csv` | EGFR-uniqueness of every domain III surface residue (control set) |
| `cetuximab_epitope_compare.csv` | overlap between designed and cetuximab epitopes |
| `glycan_check_egfr_only.csv` | N-glycan sequon proximity per design |
| `full_receptor_clash.csv` | clash distances against the intact extracellular region |
| `boltz_vs_af2.csv` | Boltz-2 re-prediction vs AlphaFold2 for 11 designs |
| `supp_table_S1_biophysical.csv` | MW, pI, net charge, GRAVY, extinction coefficient |

All but the last are produced in Google Colab and mirrored in the project
Drive folder. Copy them here before publishing the repository.
