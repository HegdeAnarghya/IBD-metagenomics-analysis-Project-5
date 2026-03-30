# Gut Resistome and Microbiome Dynamics Preceding IBD Flares

Longitudinal analysis of antibiotic resistance gene (ARG) burden and microbiome
composition as predictors of IBD flare events using the HMP2/IBDMDB cohort.

Dataset: HMP2 / IBDMDB — 84 IBD patients, 1046 WGS timepoints  
Diagnoses: Crohn's Disease (CD), Ulcerative Colitis (UC)  
Data source: [ibdmdb.org](https://ibdmdb.org/)

---

## Final Dashboard

![Final Dashboard](figures/08_final_dashboard.png)

---

## Project Structure

```
IBD-metagenomics-Project-5/
├── data/
│   ├── hmp2_metadata.csv              # HMP2 subject metadata (symlink)
│   ├── hmp2_metaphlan_merged.tsv      # MetaPhlAn merged profiles (symlink)
│   ├── ecs_3.tsv                      # HUMAnN ECS merged table (679 MB)
│   └── ecs_arg_only.tsv               # Pre-filtered ARG-relevant ECs
├── scripts/
│   ├── 01_build_flare_labels.py
│   ├── 02_extract_arg_features.py
│   ├── 03_merge_features_labels.py
│   ├── 04_temporal_features.py
│   ├── 05_flare_prediction_rf.py
│   ├── 06_combined_prediction.py
│   ├── 07_arg_associations.py
│   └── 08_final_dashboard.py
├── results/
│   ├── flare_labels.csv
│   ├── arg_feature_matrix.tsv
│   ├── ml_dataset.tsv
│   ├── ml_dataset_temporal.tsv
│   ├── cv_results.csv
│   ├── cv_results_combined.csv
│   ├── feature_importances.tsv
│   ├── feature_importances_combined.tsv
│   └── arg_wilcoxon.tsv
└── figures/
    ├── 05_ml_results.png
    ├── 06_ml_combined.png
    ├── 07_arg_associations.png
    └── 08_final_dashboard.png
```

---

## Analysis Pipeline

### Script 01 — Build Flare Labels
Defines flare events per WGS visit using clinical scores (HBI ≥ 5 for CD,
SCCAI ≥ 5 for UC, fecalcal > 250 µg/g as fallback). Labels each visit by
whether the **next** visit is active — the temporal prediction target.

- Input: `hmp2_metadata.csv`
- Output: `flare_labels.csv` — 1048 labeled WGS samples, 166 pre-flare, 882 stable

### Script 02 — Extract ARG Feature Matrix
Pre-filters the 679 MB HUMAnN ECS merged table to ARG-relevant EC classes
using `grep`, then builds a sample × EC abundance matrix.

- Input: `ecs_3.tsv` → `ecs_arg_only.tsv` (pre-filter with grep)
- Output: `arg_feature_matrix.tsv` — 1046 samples × 446 EC features

### Script 03 — Merge Features + Labels
Joins ARG feature matrix with flare labels. Applies 10% prevalence filter.

- Output: `ml_dataset.tsv` — 1046 × 330 EC features

### Script 04 — Temporal Feature Engineering
Adds previous-visit value, delta (change), and 2-visit rolling mean per EC
to capture ARG burden **trajectory**, not just snapshot values.

- Output: `ml_dataset_temporal.tsv` — 1046 × 1320 features

### Script 05 — ARG-only Flare Prediction
Random Forest with GroupKFold CV (grouped by Participant ID) on 3 EC feature sets.

| Feature Set | AUC |
|---|---|
| Snapshot (330) | 0.528 |
| Temporal (660) | 0.493 |
| Full (1320) | 0.490 |

### Script 06 — Combined Prediction (ARG + Species)
Adds top 50 variable MetaPhlAn species to the feature set.

| Feature Set | AUC |
|---|---|
| ARG ECs only (330) | 0.528 |
| Species only (50) | 0.512 |
| ARG + Species (380) | 0.509 |
| ARG + Species + Temporal | 0.481 |

All AUC ≈ 0.5 — cross-patient flare prediction fails due to high
inter-individual microbiome variability.

### Script 07 — Pre-flare ARG Association Analysis
Wilcoxon rank-sum test (BH FDR correction) comparing ARG EC abundances
at pre-flare vs stable visits in the 37 flaring patients.

- **ARG ECs: 0/330 significant** (FDR < 0.05)
- **Species: 5/173 significant** — all depleted pre-flare

### Script 08 — Final Dashboard
A 4-panel figure combining all key results.

---

## Key Findings

1. **EC-based resistome fails to predict flares** — AUC ≈ 0.5 across all feature
   sets and CV strategies. HUMAnN EC classes are too broad to isolate true ARG
   signal; dedicated CARD/ResFinder mapping is required.

2. **Cross-patient flare prediction is intractable** — GroupKFold CV confirms that
   microbiome flare signatures are highly person-specific (50% of patients never
   flare in the study window).

3. **Protective commensals depleted pre-flare** — 5 species significantly lower
   2 weeks before flare events (FDR < 0.05), all in the depletion direction:

   | Species | Log2FC | FDR |
   |---|---|---|
   | *Akkermansia muciniphila* | -1.44 | 0.040 |
   | *Clostridium sp. CAG-58* | -1.24 | 0.023 |
   | *Ruminococcus torques* | -1.03 | 0.023 |
   | *Bilophila wadsworthia* | -0.75 | 0.023 |
   | *Parabacteroides merdae* | -0.67 | 0.023 |

4. **Story arc** — Loss of colonization resistance (commensal depletion) precedes
   flares; antibiotic resistance gene accumulation does not.

---

## Environment

```bash
conda env create -f environment.yml
conda activate metagenomics
```

Key packages: `pandas`, `numpy`, `scipy`, `scikit-learn`, `matplotlib`, `statsmodels`

## Data Access

Raw data available from the IBDMDB portal: [https://ibdmdb.org](https://ibdmdb.org/)

- Metagenomics ECS: Results > Metagenomics (MGX) > Merged Table > `ecs_3.tsv.gz`
- Taxonomic profiles: Results > Metagenomics (MGX) > Merged Table > `taxonomic_profiles_3.tsv.gz`
- Metadata: Results > Metadata > `hmp2_metadata.csv`
