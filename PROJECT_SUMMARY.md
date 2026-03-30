# Project 5 Summary — Gut Resistome and Microbiome Dynamics Preceding IBD Flares

## Objective
Determine whether antibiotic resistance gene (ARG) burden in the gut microbiome,
derived from longitudinal WGS data, can predict upcoming IBD flare events — and
whether species composition provides complementary predictive signal.

## Dataset
- **Cohort:** HMP2 / IBDMDB
- **Samples:** 1046 labeled WGS timepoints across 84 IBD patients
- **Diagnoses:** CD (n=529 stable, n=115 pre-flare), UC (n=351 stable, n=51 pre-flare)
- **Follow-up:** Mean 12.5 visits/patient over ~57 weeks
- **Flare definition:** HBI ≥ 5 (CD), SCCAI ≥ 5 (UC), or fecalcal > 250 µg/g

## Methods (What's New vs Prior Projects)

| Method | New in this project |
|---|---|
| Flare labeling from clinical scores | Yes — temporal label engineering |
| HUMAnN ECS merged table parsing | Yes — ARG-relevant EC filtering |
| Sliding-window temporal features (delta, rolling mean) | Yes |
| GroupKFold CV (patient-aware) | Yes — prevents data leakage |
| Wilcoxon association analysis pre-flare vs stable | Yes |

## Results

### Flare Prediction (Scripts 05–06)
All cross-patient AUC values ≈ 0.5 (random):

| Model | AUC |
|---|---|
| ARG ECs only | 0.528 |
| Species only | 0.512 |
| ARG + Species | 0.509 |
| ARG + Species + Temporal | 0.481 |

**Interpretation:** Flare risk is highly personalized. Microbiome features that
predict flares in one patient do not generalize to others — a fundamental
challenge for microbiome-based clinical tools.

### ARG Association Analysis (Script 07)
- **ARG ECs:** 0/330 significant at FDR < 0.05
- **Limitation:** EC-based ARG proxy is too broad; EC classes like 2.1.1.*
  contain hundreds of housekeeping enzymes alongside resistance genes.
  True resistome analysis requires CARD/ResFinder read mapping.

### Species Association Analysis (Script 07–08)
5 species significantly depleted (all negative LFC) 2 weeks before flares:

| Species | Log2FC | FDR | Biological role |
|---|---|---|---|
| *Akkermansia muciniphila* | -1.44 | 0.040 | Mucus layer integrity, gut barrier |
| *Clostridium sp. CAG-58* | -1.24 | 0.023 | SCFA production |
| *Ruminococcus torques* | -1.03 | 0.023 | Butyrate producer, anti-inflammatory |
| *Bilophila wadsworthia* | -0.75 | 0.023 | Commensal, bile acid metabolism |
| *Parabacteroides merdae* | -0.67 | 0.023 | Gut homeostasis |

## Conclusion
Loss of colonization resistance — specifically depletion of gut barrier-protecting
commensals — precedes IBD flares. EC-based resistome proxies lack the resolution
to detect ARG-specific flare signals. Future work should use dedicated ARG
databases (CARD, ResFinder) on raw WGS reads.

## Comparison to Prior Projects

| Project | AUC | Method |
|---|---|---|
| 1 | 0.894 | 16S + Random Forest |
| 2 | 0.000 | WGS, n=5 (too small) |
| 3 | 0.730 (LOOCV) | Network + PCA + RF |
| 4 | 0.946 | Multi-omics (WGS + MBX) |
| **5** | **N/A (negative)** | **Resistome + temporal flare prediction** |

Project 5 is the first in the series with a principled negative ML result —
demonstrating that cross-patient generalization of microbiome flare signatures
is an open problem in IBD research.
