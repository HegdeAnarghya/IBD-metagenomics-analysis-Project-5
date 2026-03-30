"""
Script 03 - Merge ARG Features with Flare Labels
=================================================
Joins the ARG EC feature matrix with flare labels on External ID.
Applies prevalence filtering to remove ECs present in <10% of samples.

Input:  results/arg_feature_matrix.tsv
        results/flare_labels.csv
Output: results/ml_dataset.tsv
"""
import pandas as pd
import numpy as np
import os

BASE    = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FEAT    = os.path.join(BASE, "results", "arg_feature_matrix.tsv")
LABELS  = os.path.join(BASE, "results", "flare_labels.csv")
OUT     = os.path.join(BASE, "results", "ml_dataset.tsv")

# ── Load ───────────────────────────────────────────────────────────────────
features = pd.read_csv(FEAT, sep='\t')
labels   = pd.read_csv(LABELS)

print(f"Features shape: {features.shape}")
print(f"Labels shape:   {labels.shape}")

# ── Merge on External ID ───────────────────────────────────────────────────
merged = labels.merge(features, on='External ID', how='inner')
print(f"\nAfter merge: {merged.shape}")
print(f"Pre-flare (next=1): {merged['next_active'].sum()}")
print(f"Stable   (next=0):  {(merged['next_active']==0).sum()}")

# ── Prevalence filter: keep ECs present (>0) in >=10% of samples ──────────
ec_cols = [c for c in features.columns if c != 'External ID']
X = merged[ec_cols]
prevalence = (X > 0).mean()
keep = prevalence[prevalence >= 0.10].index.tolist()
print(f"\nECs before prevalence filter: {len(ec_cols)}")
print(f"ECs after  prevalence filter: {len(keep)}  (present in >=10% samples)")

# ── Final dataset ──────────────────────────────────────────────────────────
meta_cols = ['Participant ID', 'External ID', 'diagnosis',
             'week_num', 'hbi', 'sccai', 'fecalcal', 'active', 'next_active']
final = merged[meta_cols + keep].copy()

print(f"\nFinal ML dataset shape: {final.shape}")
print(f"  Rows = samples, EC feature cols = {len(keep)}")
print(f"\nClass balance:")
print(final['next_active'].value_counts())
print(f"\nDiagnosis breakdown:")
print(final.groupby(['diagnosis','next_active']).size().unstack(fill_value=0))

final.to_csv(OUT, sep='\t', index=False)
print(f"\nSaved: {OUT}")
