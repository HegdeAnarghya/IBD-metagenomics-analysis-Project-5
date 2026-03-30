"""
Script 04 - Temporal Feature Engineering
=========================================
For each sample, adds rolling mean and delta (change from previous visit)
for every EC feature. This captures ARG burden trajectory, not just
snapshot values — rising ARG load may be more predictive of flares.

Features added per EC:
  - <EC>_prev  : value at previous visit (same patient)
  - <EC>_delta : current - previous (rate of change)
  - <EC>_mean2 : mean of current + previous visit

Samples with no previous visit get NaN filled with 0 for delta/mean.

Input:  results/ml_dataset.tsv
Output: results/ml_dataset_temporal.tsv
"""
import pandas as pd
import numpy as np
import os

BASE  = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IN    = os.path.join(BASE, "results", "ml_dataset.tsv")
OUT   = os.path.join(BASE, "results", "ml_dataset_temporal.tsv")

# ── Load ───────────────────────────────────────────────────────────────────
df = pd.read_csv(IN, sep='\t')
df = df.sort_values(['Participant ID', 'week_num']).reset_index(drop=True)

meta_cols = ['Participant ID', 'External ID', 'diagnosis',
             'week_num', 'hbi', 'sccai', 'fecalcal', 'active', 'next_active']
ec_cols = [c for c in df.columns if c not in meta_cols]

print(f"Samples: {len(df)},  EC features: {len(ec_cols)}")

# ── Compute temporal features per patient ─────────────────────────────────
new_frames = []
for pid, grp in df.groupby('Participant ID'):
    grp = grp.sort_values('week_num').copy()
    ec_data = grp[ec_cols]

    prev  = ec_data.shift(1)
    delta = ec_data - prev
    mean2 = (ec_data + prev) / 2

    prev.columns  = [c + '_prev'  for c in ec_cols]
    delta.columns = [c + '_delta' for c in ec_cols]
    mean2.columns = [c + '_mean2' for c in ec_cols]

    combined = pd.concat([grp[meta_cols], ec_data, prev, delta, mean2], axis=1)
    new_frames.append(combined)

temporal = pd.concat(new_frames).reset_index(drop=True)

# Fill NaN from first visit (no previous) with 0 for delta/mean2, current for prev
prev_cols  = [c for c in temporal.columns if c.endswith('_prev')]
delta_cols = [c for c in temporal.columns if c.endswith('_delta')]
mean2_cols = [c for c in temporal.columns if c.endswith('_mean2')]

# For first visits: prev = current value, delta = 0, mean2 = current value
for ec in ec_cols:
    mask = temporal[ec + '_prev'].isna()
    temporal.loc[mask, ec + '_prev']  = temporal.loc[mask, ec]
    temporal.loc[mask, ec + '_delta'] = 0.0
    temporal.loc[mask, ec + '_mean2'] = temporal.loc[mask, ec]

print(f"Temporal dataset shape: {temporal.shape}")
print(f"  Base EC features:     {len(ec_cols)}")
print(f"  + prev features:      {len(prev_cols)}")
print(f"  + delta features:     {len(delta_cols)}")
print(f"  + mean2 features:     {len(mean2_cols)}")
print(f"  Total feature cols:   {len(ec_cols)*4}")

print(f"\nClass balance preserved:")
print(temporal['next_active'].value_counts())

print(f"\nNaN check (should be 0):")
feat_cols = ec_cols + prev_cols + delta_cols + mean2_cols
print(temporal[feat_cols].isna().sum().sum())

temporal.to_csv(OUT, sep='\t', index=False)
print(f"\nSaved: {OUT}")
