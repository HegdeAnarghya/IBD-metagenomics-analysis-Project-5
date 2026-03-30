"""
Script 01 - Build Flare Labels from Clinical Metadata
Input:  data/hmp2_metadata.csv
Output: results/flare_labels.csv
"""
import pandas as pd
import numpy as np
import os

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
META = os.path.join(BASE, "data", "hmp2_metadata.csv")
OUT  = os.path.join(BASE, "results", "flare_labels.csv")
os.makedirs(os.path.join(BASE, "results"), exist_ok=True)

df  = pd.read_csv(META, low_memory=False)
wgs = df[df['data_type'] == 'metagenomics'].copy()
ibd = wgs[wgs['diagnosis'].isin(['CD', 'UC'])].copy()
ibd = ibd.sort_values(['Participant ID', 'week_num']).reset_index(drop=True)

def is_active(row):
    if row['diagnosis'] == 'CD' and pd.notna(row['hbi']):
        return int(row['hbi'] >= 5)
    elif row['diagnosis'] == 'UC' and pd.notna(row['sccai']):
        return int(row['sccai'] >= 5)
    elif pd.notna(row['fecalcal']):
        return int(row['fecalcal'] > 250)
    return np.nan

ibd['active']      = ibd.apply(is_active, axis=1)
ibd['next_active'] = ibd.groupby('Participant ID')['active'].shift(-1)

labeled = ibd[ibd['next_active'].notna()].copy()
labeled['next_active'] = labeled['next_active'].astype(int)

print("=== ACTIVE STATE DISTRIBUTION ===")
print(ibd['active'].value_counts(dropna=False))
print("\n=== NEXT-VISIT LABEL (pre-flare target) ===")
print(ibd['next_active'].value_counts(dropna=False))
print(f"\nTotal labeled:      {len(labeled)}")
print(f"Pre-flare (next=1): {int(labeled['next_active'].sum())}")
print(f"Stable   (next=0):  {int((labeled['next_active']==0).sum())}")
print(f"Unique patients:    {labeled['Participant ID'].nunique()}")
print("\n=== PER-PATIENT SAMPLE COUNT ===")
print(labeled.groupby('Participant ID').size().describe())

cols = ['Participant ID','External ID','diagnosis','week_num',
        'hbi','sccai','fecalcal','active','next_active']
labeled[cols].reset_index(drop=True).to_csv(OUT, index=False)
print(f"\nSaved: {OUT}")
