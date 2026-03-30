"""
Script 02 - Extract ARG Feature Matrix from ECS Merged Table
=============================================================
Filters the HUMAnN ECS merged table to antibiotic resistance-related
enzyme commission (EC) numbers based on a curated ARG-EC list.

ARG categories covered:
  - Beta-lactamases        (EC 3.5.2.6)
  - Aminoglycoside enzymes (EC 2.7.1.*, 2.3.1.*, 3.1.3.*)
  - Tetracycline efflux    (EC 3.6.3.*)
  - Chloramphenicol acetyltransferases (EC 2.3.1.28)
  - Rifamycin ADP-ribosyltransferases  (EC 2.4.2.*)
  - Macrolide esterases    (EC 3.1.1.*)
  - Dihydropteroate synthase - sulfonamide resistance (EC 2.5.1.15)
  - MLS resistance methyltransferases  (EC 2.1.1.*)

Input:  data/ecs_3.tsv
        results/flare_labels.csv
Output: results/arg_feature_matrix.tsv
"""
import pandas as pd
import numpy as np
import os

BASE   = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ECS    = os.path.join(BASE, "data", "ecs_arg_only.tsv")
LABELS = os.path.join(BASE, "results", "flare_labels.csv")
OUT    = os.path.join(BASE, "results", "arg_feature_matrix.tsv")

# ── Peek at ECS file structure ─────────────────────────────────────────────
print("Loading ECS table (may take a moment)...")
ecs = pd.read_csv(ECS, sep='\t', index_col=0)
print(f"ECS shape: {ecs.shape}  (rows=EC entries, cols=samples)")
print("First 5 row indices:", ecs.index[:5].tolist())
print("First 3 column names:", ecs.columns[:3].tolist())

# ── ARG-relevant EC prefixes ───────────────────────────────────────────────
ARG_EC_PREFIXES = [
    r'^3\.5\.2\.6',    # beta-lactamases
    r'^2\.7\.1\.',     # aminoglycoside phosphotransferases
    r'^2\.3\.1\.',     # acetyltransferases (aminoglycoside + chloramphenicol)
    r'^3\.1\.3\.',     # aminoglycoside phosphatases
    r'^3\.6\.3\.',     # ABC transporters / efflux (tetracycline)
    r'^2\.4\.2\.',     # ADP-ribosyltransferases (rifamycin)
    r'^3\.1\.1\.',     # esterases (macrolide)
    r'^2\.5\.1\.15',   # dihydropteroate synthase (sulfonamide)
    r'^2\.1\.1\.',     # methyltransferases (MLS resistance)
]

# Keep only rows matching ARG ECs (exclude stratified "|" rows)
combined_pattern = '|'.join(ARG_EC_PREFIXES)
mask_arg = ecs.index.str.contains(combined_pattern, regex=True)
mask_nostrat = ~ecs.index.str.contains(r'\|', regex=True)
arg_ecs = ecs[mask_arg & mask_nostrat]
print(f"\nARG-relevant EC entries found: {len(arg_ecs)}")
print(arg_ecs.index.tolist()[:20])

# ── Match samples to labeled WGS samples ──────────────────────────────────
labels = pd.read_csv(LABELS)
labeled_ids = set(labels['External ID'].str.strip())

# ECS columns have _level4ec suffix — strip it for matching
col_map = {c: c.replace('_level4ec', '').strip() for c in ecs.columns}
ecs_ids = set(col_map.values())
overlap = labeled_ids & ecs_ids
print(f"\nLabeled WGS samples:       {len(labeled_ids)}")
print(f"Samples in ECS table:      {len(ecs_ids)}")
print(f"Overlap (matched samples): {len(overlap)}")

# ── Build feature matrix ───────────────────────────────────────────────────
matched_cols = [c for c in ecs.columns if col_map[c] in labeled_ids]
feature_matrix = arg_ecs[matched_cols].T
feature_matrix.index = [col_map[c] for c in matched_cols]
feature_matrix.index.name = 'External ID'
feature_matrix = feature_matrix.reset_index()

print(f"\nFeature matrix shape: {feature_matrix.shape}")
print(f"  Rows = samples, Cols = ARG ECs + External ID")

feature_matrix.to_csv(OUT, sep='\t', index=False)
print(f"\nSaved: {OUT}")
