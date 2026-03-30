"""
Script 06 - Multi-feature Flare Prediction (Species + ARG ECs)
===============================================================
Adds MetaPhlAn species abundance features to the ARG EC features
and re-runs flare prediction with 4 feature sets:

  1. ARG ECs only       (330 snapshot)
  2. Species only       (top 50 variable species)
  3. ARG + Species      (380 snapshot)
  4. ARG + Species + Temporal (full)

Input:  results/ml_dataset_temporal.tsv
        data/hmp2_metaphlan_merged.tsv
Output: results/cv_results_combined.csv
        results/feature_importances_combined.tsv
        figures/06_ml_combined.png
"""
import pandas as pd
import numpy as np
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import GroupKFold, cross_val_predict
from sklearn.metrics import roc_auc_score, roc_curve

BASE     = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IN_ML    = os.path.join(BASE, "results", "ml_dataset_temporal.tsv")
IN_MPH   = os.path.join(BASE, "data", "hmp2_metaphlan_merged.tsv")
OUT_CV   = os.path.join(BASE, "results", "cv_results_combined.csv")
OUT_FI   = os.path.join(BASE, "results", "feature_importances_combined.tsv")
OUT_FIG  = os.path.join(BASE, "figures", "06_ml_combined.png")
os.makedirs(os.path.join(BASE, "figures"), exist_ok=True)

# ── Load ML dataset ────────────────────────────────────────────────────────
df = pd.read_csv(IN_ML, sep='\t')
meta_cols = ['Participant ID', 'External ID', 'diagnosis',
             'week_num', 'hbi', 'sccai', 'fecalcal', 'active', 'next_active']
ec_snap = [c for c in df.columns if c not in meta_cols
           and not c.endswith(('_prev','_delta','_mean2'))]
ec_all  = [c for c in df.columns if c not in meta_cols]

# ── Load MetaPhlAn table ───────────────────────────────────────────────────
print("Loading MetaPhlAn table...")
mph = pd.read_csv(IN_MPH, sep='\t', index_col=0)
print(f"MetaPhlAn shape: {mph.shape}")

# Keep only species-level rows (s__), exclude UNKNOWN/UNCLASSIFIED
mph = mph[mph.index.str.contains(r's__', regex=True)]
mph = mph[~mph.index.str.contains(r't__', regex=True)]  # no strain level
print(f"Species rows: {len(mph)}")

# Strip _profile suffix from columns
mph.columns = mph.columns.str.replace('_profile', '', regex=False).str.strip()

# Match to our labeled samples
labeled_ids = set(df['External ID'].str.strip())
mph_ids = set(mph.columns)
overlap = labeled_ids & mph_ids
print(f"Species samples matched: {len(overlap)}/{len(labeled_ids)}")

matched = [c for c in mph.columns if c in labeled_ids]
mph_sub = mph[matched].T
mph_sub.index.name = 'External ID'
mph_sub = mph_sub.reset_index()

# ── Select top 50 most variable species ───────────────────────────────────
species_cols = [c for c in mph_sub.columns if c != 'External ID']
variances = mph_sub[species_cols].var()
top50 = variances.nlargest(50).index.tolist()
mph_top = mph_sub[['External ID'] + top50]
print(f"Top 50 variable species selected")

# ── Merge species into ML dataset ─────────────────────────────────────────
df2 = df.merge(mph_top, on='External ID', how='inner')
print(f"\nCombined dataset shape: {df2.shape}")
print(f"Samples after merge: {len(df2)}")

y      = df2['next_active'].values
groups = df2['Participant ID'].values

# Add temporal features for species too
print("Adding temporal features for species...")
new_frames = []
for pid, grp in df2.groupby('Participant ID'):
    grp = grp.sort_values('week_num').copy()
    sp_data = grp[top50]
    prev  = sp_data.shift(1)
    delta = sp_data - prev
    prev.columns  = [c + '_prev'  for c in top50]
    delta.columns = [c + '_delta' for c in top50]
    for sp in top50:
        mask = prev[sp + '_prev'].isna()
        prev.loc[mask, sp + '_prev']   = grp.loc[mask, sp].values
        delta.loc[mask, sp + '_delta'] = 0.0
    combined = pd.concat([grp, prev, delta], axis=1)
    new_frames.append(combined)

df3 = pd.concat(new_frames).reset_index(drop=True)

sp_snap  = top50
sp_all   = top50 + [c + '_prev' for c in top50] + [c + '_delta' for c in top50]
y        = df3['next_active'].values
groups   = df3['Participant ID'].values

ec_snap_cols  = [c for c in df3.columns if c in set(ec_snap)]
ec_all_cols   = [c for c in df3.columns if c in set(ec_all)]

feature_sets = {
    'ARG ECs only (330)'         : ec_snap_cols,
    'Species only (50)'          : sp_snap,
    'ARG + Species (380)'        : ec_snap_cols + sp_snap,
    'ARG + Species + Temporal'   : ec_all_cols + sp_all,
}

gkf = GroupKFold(n_splits=5)
rf  = RandomForestClassifier(n_estimators=300, class_weight='balanced',
                              random_state=42, n_jobs=-1)

# ── Cross-validation ───────────────────────────────────────────────────────
results  = []
roc_data = {}

for name, feat_cols in feature_sets.items():
    X = df3[feat_cols].values
    probas = cross_val_predict(rf, X, y, groups=groups,
                               cv=gkf, method='predict_proba')[:,1]
    auc = roc_auc_score(y, probas)
    fpr, tpr, _ = roc_curve(y, probas)
    roc_data[name] = (fpr, tpr, auc)
    results.append({'feature_set': name, 'auc': round(auc, 4)})
    print(f"{name:35s}  AUC = {auc:.4f}")

pd.DataFrame(results).to_csv(OUT_CV, index=False)
print(f"\nSaved: {OUT_CV}")

# ── Feature importances on best model ─────────────────────────────────────
best_feat = max(results, key=lambda x: x['auc'])['feature_set']
best_cols = feature_sets[best_feat]
print(f"\nFitting best model ({best_feat}) for importances...")
rf.fit(df3[best_cols].values, y)
fi = pd.DataFrame({'feature': best_cols, 'importance': rf.feature_importances_})
fi = fi.sort_values('importance', ascending=False).reset_index(drop=True)
fi.to_csv(OUT_FI, sep='\t', index=False)
print("Top 10 features:")
print(fi.head(10).to_string(index=False))

# ── Plot ───────────────────────────────────────────────────────────────────
fig, axes = plt.subplots(1, 2, figsize=(15, 6))
colors = ['#9E9E9E', '#2196F3', '#FF9800', '#4CAF50']

ax = axes[0]
for (name, (fpr, tpr, auc)), color in zip(roc_data.items(), colors):
    ax.plot(fpr, tpr, color=color, lw=2, label=f'{name}\nAUC={auc:.3f}')
ax.plot([0,1],[0,1],'k--', lw=1)
ax.set_xlabel('False Positive Rate')
ax.set_ylabel('True Positive Rate')
ax.set_title('IBD Flare Prediction ROC Curves\n(GroupKFold CV, n=5)')
ax.legend(loc='lower right', fontsize=8)
ax.grid(alpha=0.3)

ax = axes[1]
top20 = fi.head(20)
colors_bar = ['#2196F3' if not any(top20['feature'].iloc[i].startswith(s[:10])
              for s in top50) else '#FF9800'
              for i in range(len(top20))]
ax.barh(top20['feature'][::-1], top20['importance'][::-1],
        color=colors_bar[::-1], alpha=0.85)
ax.set_xlabel('Feature Importance')
ax.set_title(f'Top 20 Features\n({best_feat})')
ax.tick_params(axis='y', labelsize=7)
ax.grid(axis='x', alpha=0.3)

plt.tight_layout()
plt.savefig(OUT_FIG, dpi=150, bbox_inches='tight')
print(f"\nSaved: {OUT_FIG}")
print("\nDone.")
