"""
Script 05 - Flare Prediction: Random Forest with Patient-Aware CV
=================================================================
Trains a Random Forest to predict IBD flare at the next visit using
ARG EC features (snapshot + temporal).

Cross-validation: GroupKFold(n_splits=5) grouped by Participant ID
— ensures no patient appears in both train and test folds.

Compares three feature sets:
  1. Snapshot only   (330 EC values)
  2. Temporal only   (330 delta + 330 mean2)
  3. Full            (all 1320 features)

Outputs:
  results/cv_results.csv          — per-fold AUC scores
  results/feature_importances.tsv — top features ranked
  figures/05_ml_results.png       — ROC curves + feature importance plot
"""
import pandas as pd
import numpy as np
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import GroupKFold, cross_val_predict
from sklearn.metrics import roc_auc_score, roc_curve, classification_report
from sklearn.preprocessing import label_binarize

BASE    = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IN      = os.path.join(BASE, "results", "ml_dataset_temporal.tsv")
OUT_CV  = os.path.join(BASE, "results", "cv_results.csv")
OUT_FI  = os.path.join(BASE, "results", "feature_importances.tsv")
OUT_FIG = os.path.join(BASE, "figures", "05_ml_results.png")
os.makedirs(os.path.join(BASE, "figures"), exist_ok=True)

# ── Load ───────────────────────────────────────────────────────────────────
df = pd.read_csv(IN, sep='\t')
meta_cols = ['Participant ID', 'External ID', 'diagnosis',
             'week_num', 'hbi', 'sccai', 'fecalcal', 'active', 'next_active']

all_ec    = [c for c in df.columns if c not in meta_cols]
snap_ec   = [c for c in all_ec if not c.endswith(('_prev','_delta','_mean2'))]
temp_ec   = [c for c in all_ec if c.endswith(('_delta','_mean2'))]

y      = df['next_active'].values
groups = df['Participant ID'].values

feature_sets = {
    'Snapshot (330)' : snap_ec,
    'Temporal (660)' : temp_ec,
    'Full (1320)'    : all_ec,
}

gkf = GroupKFold(n_splits=5)
rf  = RandomForestClassifier(n_estimators=300, class_weight='balanced',
                              random_state=42, n_jobs=-1)

# ── Cross-validation ───────────────────────────────────────────────────────
results = []
roc_data = {}

for name, feat_cols in feature_sets.items():
    X = df[feat_cols].values
    probas = cross_val_predict(rf, X, y, groups=groups,
                               cv=gkf, method='predict_proba')[:,1]
    auc = roc_auc_score(y, probas)
    fpr, tpr, _ = roc_curve(y, probas)
    roc_data[name] = (fpr, tpr, auc)
    results.append({'feature_set': name, 'auc': round(auc, 4)})
    print(f"{name:20s}  AUC = {auc:.4f}")

cv_df = pd.DataFrame(results)
cv_df.to_csv(OUT_CV, index=False)
print(f"\nSaved: {OUT_CV}")

# ── Feature importances (fit on full data) ────────────────────────────────
print("\nFitting full model for feature importances...")
X_full = df[all_ec].values
rf.fit(X_full, y)
fi = pd.DataFrame({'feature': all_ec, 'importance': rf.feature_importances_})
fi = fi.sort_values('importance', ascending=False).reset_index(drop=True)
fi.to_csv(OUT_FI, sep='\t', index=False)
print(f"Top 10 features:")
print(fi.head(10).to_string(index=False))

# ── Plot ───────────────────────────────────────────────────────────────────
fig, axes = plt.subplots(1, 2, figsize=(14, 6))

# ROC curves
ax = axes[0]
colors = ['#2196F3', '#FF9800', '#4CAF50']
for (name, (fpr, tpr, auc)), color in zip(roc_data.items(), colors):
    ax.plot(fpr, tpr, color=color, lw=2, label=f'{name}  AUC={auc:.3f}')
ax.plot([0,1],[0,1],'k--', lw=1)
ax.set_xlabel('False Positive Rate')
ax.set_ylabel('True Positive Rate')
ax.set_title('Flare Prediction ROC Curves\n(GroupKFold CV, n=5)')
ax.legend(loc='lower right', fontsize=9)
ax.grid(alpha=0.3)

# Top 20 feature importances
ax = axes[1]
top20 = fi.head(20)
bars = ax.barh(top20['feature'][::-1], top20['importance'][::-1],
               color='#4CAF50', alpha=0.8)
ax.set_xlabel('Feature Importance')
ax.set_title('Top 20 ARG Features\n(Full RF model)')
ax.tick_params(axis='y', labelsize=7)
ax.grid(axis='x', alpha=0.3)

plt.tight_layout()
plt.savefig(OUT_FIG, dpi=150, bbox_inches='tight')
print(f"\nSaved: {OUT_FIG}")
print("\nDone.")
