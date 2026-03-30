"""
Script 07 - Pre-flare ARG Association Analysis (Wilcoxon Test)
==============================================================
In patients who experience flares, compares ARG EC abundances at:
  - Pre-flare visits (next visit = active)  n=164
  - Stable visits    (next visit = stable)  n=409

Uses Wilcoxon rank-sum test per EC with Benjamini-Hochberg FDR correction.
Focuses on the 37 patients who have >=1 flare and >=4 visits.

Input:  results/ml_dataset.tsv   (snapshot, no temporal)
Output: results/arg_wilcoxon.tsv
        figures/07_arg_associations.png
"""
import pandas as pd
import numpy as np
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy import stats
from statsmodels.stats.multitest import multipletests

BASE    = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IN      = os.path.join(BASE, "results", "ml_dataset.tsv")
OUT_TSV = os.path.join(BASE, "results", "arg_wilcoxon.tsv")
OUT_FIG = os.path.join(BASE, "figures", "07_arg_associations.png")
os.makedirs(os.path.join(BASE, "figures"), exist_ok=True)

# ── Load & subset to flaring patients ─────────────────────────────────────
df = pd.read_csv(IN, sep='\t')
meta_cols = ['Participant ID', 'External ID', 'diagnosis',
             'week_num', 'hbi', 'sccai', 'fecalcal', 'active', 'next_active']
ec_cols = [c for c in df.columns if c not in meta_cols]

counts = df.groupby('Participant ID').size()
flares = df.groupby('Participant ID')['next_active'].sum()
eligible = (counts >= 4) & (flares >= 1)
sub = df[df['Participant ID'].isin(eligible[eligible].index)].copy()

pre   = sub[sub['next_active'] == 1]
stable = sub[sub['next_active'] == 0]
print(f"Flaring patients: {sub['Participant ID'].nunique()}")
print(f"Pre-flare samples: {len(pre)},  Stable samples: {len(stable)}")

# ── Wilcoxon rank-sum test per EC ─────────────────────────────────────────
results = []
for ec in ec_cols:
    a = pre[ec].values
    b = stable[ec].values
    # Only test if EC is detected in >5% of either group
    if (a > 0).mean() < 0.05 and (b > 0).mean() < 0.05:
        continue
    stat, pval = stats.ranksums(a, b)
    # Log2 fold change: mean pre-flare / mean stable (add pseudocount)
    lfc = np.log2((a.mean() + 1e-6) / (b.mean() + 1e-6))
    results.append({
        'ec': ec,
        'mean_preflare': round(a.mean(), 4),
        'mean_stable':   round(b.mean(), 4),
        'log2fc':        round(lfc, 4),
        'pval':          pval
    })

res = pd.DataFrame(results)
_, fdr, _, _ = multipletests(res['pval'], method='fdr_bh')
res['fdr'] = fdr
res = res.sort_values('pval').reset_index(drop=True)

sig = res[res['fdr'] < 0.05]
print(f"\nTotal ECs tested:        {len(res)}")
print(f"Significant (FDR<0.05):  {len(sig)}")
if len(sig) > 0:
    print("\nTop significant ECs:")
    print(sig[['ec','log2fc','pval','fdr']].head(15).to_string(index=False))

res.to_csv(OUT_TSV, sep='\t', index=False)
print(f"\nSaved: {OUT_TSV}")

# ── Volcano plot + top box plots ───────────────────────────────────────────
fig = plt.figure(figsize=(16, 6))

# Volcano plot
ax1 = fig.add_subplot(1, 2, 1)
colors_v = ['#F44336' if (fdr < 0.05 and lfc > 0)
            else '#2196F3' if (fdr < 0.05 and lfc < 0)
            else '#BDBDBD'
            for fdr, lfc in zip(res['fdr'], res['log2fc'])]
ax1.scatter(res['log2fc'], -np.log10(res['pval'] + 1e-300),
            c=colors_v, alpha=0.7, s=20, edgecolors='none')
ax1.axhline(-np.log10(0.05), color='black', linestyle='--', lw=1, alpha=0.5)
ax1.axvline(0, color='black', linestyle='-', lw=0.5, alpha=0.3)
ax1.set_xlabel('Log2 Fold Change (pre-flare / stable)')
ax1.set_ylabel('-log10(p-value)')
ax1.set_title(f'ARG ECs: Pre-flare vs Stable\n'
              f'Red=higher pre-flare, Blue=lower pre-flare\n'
              f'Significant (FDR<0.05): {len(sig)}')
ax1.grid(alpha=0.2)

# Annotate top 5
for _, row in res[res['fdr'] < 0.05].head(5).iterrows():
    label = row['ec'].split(':')[0]
    ax1.annotate(label, (row['log2fc'], -np.log10(row['pval'] + 1e-300)),
                fontsize=6, ha='center', va='bottom',
                xytext=(0, 3), textcoords='offset points')

# Box plots of top 6 significant ECs
ax2 = fig.add_subplot(1, 2, 2)
if len(sig) >= 1:
    top_ecs = sig.head(6)['ec'].tolist()
    n = len(top_ecs)
    positions_pre    = np.arange(n) * 3
    positions_stable = np.arange(n) * 3 + 1

    bp1 = ax2.boxplot([pre[ec].values for ec in top_ecs],
                       positions=positions_pre, widths=0.7,
                       patch_artist=True,
                       boxprops=dict(facecolor='#FFCDD2'),
                       medianprops=dict(color='#F44336', lw=2),
                       flierprops=dict(marker='.', markersize=2))
    bp2 = ax2.boxplot([stable[ec].values for ec in top_ecs],
                       positions=positions_stable, widths=0.7,
                       patch_artist=True,
                       boxprops=dict(facecolor='#BBDEFB'),
                       medianprops=dict(color='#2196F3', lw=2),
                       flierprops=dict(marker='.', markersize=2))

    ax2.set_xticks(np.arange(n) * 3 + 0.5)
    ax2.set_xticklabels([ec.split(':')[0] for ec in top_ecs],
                         rotation=30, ha='right', fontsize=8)
    ax2.set_ylabel('Abundance (CPM)')
    ax2.set_title('Top Significant ARG ECs\n(Red=pre-flare, Blue=stable)')
    ax2.legend([bp1['boxes'][0], bp2['boxes'][0]],
               ['Pre-flare', 'Stable'], loc='upper right', fontsize=8)
    ax2.grid(axis='y', alpha=0.3)
else:
    ax2.text(0.5, 0.5, 'No significant ECs\nat FDR < 0.05',
             ha='center', va='center', transform=ax2.transAxes, fontsize=12)
    ax2.set_title('Top Significant ARG ECs')

plt.tight_layout()
plt.savefig(OUT_FIG, dpi=150, bbox_inches='tight')
print(f"Saved: {OUT_FIG}")
print("\nDone.")
