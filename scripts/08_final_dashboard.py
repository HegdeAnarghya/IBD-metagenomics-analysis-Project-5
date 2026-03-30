"""
Script 08 - Final Dashboard
============================
Combines all key results into a single publication-ready figure:

  Panel A: ML prediction performance (ARG ECs vs Species vs Combined)
  Panel B: Volcano plot — ARG ECs pre-flare vs stable (negative result)
  Panel C: Volcano plot — Species pre-flare vs stable (positive result)
  Panel D: Box plots of top 5 significant species pre-flare vs stable

Input:  results/cv_results_combined.csv
        results/arg_wilcoxon.tsv
        results/ml_dataset.tsv
        data/hmp2_metaphlan_merged.tsv
Output: figures/08_final_dashboard.png
"""
import pandas as pd
import numpy as np
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from scipy import stats
from statsmodels.stats.multitest import multipletests

BASE    = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IN_CV   = os.path.join(BASE, "results", "cv_results_combined.csv")
IN_ARG  = os.path.join(BASE, "results", "arg_wilcoxon.tsv")
IN_ML   = os.path.join(BASE, "results", "ml_dataset.tsv")
IN_MPH  = os.path.join(BASE, "data", "hmp2_metaphlan_merged.tsv")
OUT_FIG = os.path.join(BASE, "figures", "08_final_dashboard.png")
os.makedirs(os.path.join(BASE, "figures"), exist_ok=True)

# ── Rebuild species associations ───────────────────────────────────────────
df = pd.read_csv(IN_ML, sep='\t')
mph = pd.read_csv(IN_MPH, sep='\t', index_col=0)
mph = mph[mph.index.str.contains(r's__') & ~mph.index.str.contains(r't__')]
mph.columns = mph.columns.str.replace('_profile', '', regex=False).str.strip()

counts = df.groupby('Participant ID').size()
flares = df.groupby('Participant ID')['next_active'].sum()
eligible = (counts >= 4) & (flares >= 1)
sub = df[df['Participant ID'].isin(eligible[eligible].index)]
matched = [c for c in mph.columns if c in set(sub['External ID'])]
mph_sub = mph[matched].T.reset_index()
mph_sub.columns.values[0] = 'External ID'
sub2 = sub.merge(mph_sub, on='External ID', how='inner')
pre    = sub2[sub2['next_active'] == 1]
stable = sub2[sub2['next_active'] == 0]

sp_cols = [c for c in mph_sub.columns if c != 'External ID']
sp_results = []
for sp in sp_cols:
    a, b = pre[sp].values, stable[sp].values
    if (a > 0).mean() < 0.05 and (b > 0).mean() < 0.05:
        continue
    stat, pval = stats.ranksums(a, b)
    lfc = np.log2((a.mean() + 1e-6) / (b.mean() + 1e-6))
    sp_results.append({'species': sp, 'log2fc': round(lfc, 3), 'pval': pval,
                       'a': a, 'b': b})
sp_res = pd.DataFrame([{k: v for k, v in r.items() if k not in ('a','b')}
                        for r in sp_results])
_, fdr, _, _ = multipletests(sp_res['pval'], method='fdr_bh')
sp_res['fdr'] = fdr
sp_res = sp_res.sort_values('pval').reset_index(drop=True)
sp_sig = sp_res[sp_res['fdr'] < 0.05]

# Short names for species
def short_name(s):
    parts = s.split('|')
    return parts[-1].replace('s__', '').replace('_', ' ')

# ── Load pre-computed results ──────────────────────────────────────────────
cv   = pd.read_csv(IN_CV)
arg  = pd.read_csv(IN_ARG, sep='\t')

# ── Figure layout ──────────────────────────────────────────────────────────
fig = plt.figure(figsize=(18, 12))
gs  = gridspec.GridSpec(2, 3, figure=fig, hspace=0.45, wspace=0.35)

# ── Panel A: AUC bar chart ─────────────────────────────────────────────────
ax_a = fig.add_subplot(gs[0, 0])
colors_a = ['#9E9E9E', '#2196F3', '#FF9800', '#4CAF50']
bars = ax_a.bar(range(len(cv)), cv['auc'], color=colors_a, alpha=0.85, width=0.6)
ax_a.axhline(0.5, color='red', linestyle='--', lw=1.5, label='Random (AUC=0.5)')
ax_a.set_xticks(range(len(cv)))
ax_a.set_xticklabels([s.replace(' (', '\n(') for s in cv['feature_set']],
                      fontsize=7.5, ha='center')
ax_a.set_ylabel('AUC (GroupKFold CV, n=5)')
ax_a.set_title('A. Flare Prediction Performance\n(Cross-patient, n=84 patients)',
               fontweight='bold', fontsize=10)
ax_a.set_ylim(0.3, 0.7)
ax_a.legend(fontsize=8)
for bar, val in zip(bars, cv['auc']):
    ax_a.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.005,
              f'{val:.3f}', ha='center', va='bottom', fontsize=8)
ax_a.grid(axis='y', alpha=0.3)

# ── Panel B: ARG EC volcano ────────────────────────────────────────────────
ax_b = fig.add_subplot(gs[0, 1])
arg_sig = arg[arg['fdr'] < 0.05]
colors_b = ['#BDBDBD'] * len(arg)
ax_b.scatter(arg['log2fc'], -np.log10(arg['pval'] + 1e-300),
             c=colors_b, alpha=0.6, s=15, edgecolors='none')
ax_b.axhline(-np.log10(0.05), color='black', linestyle='--', lw=1, alpha=0.5)
ax_b.axvline(0, color='black', lw=0.5, alpha=0.3)
ax_b.set_xlabel('Log2 Fold Change (pre-flare / stable)')
ax_b.set_ylabel('-log10(p-value)')
ax_b.set_title(f'B. ARG EC Functions: Pre-flare vs Stable\n'
               f'Significant FDR<0.05: {len(arg_sig)}/330 (negative result)',
               fontweight='bold', fontsize=10)
ax_b.grid(alpha=0.2)
ax_b.text(0.05, 0.95, 'No significant\nARG ECs', transform=ax_b.transAxes,
          fontsize=10, va='top', color='#B71C1C',
          bbox=dict(boxstyle='round', facecolor='#FFEBEE', alpha=0.8))

# ── Panel C: Species volcano ───────────────────────────────────────────────
ax_c = fig.add_subplot(gs[0, 2])
colors_c = ['#2196F3' if (f < 0.05 and l < 0)
            else '#F44336' if (f < 0.05 and l > 0)
            else '#BDBDBD'
            for f, l in zip(sp_res['fdr'], sp_res['log2fc'])]
ax_c.scatter(sp_res['log2fc'], -np.log10(sp_res['pval'] + 1e-300),
             c=colors_c, alpha=0.7, s=20, edgecolors='none')
ax_c.axhline(-np.log10(0.05), color='black', linestyle='--', lw=1, alpha=0.5)
ax_c.axvline(0, color='black', lw=0.5, alpha=0.3)
for _, row in sp_sig.iterrows():
    ax_c.annotate(short_name(row['species']),
                  (row['log2fc'], -np.log10(row['pval'] + 1e-300)),
                  fontsize=6, ha='right', va='bottom',
                  xytext=(-3, 2), textcoords='offset points',
                  style='italic')
ax_c.set_xlabel('Log2 Fold Change (pre-flare / stable)')
ax_c.set_ylabel('-log10(p-value)')
ax_c.set_title(f'C. Species: Pre-flare vs Stable\n'
               f'Significant FDR<0.05: {len(sp_sig)}/173 (depleted pre-flare)',
               fontweight='bold', fontsize=10)
ax_c.grid(alpha=0.2)

# ── Panel D: Box plots of top 5 significant species ───────────────────────
ax_d = fig.add_subplot(gs[1, :])
top5 = sp_sig.head(5)['species'].tolist()
n = len(top5)
w = 0.35
x = np.arange(n)

pre_means  = [pre[sp].values  for sp in top5]
stab_means = [stable[sp].values for sp in top5]

bp1 = ax_d.boxplot(pre_means, positions=x - w/2, widths=w*0.85,
                    patch_artist=True,
                    boxprops=dict(facecolor='#FFCDD2'),
                    medianprops=dict(color='#F44336', lw=2),
                    flierprops=dict(marker='.', markersize=2, alpha=0.4))
bp2 = ax_d.boxplot(stab_means, positions=x + w/2, widths=w*0.85,
                    patch_artist=True,
                    boxprops=dict(facecolor='#BBDEFB'),
                    medianprops=dict(color='#2196F3', lw=2),
                    flierprops=dict(marker='.', markersize=2, alpha=0.4))

# Significance stars
for i, sp in enumerate(top5):
    row = sp_sig[sp_sig['species'] == sp].iloc[0]
    stars = '***' if row['fdr'] < 0.001 else '**' if row['fdr'] < 0.01 else '*'
    y_max = max(pre[sp].max(), stable[sp].max()) * 1.05
    ax_d.text(i, y_max, stars, ha='center', va='bottom', fontsize=11,
              color='#212121')

ax_d.set_xticks(x)
ax_d.set_xticklabels([short_name(sp) for sp in top5],
                      fontsize=9, style='italic')
ax_d.set_ylabel('Relative Abundance (MetaPhlAn %)')
ax_d.set_title('D. Protective Commensals Depleted Before IBD Flares\n'
               '(37 flaring patients, pre-flare n=164, stable n=409; * FDR<0.05)',
               fontweight='bold', fontsize=10)
ax_d.legend([bp1['boxes'][0], bp2['boxes'][0]],
            ['Pre-flare (week T, next visit active)',
             'Stable   (week T, next visit stable)'],
            loc='upper right', fontsize=9)
ax_d.grid(axis='y', alpha=0.3)

fig.suptitle('Gut Resistome and Microbiome Dynamics Preceding IBD Flares\n'
             'HMP2/IBDMDB Cohort — 84 IBD patients, 1046 WGS timepoints',
             fontsize=13, fontweight='bold', y=1.01)

plt.savefig(OUT_FIG, dpi=150, bbox_inches='tight')
print(f"Saved: {OUT_FIG}")
print("\nDone.")
