"""Recreate the upstream-reference summary in thesis Tables 8.1 and 8.3, not TabDDPM training.
Requires Python 3 and matplotlib. Run from any working directory.
"""
from pathlib import Path
import csv
from decimal import Decimal, ROUND_HALF_UP
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
with (root / 'macro-f1-results.csv').open(newline='', encoding='utf-8') as file:
    rows = list(csv.DictReader(file))
errors = []
fig, axes = plt.subplots(1, 2, figsize=(11, 4.7), sharey=True)
for ax, dataset in zip(axes, ('Diabetes', 'Churn2')):
    group = [r for r in rows if r['dataset'] == dataset]
    mean_gap = sum(abs(Decimal(r['real_test']) - Decimal(r['synthetic_test'])) for r in group) / len(group)
    errors.append(mean_gap)
    print(dataset, 'mean gap:', mean_gap, 'utility:', 100 * (1 - mean_gap))
    y = list(range(len(group)))
    real = [float(r['real_test']) for r in group]
    synthetic = [float(r['synthetic_test']) for r in group]
    for i, a, b in zip(y, real, synthetic):
        ax.plot([a,b],[i,i], color='#a9b8bc', lw=2, zorder=1)
    ax.scatter(real,y, color='#155B68', s=58, label='Real-trained', zorder=2)
    ax.scatter(synthetic,y, color='#B66C48', s=58, marker='D', label='Synthetic-trained', zorder=3)
    ax.set_yticks(y, [r['classifier'] for r in group]); ax.set_xlim(0.54,0.82)
    ax.set_title(dataset, loc='left', fontweight='bold', color='#155B68')
    ax.set_xlabel('Test macro F1'); ax.grid(axis='x', alpha=.2)
    ax.spines[['top','right','left']].set_visible(False)
    ax.tick_params(axis='y', length=0)
axes[0].invert_yaxis()
handles, labels = axes[0].get_legend_handles_labels()
fig.legend(handles, labels, loc='upper center', bbox_to_anchor=(.5,.91), ncol=2, frameon=False)
fig.suptitle('Reference predictive utility on held-out real data', fontsize=17, fontweight='bold', color='#155B68', y=.99)
fig.text(.5,.015,'Source: thesis Tables 8.1 and 8.3. Points are upstream multi-seed reference averages.',ha='center',fontsize=9,color='#53666b')
fig.subplots_adjust(left=.16,right=.97,top=.76,bottom=.15,wspace=.16)
fig.savefig(root/'classifier-comparison.png', dpi=180, bbox_inches='tight', facecolor='white')
mean = sum(errors)/len(errors)
print('Overall mean gap:', mean, 'utility:', (100*(1-mean)).quantize(Decimal('.01'), rounding=ROUND_HALF_UP))
