from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
from scipy.stats import spearmanr

root = Path(__file__).resolve().parents[1]
inputs = root / 'results' / 'e_tabm_1202'
dest = root / 'results' / 'figures'
dest.mkdir(parents=True, exist_ok=True)
data = pd.read_csv(inputs / 'E_TABM_1202_observations.csv')
result = pd.read_csv(inputs / 'E_TABM_1202_spearman.csv').iloc[0]
assert len(data) == result.n == data['sample'].nunique() == 97
assert abs(spearmanr(data.CKM, data.score).statistic - result.rho) < 1e-12
plt.rcParams.update({'font.size': 10, 'pdf.fonttype': 42, 'axes.spines.top': False,
                     'axes.spines.right': False})
fig, ax = plt.subplots(figsize=(6.5, 4.5), layout='constrained')
groups = [
    ('Neg', 'Fusion-negative', '#386c9b', 'o', 55),
    ('Pax3', 'PAX3–FOXO1', '#b24d1c', '^', 31),
    ('Pax7', 'PAX7–FOXO1', '#087c69', 's', 10),
    ('Ncoa1', 'NCOA1 rearrangement', '#7b4991', 'D', 1),
]
for category, label, colour, marker, n in groups:
    rows = data.loc[data.fusion.eq(category)]
    assert len(rows) == n
    ax.scatter(rows.CKM, rows.score, label=f'{label} (n = {n})', color=colour,
               marker=marker, s=33, alpha=.84, linewidth=.35, edgecolors='white')
ax.set(xlabel='CKM expression (RMA log₂ scale)', ylabel='16-gene metabolic score')
ax.set_title('External cohort E-TABM-1202', loc='left', fontweight='bold', pad=23)
ax.text(0, 1.017, f'Spearman ρ = {result.rho:.3f}  (95% CI {result.CI_lower:.3f} to {result.CI_upper:.3f})',
        transform=ax.transAxes, va='bottom')
ax.legend(title='Fusion category', loc='upper center', bbox_to_anchor=(.5, -.17),
          ncol=2, frameon=False, fontsize=9)
ax.margins(x=.05, y=.08)
for ext in ('pdf', 'png'):
    fig.savefig(dest / f'Figura_validacion_RMS_E_TABM_1202.{ext}', dpi=600)
