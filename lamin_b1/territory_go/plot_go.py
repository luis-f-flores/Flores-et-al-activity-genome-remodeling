"""Draw the consistently enriched CC terms in bicuculline LAD territory."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
import textwrap


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    selected = pd.read_csv(args.input/'tables/GO_CC_selected.tsv', sep='\t')
    data = pd.read_csv(args.input/'tables/GO_all_terms.tsv', sep='\t', low_memory=False)
    data = data[data.balanced.astype(str).str.lower().eq('true')]
    rows = []
    for record in selected.to_dict('records'):
        q = data[(data.contrast == record['contrast']) & (data.direction == record['direction']) & (data.ID == record['ID'])]
        assert len(q) == record['selections'] == record['significant_selections']
        assert q.passes_original_cutoffs.astype(str).str.lower().eq('true').all()
        record['median_gene_ratio'] = float((q.k/q.n).median())
        record['median_count'] = float(q.k.median())
        record['plotted_BH'] = float(q['p.adjust'].max())
        np.testing.assert_allclose(record['plotted_BH'], record['max_BH'], rtol=1e-12)
        rows.append(record)
    display = pd.DataFrame(rows)
    args.output.mkdir(parents=True, exist_ok=True)
    display.to_csv(args.output/'GO_display_terms.tsv', sep='\t', index=False)
    plt.rcParams.update({'font.size': 8, 'pdf.fonttype': 42})
    fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.1), layout='constrained')
    norm = Normalize(1.30103, 8)
    for ax, direction in zip(axes, ['gained', 'lost']):
        q = display[(display.contrast == 'Bic_vs_TTX') & (display.direction == direction)].sort_values('grouped_rank')
        ax.set_title(f'Bicuculline {direction} LADs', fontsize=8)
        if q.empty:
            ax.text(.5, .5, 'No terms passed', ha='center', va='center', transform=ax.transAxes)
            ax.axis('off')
            continue
        ax.scatter(q.median_gene_ratio, np.arange(len(q)), s=48*q.median_count/125,
                   c=-np.log10(q.plotted_BH.clip(lower=1e-300)), cmap='YlGnBu', norm=norm,
                   edgecolors='#385E7E', linewidths=.45)
        ax.set_yticks(range(len(q)), [textwrap.fill(x.capitalize(), 31) for x in q.Description])
        ax.invert_yaxis()
        ax.set_xlim(0, .1)
        ax.set_xlabel('Gene ratio')
        ax.grid(axis='x', color='#dddddd', linewidth=.4)
        ax.set_axisbelow(True)
    fig.colorbar(ScalarMappable(norm=norm, cmap='YlGnBu'), ax=axes, fraction=.025, label='−log10(max FDR)')
    fig.savefig(args.output/'Fig_1H.pdf')
    fig.savefig(args.output/'Fig_1H.png', dpi=300)
    plt.close(fig)


if __name__ == '__main__':
    main()
