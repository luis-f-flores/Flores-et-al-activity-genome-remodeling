"""Calculate and draw the gene and activity-class TPM heatmaps."""
from pathlib import Path
import argparse
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'expression'))
from kcl_tpm import calculate, cluster_trajectories, COLS, CLASSES


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    z, activity = calculate(args.inputs, args.output/'tables')
    order = pd.read_csv(args.inputs/'TPM_gene_order.csv')
    plt.rcParams.update({'font.size': 9, 'pdf.fonttype': 42})
    fig = plt.figure(figsize=(7.1, 4.2), layout='constrained')
    grid = fig.add_gridspec(1, 3, width_ratios=[1, .42, 1])
    axes = [fig.add_subplot(grid[0, 0]), fig.add_subplot(grid[0, 2])]
    trajectory_axis = fig.add_subplot(grid[0, 1])
    for ax, values, limits, title in zip(axes, (z, activity), ((-2.5, 2.5), (-2, 2)), ('Differentially expressed\ngenes', 'Activity-response\nclasses')):
        im = ax.imshow(values, aspect='auto', interpolation='nearest', cmap='RdBu_r', vmin=limits[0], vmax=limits[1], rasterized=True)
        ax.set_title(title)
        ax.set_xticks(range(len(COLS)), COLS, rotation=90, fontsize=7)
        fig.colorbar(im, ax=ax, shrink=.6, label='Row Z score of log2(TPM + 1)')
    axes[0].set_yticks([])
    boundaries = np.flatnonzero(order.Cluster.to_numpy()[1:] != order.Cluster.to_numpy()[:-1])+.5
    for y in boundaries: axes[0].axhline(y, color='black', linewidth=.4)
    trajectories = cluster_trajectories(z, order)
    colors = ['#35499c', '#e8797d', '#a3292c', '#8db5d9', '#793692']
    sizes = order.groupby('Cluster',sort=False).size().to_numpy()
    centers = np.cumsum(sizes)-sizes/2-.5
    bound = np.max(np.abs(trajectories[['0','1','6','Recovery']].to_numpy()))*1.08
    height = min(sizes)*.36
    for cluster,center,color in zip(order.Cluster.drop_duplicates(), centers, colors):
        trajectory_axis.plot([0,3],[center,center],color='#dddddd',lw=.4)
        for treatment,linestyle in [('M','--'),('K','-')]:
            values = trajectories[(trajectories.cluster==cluster)&(trajectories.condition==treatment)][['0','1','6','Recovery']].iloc[0].to_numpy()
            trajectory_axis.plot(range(4),center-values/bound*height,color=color,lw=.8,ls=linestyle)
    trajectory_axis.set(ylim=(len(order)-.5,-.5),xlim=(-.1,3.1),yticks=[])
    trajectory_axis.set_xticks(range(4),['0','1','6','R'],fontsize=7)
    trajectory_axis.set_title('Cluster trajectories\nMean Z',fontsize=9)
    trajectory_axis.spines[:].set_visible(False)
    from matplotlib.lines import Line2D
    trajectory_axis.legend(handles=[Line2D([],[],color='black',ls='-',label='KCl'),Line2D([],[],color='black',ls='--',label='Mannitol')],loc='upper center',bbox_to_anchor=(.5,-.10),frameon=False,fontsize=7)
    axes[1].set_yticks(range(len(CLASSES)), CLASSES)
    fig.savefig(args.output/'Fig_5.pdf')
    fig.savefig(args.output/'Fig_5.png', dpi=300)
    plt.close(fig)


if __name__ == '__main__':
    main()
