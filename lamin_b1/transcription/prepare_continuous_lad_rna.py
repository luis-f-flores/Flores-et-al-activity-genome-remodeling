"""Link assessed gene TSSs to baseline Lamin B1 states."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

GROUPS = [[0, 1], [2, 3, 4], [5, 6, 7]]



def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ['signals', 'decoded', 'genes', 'output']:
        p.add_argument('--' + key, type=Path, required=True)
    a = p.parse_args()
    a.output.mkdir(parents=True, exist_ok=True)
    signals = np.load(a.signals)
    states = np.load(a.decoded)['states']
    genes = pd.read_csv(a.genes, sep='\t', low_memory=False)
    genes = genes[genes.annotation_status == 'unique'].copy()
    index = {(str(c), int(s)): i for i, (c, s) in
             enumerate(zip(signals['chromosome'], signals['start']))}
    genes['bin_index'] = [index.get((str(c), int(t) // 30000 * 30000), -1)
                          for c, t in zip(genes.chromosome, genes.tss0)]
    genes = genes[genes.bin_index >= 0].copy()
    genes['state'] = states[genes.bin_index.to_numpy(int)][:, GROUPS[0]].max(1)
    genes[['gene_id', 'state']].to_csv(a.output / 'baseline_genes_states.tsv', sep='\t', index=False)



if __name__ == '__main__':
    main()
