"""Calculate regression curves and plotting summaries from continuous RNA results."""
from pathlib import Path
import argparse
import json
import numpy as np
import pandas as pd
from scipy import stats


def fit(x, y):
    f = stats.linregress(x, y)
    xx = np.linspace(min(x), max(x), 151)
    residual = y - (f.intercept + f.slope * x)
    se = np.sqrt(np.sum(residual**2) / (len(x) - 2))
    ci = stats.t.ppf(.975, len(x) - 2) * se * np.sqrt(
        1 / len(x) + (xx - np.mean(x))**2 / np.sum((x - np.mean(x))**2))
    yy = f.intercept + f.slope * xx
    return dict(x=xx.tolist(), y=yy.tolist(), lo=(yy-ci).tolist(), hi=(yy+ci).tolist())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, required=True, help='Output from continuous_rna.py.')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    read = lambda name: pd.read_csv(args.inputs/name, sep='\t', float_precision='round_trip')
    panels = {'M03': [], 'S06': []}
    prom, body = read('promoter_points.tsv'), read('gene_body_points.tsv')
    for tp in (1, 6, 24):
        d = prom[prom.timepoint == tp].sort_values('gene_id')
        x, y = d.delta_mCG_percent.to_numpy(), d.RNA_change.to_numpy()
        result = stats.pearsonr(x, y)
        scaled = stats.linregress((x-x.min())/(x.max()-x.min())-.5, y)
        panels['M03'].append(dict(tp=tp, n=len(d), x=x.tolist(), y=y.tolist(),
                                 r=result[0], p=result[1], R2=result[0]**2,
                                 slope=scaled.slope, se=scaled.stderr, fit=fit(x, y)))
    for cohort in ('differentially_methylated', 'DEG_subset'):
        for tp in (1, 6, 24):
            d = body[(body.timepoint == tp) & (body.cohort == cohort)]
            x, y = d.delta_mCG_percent.to_numpy(), d.RNA_change.to_numpy()
            result = stats.pearsonr(x, y)
            panels['S06'].append(dict(tp=tp, cohort=cohort, n=len(d), x=x.tolist(), y=y.tolist(),
                                     r=result[0], p=result[1], fit=fit(x, y)))
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output/'panel_data.json').write_text(json.dumps(panels, allow_nan=False), encoding='utf-8')


if __name__ == '__main__':
    main()
