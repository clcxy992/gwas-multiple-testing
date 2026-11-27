"""Simulate two-sided marginal association tests with block correlation."""

import argparse
from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd
from scipy.stats import binomtest, norm

from thresholds import ALPHA, GWAS, METHODS, decisions

SEED = 20261115
BLOCKS = 5_000
BLOCK_SIZE = 20
M = BLOCKS * BLOCK_SIZE
SCENARIOS = (
    ('Null independent', 0., 0., 10_000, 0.),
    ('Null LD', .8, 0., 10_000, 0.),
    ('Mixed independent', 0., .001, 10_000, .05),
    ('Mixed LD', .8, .001, 10_000, .05),
    ('Smaller N', .8, .001, 2_500, .05),
    ('More signals', .8, .01, 10_000, .05),
    ('Larger effect', .8, .001, 10_000, .065),
)


def simulate_p(rho, proportion, n, effect, repetition):
    # Pair the random noise and block ranking across scenarios at each repetition.
    rng = np.random.default_rng([SEED, repetition])
    block_noise = rng.standard_normal((BLOCKS, 1))
    snp_noise = rng.standard_normal((BLOCKS, BLOCK_SIZE))
    block_order = rng.permutation(BLOCKS)
    active = np.zeros(BLOCKS, dtype=bool)
    active[block_order[:round(BLOCKS * proportion)]] = True
    z = np.sqrt(rho) * block_noise + np.sqrt(1 - rho) * snp_noise
    z[active] += np.sqrt(n) * effect
    return 2 * norm.sf(np.abs(z.ravel())), np.repeat(active, BLOCK_SIZE)


def summarize(replicates):
    rows = []
    for (scenario, method), group in replicates.groupby(['scenario', 'method'], sort=False):
        n = len(group)
        events = int(group.fwer_event.sum())
        interval = binomtest(events, n).proportion_ci(method='wilson')
        first = group.iloc[0]
        rows.append(dict(
            scenario=scenario, method=method, replicates=n, m=M, rho=first.rho,
            n=first.n, effect=first.effect, m0=first.m0, m1=M - first.m0,
            fwer=events / n, fwer_low=interval.low, fwer_high=interval.high,
            fdr=group.fdp.mean(), fdr_mcse=group.fdp.sem(),
            power=group.power.mean(), power_mcse=group.power.sem(),
            fpr=group.fpr.mean(), fpr_mcse=group.fpr.sem(),
            mean_tp=group.tp.mean(), mean_fp=group.fp.mean(), mean_discoveries=group.discoveries.mean(),
        ))
    return pd.DataFrame(rows)


def baseline_checks(summary):
    iid = summary.query("scenario == 'Null independent'").copy()
    cuts = np.array([ALPHA, ALPHA / M, np.nan, GWAS])
    expected = -np.expm1(M * np.log1p(-cuts))
    expected[2] = ALPHA
    iid['theoretical_fwer'] = expected
    iid['within_wilson_95'] = iid.theoretical_fwer.between(iid.fwer_low, iid.fwer_high)
    return iid[['method', 'replicates', 'fwer', 'fwer_low', 'fwer_high',
                'theoretical_fwer', 'within_wilson_95']]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replicates', type=int, default=1000)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    if args.replicates < 2:
        parser.error('--replicates must be at least 2')
    args.out.mkdir(parents=True, exist_ok=True)
    start = perf_counter()
    rows = []
    for scenario, rho, prop, n, effect in SCENARIOS:
        for repetition in range(1, args.replicates + 1):
            p, truth = simulate_p(rho, prop, n, effect, repetition)
            m1 = int(truth.sum())
            m0 = M - m1
            masks, _ = decisions(p)
            for method, mask in zip(METHODS, masks):
                discoveries = int(mask.sum())
                tp = int(np.count_nonzero(mask & truth))
                fp = discoveries - tp
                rows.append((scenario, repetition, method, rho, n, effect, m0,
                             discoveries, tp, fp, int(fp > 0), fp / max(discoveries, 1),
                             tp / m1 if m1 else np.nan, fp / m0))
        print(f'{scenario}: {args.replicates} replicates, elapsed {perf_counter() - start:.1f}s', flush=True)

    replicates = pd.DataFrame(rows, columns=['scenario', 'replicate', 'method', 'rho', 'n',
                              'effect', 'm0', 'discoveries', 'tp', 'fp', 'fwer_event',
                              'fdp', 'power', 'fpr'])
    summary = summarize(replicates)
    assert (replicates.discoveries == replicates.tp + replicates.fp).all()
    null = replicates.query('m0 == @M')
    assert (null.fdp == null.fwer_event).all()
    replicates.to_csv(args.out / 'simulation_replicates.tsv', sep='\t', index=False, na_rep='NA')
    summary.to_csv(args.out / 'simulation_summary.tsv', sep='\t', index=False, na_rep='NA')
    checks = baseline_checks(summary)
    checks.to_csv(args.out / 'simulation_calibration.tsv', sep='\t', index=False)
    print(checks.to_string(index=False))


if __name__ == '__main__':
    main()
