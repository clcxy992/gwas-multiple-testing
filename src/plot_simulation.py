"""Plot Monte Carlo estimates and representative null QQ plots."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

from height import draw_qq
from simulate import M, SCENARIOS, simulate_p
from thresholds import ALPHA, COLORS, METHODS


def performance(summary, out):
    scenarios = [scenario[0] for scenario in SCENARIOS]
    labels = ['Null\nindependent', 'Null\nLD', 'Mixed\nindependent', 'Mixed\nLD',
              'Smaller\nN', 'More\nsignals', 'Larger\neffect']
    x = np.arange(len(scenarios))
    fig, panels = plt.subplots(3, 1, figsize=(10.8, 8.2), sharex=True, layout='constrained')
    for ax, metric in zip(panels, ('fwer', 'fdr', 'power')):
        if metric != 'power':
            ax.axhline(ALPHA, color='#818991', ls='--', linewidth=1)
        for offset, method, color in zip(np.linspace(-.27, .27, 4), METHODS, COLORS):
            rows = summary.query('method == @method').set_index('scenario').loc[scenarios]
            mean = rows[metric].to_numpy()
            if metric == 'fwer':
                low, high = rows.fwer_low.to_numpy(), rows.fwer_high.to_numpy()
            else:
                margin = 1.96 * rows[f'{metric}_mcse'].to_numpy()
                low, high = np.clip(mean - margin, 0, 1), np.clip(mean + margin, 0, 1)
                if metric == 'fdr':
                    null = rows.m1.eq(0).to_numpy()
                    low[null], high[null] = rows.fwer_low.to_numpy()[null], rows.fwer_high.to_numpy()[null]
            ax.errorbar(x + offset, mean, yerr=np.maximum([mean - low, high - mean], 0),
                        fmt='o', markersize=5, capsize=3, color=color, label=method)
        ax.set(ylim=(-.025, 1.055), ylabel=metric.upper() if metric != 'power' else 'Power',
               yticks=[0, .25, .5, .75, 1])
        ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
        ax.grid(axis='y', color='#e3e6e8', lw=.65)
    panels[0].legend(ncols=4, loc='upper center', bbox_to_anchor=(.5, 1.24), frameon=False)
    panels[1].text(-.42, .082, '5%', color='#515a66', fontsize=8)
    panels[0].text(-.42, .082, '5%', color='#515a66', fontsize=8)
    panels[2].text(.5, .49, 'Power undefined\nunder the global null', ha='center', color='#515a66', fontsize=9)
    panels[2].set_xticks(x, labels=labels)
    fig.suptitle(f'Block-correlated simulation  |  {M:,} tests  |  {summary.replicates.iloc[0]:,} replicates per scenario',
                 weight='bold')
    fig.supxlabel('95% Monte Carlo intervals. Dashed lines mark the nominal 5% error target.')
    fig.savefig(out / 'simulation_performance.png', dpi=210)
    plt.close(fig)


def qq(out):
    fig, panels = plt.subplots(1, 2, figsize=(9.5, 4.3), sharey=True, layout='constrained')
    for ax, (scenario, rho, prop, n, effect) in zip(panels, SCENARIOS[:2]):
        p, _ = simulate_p(rho, prop, n, effect, repetition=1)
        draw_qq(ax, -np.log10(p), scenario)
    fig.suptitle(f'Global null QQ plots  |  Replicate 1  |  {M:,} tests', weight='bold')
    fig.savefig(out / 'simulation_null_qq.png', dpi=210)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    summary = pd.read_csv(args.out / 'simulation_summary.tsv', sep='\t')
    performance(summary, args.out)
    qq(args.out)


if __name__ == '__main__':
    main()
