"""Compare four rules on the public Yengo 2022 GRCh37 height release."""

import argparse
from decimal import Decimal
from hashlib import md5
from itertools import combinations
import json
from pathlib import Path
import platform

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd
import scipy

from thresholds import ALPHA, COLORS, GWAS, METHODS, decisions

FILE = 'GCST90245992_buildGRCh37.tsv'
URL = 'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90245001-GCST90246000/GCST90245992/' + FILE
MD5 = '9fb7ecdc658f4067a17584efaaf6eea5'
SEED = 20261115
CHR, BP = 'chromosome', 'base_pair_location'
EA, OA, P = 'effect_allele', 'other_allele', 'p_value'
COLS = [CHR, BP, EA, OA, 'beta', 'standard_error', 'effect_allele_frequency', P, 'variant_id', 'n']


def get_family(path):
    checksum = md5()
    with path.open('rb') as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b''):
            checksum.update(chunk)
    if checksum.hexdigest() != MD5:
        raise ValueError(f'{path}: MD5 {checksum.hexdigest()} differs from EBI MD5 {MD5}')

    counts = dict(input_rows=0, invalid_or_non_autosomal_coordinate=0,
                  non_biallelic_snp=0, invalid_p=0)
    kept = []
    for chunk in pd.read_csv(path, sep='\t', usecols=COLS, dtype={P: str}, chunksize=200_000):
        counts['input_rows'] += len(chunk)
        chunk[CHR] = pd.to_numeric(chunk[CHR], errors='coerce')
        chunk[BP] = pd.to_numeric(chunk[BP], errors='coerce')
        coordinate = chunk[CHR].isin(range(1, 23)) & (chunk[BP] > 0) & (chunk[BP] % 1 == 0)
        allele = chunk[EA].isin(list('ACGT')) & chunk[OA].isin(list('ACGT')) & chunk[EA].ne(chunk[OA])
        p = pd.to_numeric(chunk[P], errors='coerce').to_numpy()
        valid_p = np.isfinite(p) & (p >= 0) & (p <= 1)
        counts['invalid_or_non_autosomal_coordinate'] += int((~coordinate).sum())
        counts['non_biallelic_snp'] += int((coordinate & ~allele).sum())
        counts['invalid_p'] += int((coordinate & allele & ~valid_p).sum())
        kept.append(chunk.loc[coordinate & allele & valid_p])

    family = pd.concat(kept, ignore_index=True)
    family = family.astype({CHR: 'int64', BP: 'int64'})
    before = len(family)
    family = family.drop_duplicates(ignore_index=True)
    counts['exact_duplicates'] = before - len(family)
    allele_pair = family[EA] + family[OA]
    allele_pair = allele_pair.where(family[EA] < family[OA], family[OA] + family[EA])
    if family.assign(allele_pair=allele_pair).duplicated([CHR, BP, 'allele_pair']).any():
        raise ValueError('Conflicting records share a chromosome, position, and allele pair')

    # Python float preserves subnormal P values. Decode rare underflows from their original text.
    p = family[P].astype(float).to_numpy()
    logp = np.zeros(len(family))
    positive = p > 0
    logp[positive] = -np.log10(p[positive])
    for index in np.flatnonzero(~positive):
        value = Decimal(family[P].iat[index])
        if value <= 0:
            raise ValueError('A published P=0 requires a source-supported upper bound')
        logp[index] = float(-value.log10())
    counts['p_underflows_with_positive_source_value'] = int((~positive).sum())
    counts['m'] = len(family)
    excluded = ('invalid_or_non_autosomal_coordinate', 'non_biallelic_snp', 'invalid_p', 'exact_duplicates')
    assert counts['input_rows'] == counts['m'] + sum(counts[key] for key in excluded)
    return family, p, logp, counts


def manhattan(family, p, logp, masks, cuts, out):
    chromosome = family[CHR].to_numpy()
    position = family[BP].to_numpy()
    lengths = family.groupby(CHR)[BP].max().reindex(range(1, 23)).to_numpy()
    offsets = np.r_[0, np.cumsum(lengths[:-1] + 4_000_000)]
    x = (position + offsets[chromosome - 1]) / 1e6
    discoveries = np.logical_or.reduce(masks)
    rng = np.random.default_rng(SEED)
    fig, (ax, zoom) = plt.subplots(1, 2, figsize=(13.2, 5.3), layout='constrained',
                                    gridspec_kw={'width_ratios': [5, 1]})
    for ch in range(1, 23):
        background = np.flatnonzero((chromosome == ch) & ~discoveries)
        sample = rng.choice(background, min(1400, background.size), replace=False)
        priority = np.flatnonzero((chromosome == ch) & discoveries)
        color = ('#283b52', '#718aa4')[ch % 2]
        ax.scatter(x[sample], logp[sample], s=2, alpha=.28, color=color, linewidths=0, rasterized=True)
        ax.scatter(x[priority], logp[priority], s=3, alpha=.56, color=color, linewidths=0, rasterized=True)
    for method, color, cutoff in zip(METHODS, COLORS, cuts):
        if cutoff is None or cutoff <= 0:
            continue
        height = -np.log10(cutoff)
        ax.axhline(height, color=color, lw=1.2, ls='--', label=f'{method}  {cutoff:.3g}')
        if method in ('Bonferroni', 'Fixed GWAS'):
            zoom.axhline(height, color=color, lw=1.8, ls='--')
    close = -np.log10([cuts[1], cuts[3]])
    zoom.set(ylim=(close.min() - .12, close.max() + .12), xticks=[], title='Threshold detail')
    zoom.set_ylabel(r'$-\log_{10}(P)$')
    ax.legend(loc='upper right', framealpha=.95, fontsize=9)
    ax.set_xticks((offsets + lengths / 2) / 1e6, labels=range(1, 23), fontsize=8)
    ax.set(xlabel='Chromosome (GRCh37)', ylabel=r'$-\log_{10}(P)$', ylim=(0, logp.max() * 1.15))
    ax.set_yscale('symlog', linthresh=12, linscale=1.45)
    ax.set_yticks([0, 2, 4, 6, 8, 12, 30, 100, 300, 1000],
                  labels=[0, 2, 4, 6, 8, 12, 30, 100, 300, 1000])
    fig.suptitle(f'Adult height GWAS  |  GCST90245992  |  {p.size:,} SNP tests', weight='bold')
    fig.supxlabel(r'Y-axis is linear through 12 and logarithmic above 12. All discoveries are shown.')
    fig.savefig(out / 'height_manhattan.png', dpi=210)
    plt.close(fig)


def height_figures(p, logp, results, cuts, out):
    fig, ax = plt.subplots(figsize=(8.2, 4.6), layout='constrained')
    bars = ax.bar(METHODS, results.discoveries, color=COLORS)
    ax.bar_label(bars, labels=[f'{value:,}' for value in results.discoveries], padding=4)
    ax.set(ylabel='SNP discoveries', ylim=(0, results.discoveries.max() * 1.15),
           title=f'Height GWAS discoveries  |  {p.size:,} tests')
    fig.savefig(out / 'height_discoveries.png', dpi=210)
    plt.close(fig)

    grid = np.geomspace(1e-12, .1, 401)
    ordered = np.sort(p)
    fig, ax = plt.subplots(figsize=(8.2, 4.6), layout='constrained')
    ax.plot(grid, np.searchsorted(ordered, grid, 'right') / p.size, color='#283b52', lw=2)
    for name, color, cutoff in zip(METHODS, COLORS, cuts):
        if cutoff is not None and cutoff > 0:
            ax.axvline(cutoff, color=color, ls='--', label=name)
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.set(xscale='log', xlabel='Raw P-value threshold', ylabel='Fraction of SNPs selected',
           title='Height GWAS  |  Threshold sensitivity')
    ax.legend(loc='upper left', fontsize=9)
    fig.savefig(out / 'height_sensitivity.png', dpi=210)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.4, 5.1), layout='constrained')
    draw_qq(ax, logp, 'Adult height  |  GCST90245992')
    ax.set_yscale('symlog', linthresh=8, linscale=1.3)
    ax.set_yticks([0, 2, 4, 6, 8, 20, 100, 300, 1000],
                  labels=[0, 2, 4, 6, 8, 20, 100, 300, 1000])
    fig.supxlabel('Observed axis is linear through 8 and logarithmic above 8.', fontsize=9)
    fig.savefig(out / 'height_qq.png', dpi=210)
    plt.close(fig)


def draw_qq(ax, logp, title):
    m = logp.size
    indices = np.unique(np.r_[np.arange(min(500, m)), np.geomspace(1, m, 1500).astype(int) - 1])
    expected = -np.log10((indices + .5) / m)
    observed = np.sort(logp)[::-1][indices]
    ax.plot([0, expected.max()], [0, expected.max()], color='#787f88', ls='--', label='Uniform reference')
    ax.scatter(expected, observed, s=5, color='#3456a5', alpha=.65, label='Observed')
    ax.set(xlabel=r'Expected $-\log_{10}(P)$', ylabel=r'Observed $-\log_{10}(P)$', title=title)
    ax.legend(fontsize=8)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    family, p, logp, counts = get_family(args.input)
    masks, bh_cutoff = decisions(p)
    cuts = (ALPHA, ALPHA / p.size, bh_cutoff, GWAS)
    totals = [int(mask.sum()) for mask in masks]
    assert not (masks[1] & ~masks[2]).any()
    results = pd.DataFrame(dict(method=METHODS, raw_p_cutoff=cuts, comparison=('<', '<=', '<=', '<'),
                                m=p.size, discoveries=totals, share=np.array(totals) / p.size))
    overlap = []
    for i, j in combinations(range(len(METHODS)), 2):
        intersection = int((masks[i] & masks[j]).sum())
        union = totals[i] + totals[j] - intersection
        overlap.append((METHODS[i], METHODS[j], intersection, union, intersection / union if union else np.nan))
    pairs = pd.DataFrame(overlap, columns=['method_a', 'method_b', 'intersection', 'union', 'jaccard'])
    results.to_csv(args.out / 'height_discovery_counts.tsv', sep='\t', index=False, na_rep='NA')
    pairs.to_csv(args.out / 'height_overlap.tsv', sep='\t', index=False, na_rep='NA')
    manifest = dict(accession='GCST90245992', input_url=URL, input_md5=MD5, reference='GRCh37',
                    columns=COLS, cleanup=counts, alpha=ALPHA, bh_q=ALPHA, background_seed=SEED,
                    versions=dict(python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__,
                                  scipy=scipy.__version__, matplotlib=matplotlib.__version__))
    (args.out / 'height_manifest.json').write_text(json.dumps(manifest, indent=2) + '\n', encoding='utf-8')
    manhattan(family, p, logp, masks, cuts, args.out)
    height_figures(p, logp, results, cuts, args.out)
    print(json.dumps(counts))
    print(results.to_string(index=False))


if __name__ == '__main__':
    main()
