"""The same four decision rules for the real and simulated GWAS."""

import numpy as np

ALPHA = 0.05
GWAS = 5e-8
METHODS = ('Unadjusted', 'Bonferroni', 'BH', 'Fixed GWAS')
COLORS = ('#515a66', '#a23b32', '#166b63', '#3456a5')


def decisions(p):
    """Return masks in method order and the largest observed BH discovery P."""
    ordered = np.sort(p)
    m = p.size
    ranks = np.arange(1, m + 1)
    passing = np.flatnonzero(ordered <= (ALPHA * ranks) / m)
    bh_cutoff = float(ordered[passing[-1]]) if passing.size else None
    bh = p <= bh_cutoff if bh_cutoff is not None else np.zeros(m, dtype=bool)
    return (p < ALPHA, p <= ALPHA / m, bh, p < GWAS), bh_cutoff
