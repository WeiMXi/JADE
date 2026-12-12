#!/usr/bin/env python3
"""Plot one exported spectrum as SVG."""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('table', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.suffix.lower() != '.svg':
        parser.error('output must have the .svg suffix')
    with args.table.open() as f:
        header = next((line[1:].split() for line in f if line.startswith('# E_lo_MeV ')), None)
    if header is None:
        parser.error('missing spectrum column header')
    obs = 'data' if 'data' in header else 'measured'
    try:
        lo, hi, data, pred = np.loadtxt(args.table, ndmin=2,
            usecols=[header.index(k) for k in ('E_lo_MeV', 'E_hi_MeV', obs, 'total_prediction')]).T
    except ValueError as exc:
        parser.error(str(exc))
    widths = hi - lo
    if not len(lo) or not all(np.all(np.isfinite(x)) for x in (lo, hi, data, pred)) or np.any(widths <= 0):
        parser.error('expected finite observations, predictions and positive bin widths')
    fig, ax = plt.subplots(figsize=(6, 3.5), layout='constrained')
    ax.hlines(pred / widths, lo, hi, color='C0', label='Prediction')
    ax.plot((lo + hi) / 2, data / widths, 'o', ms=2, color='black', label='Data')
    ax.set(xlabel='Reconstructed energy [MeV]', ylabel='Events / MeV')
    ax.legend(frameon=False)
    fig.savefig(args.output, format='svg')


if __name__ == '__main__':
    main()
