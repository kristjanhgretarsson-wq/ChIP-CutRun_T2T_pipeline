#!/usr/bin/env python
"""Background level of a ChIP relative to its input, for the background-centered track.

readCount scaling makes log2(ChIP/input) = 0 the genome-wide average. For a broad mark
(H3K36me2) most reads sit in large domains, so unmarked regions come out negative.
This script measures how far below: the ChIP/input ratio in the ChIP's own background.
The bigwig step then scales the ChIP by 2^-offset in bamCompare, so 0 = background.

  windows     = consecutive bins summed (ChIP CPM, input CPM; missing = 0), with the
                even and the odd bins of each window kept apart
  mappable    = windows with input >= MIN_INPUT_FRAC x median input (even bins)
  background  = the QUANTILE fraction of mappable windows with the lowest ChIP CPM
                (even bins)
  offset      = log2( sum ChIP CPM / sum input CPM ) over the background windows,
                measured on the odd bins

Why: in single 1 kb background bins many ChIP read counts are 0, and their log2
ratio is set by the pseudocount and the input depth (e.g. log2(1/3)), not by the
ChIP background. A ratio of totals over windows avoids that. Choosing the lowest
windows and measuring them on the same counts would also select low noise and bias
the offset down (more for shallow samples), so selection and measurement use
different bins.

Writes OFFSET_OUT: offset_log2, background_windows, mappable_windows.
Needs numpy and pyBigWig (both come with deepTools).
"""
import argparse
import sys

import numpy as np
import pyBigWig


def binned(bw, chrom, length, bin_size):
    """Per-bin values of a bigWig written with the same bin size (0 where absent)."""
    out = np.zeros((length + bin_size - 1) // bin_size)
    for start, end, value in bw.intervals(chrom) or []:
        out[start // bin_size:(end + bin_size - 1) // bin_size] = value
    return out


def windows(values, per_window, parity):
    """Sum the even (parity 0) or odd (parity 1) bins of consecutive windows."""
    n = len(values) // per_window * per_window
    return values[:n].reshape(-1, per_window)[:, parity::2].sum(axis=1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--chip-cpm", required=True)
    ap.add_argument("--input-cpm", required=True)
    ap.add_argument("--offset-out", required=True)
    ap.add_argument("--bin", type=int, default=1000, help="bin size the bigWigs were written with")
    ap.add_argument("--window", type=int, default=50000, help="window for the background estimate (bp)")
    ap.add_argument("--quantile", type=float, default=0.2)
    ap.add_argument("--min-input-frac", type=float, default=0.5)
    ap.add_argument("--skip-chroms", default="chrM chrY", help="space-separated, ignored for the background")
    a = ap.parse_args()

    chip = pyBigWig.open(a.chip_cpm)
    inp = pyBigWig.open(a.input_cpm)
    skip = set(a.skip_chroms.split())
    per_window = max(2, a.window // a.bin)

    c_sel, i_sel, c_mea, i_mea = [], [], [], []
    for chrom, length in chip.chroms().items():
        if chrom in skip or chrom not in inp.chroms():
            continue
        cb = binned(chip, chrom, length, a.bin); ib = binned(inp, chrom, length, a.bin)
        c_sel.append(windows(cb, per_window, 0)); i_sel.append(windows(ib, per_window, 0))
        c_mea.append(windows(cb, per_window, 1)); i_mea.append(windows(ib, per_window, 1))
    c = np.concatenate(c_sel); i = np.concatenate(i_sel)
    c_m = np.concatenate(c_mea); i_m = np.concatenate(i_mea)

    covered = i > 0
    if not covered.any():
        sys.exit("no windows with input coverage")
    mappable = i >= a.min_input_frac * np.median(i[covered])
    if mappable.sum() < 100:
        sys.exit(f"only {mappable.sum()} mappable windows - check the input CPM track")
    order = np.argsort(c[mappable], kind="stable")          # lowest ChIP first; ties don't inflate the set
    n_bg = max(1, int(round(a.quantile * mappable.sum())))
    bg_idx = np.flatnonzero(mappable)[order[:n_bg]]
    chip_sum, input_sum = c_m[bg_idx].sum(), i_m[bg_idx].sum()
    if chip_sum <= 0:
        sys.exit("no ChIP coverage at all in the background windows - try a larger --window or --quantile")
    offset = float(np.log2(chip_sum / input_sum))
    print(f"windows of {per_window * a.bin} bp | mappable: {mappable.sum()} | background: {n_bg} "
          f"(lowest {a.quantile:.0%} ChIP CPM)")
    print(f"background ChIP/input = {chip_sum / input_sum:.4f}  ->  offset log2 = {offset:.4f}")

    with open(a.offset_out, "w") as fh:
        fh.write("offset_log2\tbackground_windows\tmappable_windows\n")
        fh.write(f"{offset:.5f}\t{n_bg}\t{int(mappable.sum())}\n")


if __name__ == "__main__":
    main()
