#!/usr/bin/env python3
"""Average windowed variant distribution across all VCF files in a directory."""
import argparse
import glob, gzip
import os, re, sys
import numpy as np


def add_arguments(parser):
    parser.add_argument("directory", help="Directory containing .vcf / .vcf.gz files")
    parser.add_argument("-w", "--window", type=int, default=20, help="Window size (default 20)")


def read_vcf(path):
    """Return (positions, contig ID, contig length) from one VCF."""
    opener = gzip.open(path, "rt") if path.endswith(".gz") else open(path)
    positions, chrom, length = [], None, None
    with opener as fh:
        for line in fh:
            if line.startswith("##contig"):
                m = re.search(r"ID=([^,>]+).*?length=(\d+)", line)
                if m and chrom is None:
                    chrom, length = m.group(1), int(m.group(2))
            elif not line.startswith("#") and line.strip():
                positions.append(int(line.split("\t", 2)[1]))
    return positions, chrom, length


def run(args):
    files = sorted(glob.glob(os.path.join(args.directory, "*.vcf")) +
                   glob.glob(os.path.join(args.directory, "*.vcf.gz")))
    if not files:
        sys.exit(f"No .vcf or .vcf.gz files found in {args.directory}")

    # read all files; chrom and length come from the first header
    data = []
    chrom = length = None
    for fp in files:
        pos, c, l = read_vcf(fp)
        data.append(pos)
        if chrom is None:
            chrom, length = c, l
    if chrom is None:
        sys.exit("No ##contig=<ID=...,length=...> line found in the VCF header")

    # per-file window counts
    n_win = -(-length // args.window)                   # ceil division
    M = np.zeros((len(files), n_win))
    for i, pos in enumerate(data):
        p = np.array(pos, dtype=int)
        p = p[(p >= 1) & (p <= length)]
        M[i] = np.bincount((p - 1) // args.window, minlength=n_win)[:n_win]

    totals = M.sum(axis=1)
    mean = M.mean(axis=0)
    sd = M.std(axis=0, ddof=1) if len(files) > 1 else np.zeros(n_win)
    starts = np.arange(0, length, args.window)
    wlen = np.minimum(args.window, length - starts)

    # report
    print(f"Contig: {chrom} | Length: {length} | Files: {len(files)} | Window: {args.window}")
    print(f"Variants per file: mean {totals.mean():.1f} "
          f"(min {totals.min():.0f}, max {totals.max():.0f}) "
          f"| Divergence: {totals.mean() / length:.4f}\n")

    print(f"{'window':<17}{'mean':>9}{'sd':>9}{'rate':>9}  distribution")
    peak = max(mean.max(), 1e-12)
    for s, e, m, sdv, wl in zip(starts, starts + wlen, mean, sd, wlen):
        bar = "█" * int(40 * m / peak)
        print(f"{s + 1:>7}-{e:<9}{m:>9.3f}{sdv:>9.3f}{m / wl:>9.4f}  {bar}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        prog="fauxion view",
        description="Inspect average windowed variant distributions across VCF files.",
    )
    add_arguments(parser)
    run(parser.parse_args())