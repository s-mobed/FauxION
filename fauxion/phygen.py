import os
import re
import warnings
import numpy as np
from Bio import SeqIO
import argparse

MIN_LEN = 50

SHAPES = {
    "flat":       dict(k=0,  bias=0),
    "concave":    dict(k=2,  bias=0),
    "convex":     dict(k=-2, bias=0),
    "left-bias":  dict(k=0,  bias=-2),
    "right-bias": dict(k=0,  bias=2),
}


def add_arguments(parser):
    parser.add_argument("-s", "--shape", required=False, help="Mutation distribution shape across reference", choices=list(SHAPES), default="flat")
    parser.add_argument("-r", "--reference", required=True, help="Reference sequence to be mutated")
    parser.add_argument("-o", "--output", required=True, help="Output directory")
    parser.add_argument("-n", "--name", required=False, help="Name of the output tree file. Default: tree.nwk", default="tree.nwk")
    parser.add_argument("-5", "--five_end", required=False, help="Distance from the 5' end that will not be mutated. Default: 0", default=0, type=int)
    parser.add_argument("-3", "--three_end", required=False, help="Distance from the 3' end that will not be mutated. Default: 0", default=0, type=int)
    parser.add_argument("-p", "--partitions", required=False, help="Number of partitions to split the distribution. Ignored for flat (one partition per mutable stretch). Default: 3", default=3, type=int)
    parser.add_argument("-u", "--unmutated_regions", required=False, help="Regions that will not be mutated (1-based, inclusive). Format: start1-end1,start2-end2,... Default: None", default=None)
    parser.add_argument("-d", "--divergence_max", required=False, help="Divergence of the most diverged leaf (substitutions/site). Default: 0.05", default=0.05, type=float)
    parser.add_argument("-i", "--divergence_interval", required=False, help="Divergence step between leaves. Leaves = max/interval + 1. Default: 0.01", default=0.01, type=float)
    parser.add_argument("--min_len", required=False, help=f"Minimum partition length. Default: {MIN_LEN}", default=MIN_LEN, type=int)


# --------------------------------------------------------------------------
# Partitioning
# --------------------------------------------------------------------------
def parse_regions(region_strs, ref_len):
    """'200-300' (1-based, inclusive) -> (199, 300) (0-based, half-open)."""
    out = []
    for r in region_strs:
        try:
            s, e = map(int, r.strip().split("-"))
        except ValueError:
            raise ValueError(f"Bad region '{r}'. Expected format: start-end")
        if not 1 <= s <= e <= ref_len:
            raise ValueError(f"Region '{r}' is outside the reference (1-{ref_len})")
        out.append((s - 1, e))
    return sorted(out)


def _union(intervals):
    out = []
    for s, e in sorted(intervals):
        if out and s <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def _gaps(zero, ref_len):
    gaps, pos = [], 0
    for s, e in zero:
        if s > pos:
            gaps.append((pos, s))
        pos = e
    if pos < ref_len:
        gaps.append((pos, ref_len))
    return gaps


def build_partitions(ref_len, unmutated_end, unmutated_regions, n_partitions,
                     k=0.0, bias=0.0, min_len=MIN_LEN):
    """
    Returns [(length, relative_rate), ...] covering the whole reference.

    - Unmutated ends/regions get a relative rate of 0.
    - Mutable partitions get a rate of ref_len / mutable_len (flat shape), so the
      length-weighted mean rate over the whole reference is 1. Other shapes
      redistribute that same total across the partitions.
    unmutated_regions: list of 0-based half-open (start, stop) tuples.
    """
    start, stop = unmutated_end[0], ref_len - unmutated_end[1]
    if start >= stop:
        raise ValueError("The 5' and 3' unmutated ends cover the whole reference")

    # 1. unmutated ("zero") runs: ends + holes, unioned
    zero = []
    if start > 0:
        zero.append((0, start))
    if stop < ref_len:
        zero.append((stop, ref_len))
    zero += [(max(s, start), min(e, stop))
             for s, e in sorted(unmutated_regions) if e > start and s < stop]
    zero = _union(zero)

    # mutable gaps that are too short get absorbed into the unmutated region
    for g in _gaps(zero, ref_len):
        if g[1] - g[0] < min_len:
            warnings.warn(f"Mutable gap {g[0]+1}-{g[1]} is shorter than {min_len} bp; "
                          f"treating it as unmutated.")
            zero.append(g)
    zero = _union(zero)

    bad = [(s + 1, e) for s, e in zero if e - s < min_len]
    if bad:
        raise ValueError(f"Unmutated regions shorter than {min_len} bp (1-based): {bad}")
    if not _gaps(zero, ref_len):
        raise ValueError("No mutable region left after applying unmutated ends/regions")

    # normalised rate for the mutable bases (computed after absorption)
    unmutated_len = sum(e - s for s, e in zero)
    mean_rate = (ref_len - unmutated_len) / ref_len

    # 2. equal-width partitions over the whole span (shape preserved)
    n_eff = max(1, min(n_partitions, (stop - start) // min_len))
    if n_eff < n_partitions:
        warnings.warn(f"Reduced partitions from {n_partitions} to {n_eff} "
                      f"to keep partitions >= {min_len} bp.")
    edges = np.linspace(start, stop, n_eff + 1).round().astype(int)

    t = np.linspace(-1, 1, n_eff)
    expo = -k * t**2 + bias * t
    w = np.exp(expo - expo.max())

    # 3. cut each mutable gap at partition edges, then merge slivers
    mutable = []
    for g0, g1 in _gaps(zero, ref_len):
        cuts = sorted({g0, g1} | {int(e) for e in edges if g0 < e < g1})
        segs = []
        for a, b in zip(cuts[:-1], cuts[1:]):
            part = min(int(np.searchsorted(edges, (a + b) / 2, side="right")) - 1,
                       n_eff - 1)
            segs.append([a, b, part])
        while len(segs) > 1:
            small = [i for i, s in enumerate(segs) if s[1] - s[0] < min_len]
            if not small:
                break
            i = min(small, key=lambda i: segs[i][1] - segs[i][0])
            nbrs = [j for j in (i - 1, i + 1) if 0 <= j < len(segs)]
            j = max(nbrs, key=lambda j: segs[j][1] - segs[j][0])
            lo, hi = sorted((i, j))
            segs[lo:hi + 1] = [[segs[lo][0], segs[hi][1], segs[j][2]]]
        mutable += segs

    # 4. rescale so the mean rate over mutable bases == mean_rate
    L = np.zeros(n_eff)
    for a, b, p in mutable:
        L[p] += b - a
    c = mean_rate * L.sum() / (w * L).sum()
    rates = c * w

    # 5. assemble in order and merge identical neighbours
    items = [(a, b, 0.0) for a, b in zero]
    items += [(a, b, round(float(rates[p]), 3)) for a, b, p in mutable]
    items.sort()

    out = []
    for a, b, r in items:
        if out and out[-1][1] == r:
            out[-1] = (out[-1][0] + (b - a), r)
        else:
            out.append((b - a, r))

    assert sum(l for l, _ in out) == ref_len
    assert all(l >= min_len for l, _ in out)
    return out


# --------------------------------------------------------------------------
# Tree
# --------------------------------------------------------------------------
def divergence_levels(div_max, div_interval):
    if div_interval <= 0:
        raise ValueError("divergence_interval must be > 0")
    if div_max < 0:
        raise ValueError("divergence_max must be >= 0")
    n = int(round(div_max / div_interval)) + 1
    return [round(i * div_interval, 10) for i in range(n)]


def make_tree(prefix, divergences):
    """
    Ladder tree with zero-length internal branches. Leaf i sits at divergences[i]
    from the root; leaf 0 is always the 0% divergence root. The final
    empty-named leaf (:0.0) closes the ladder, as in the example.
    """
    prefix = re.sub(r"[\s:;,()\[\]]", "_", prefix)
    bl = [f"{d:.2f}" for d in divergences]
    n = len(divergences)

    tree = f"({prefix}_{bl[-1].replace(".", "")}:{bl[-1]},:0.0)"
    for i in range(n - 2, -1, -1):
        leaf_div = str(bl[i]).replace(".", "")
        tree = f"({prefix}_{leaf_div}:{bl[i]},{tree}:0.0)"
    return tree + ";"


# --------------------------------------------------------------------------
# Run
# --------------------------------------------------------------------------
def run(args):
    print(f"Building run into {args.output}")
    os.makedirs(args.output, exist_ok=True)

    # reference sequence
    ref_seq = SeqIO.read(args.reference, "fasta")
    ref_id, seq = ref_seq.id, str(ref_seq.seq)
    ref_len = len(seq)
    print(f"Reference: {ref_id} | length: {ref_len}")

    # partitions: (length, relative_rate)
    unmutated_end = [args.five_end, args.three_end]
    region_strs = args.unmutated_regions.split(",") if args.unmutated_regions else []
    unmutated_regions = parse_regions(region_strs, ref_len)

    partitions = build_partitions(ref_len, unmutated_end, unmutated_regions,
                                  args.partitions, min_len=args.min_len,
                                  **SHAPES[args.shape])
    print(f"Shape: {args.shape} | Partitions (length, relative_rate): {partitions}")

    # one tree, shared by every partition
    divs = divergence_levels(args.divergence_max, args.divergence_interval)
    tree = make_tree(ref_id, divs)
    print(f"Leaves: {len(divs)} | Divergences: {divs}")

    # seq-gen input
    out_path = os.path.join(args.output, args.name)
    with open(out_path, "w") as fh:
        fh.write(f"1 {ref_len}\n")
        fh.write(f"{ref_id} {seq}\n")
        fh.write("1\n")
        for length, rate in partitions:
            fh.write(f"[{length},{rate:g}]{tree}\n")
    print(f"Wrote {out_path}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        prog="fauxion phygen",
        description="Generate seq-gen phylogenetic tree input for mutation simulation.",
    )
    add_arguments(parser)
    run(parser.parse_args())
    

