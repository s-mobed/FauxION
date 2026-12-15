import io, os , re, random
import argparse, subprocess, yaml, shutil
from collections import Counter, defaultdict
from Bio import SeqIO

def add_arguments(parser):
    parser.add_argument("-t", "--tree", required=True, help="defined newick tree with divergence rates")
    parser.add_argument("-p", "--prefix", required=True, help="prefix for output file naming, ex: sabin1 or sabin2")
    parser.add_argument("-o", "--output", required=True, help="Output destination for results. Folder will be made if not present.")
    parser.add_argument("-n", "--reps", required=False, help="Number of mutatant sequences per divergence rate in tree. ex: 10 repetition of 5 leaves will produce 50 mutated sequences.", default=10, type=int)
    parser.add_argument("-c", "--config", required=False, help="Configuration file for Seq-gen simulation parameters", default="configs/mutate_config.yaml")
    parser.add_argument("-s", "--seed", required=False, help="Random seed for reproducibility. If not provided, a random seed will be generated.", type=int)
    parser.add_argument("-v", "--verbose", required=False, help="To show Seq-gen log", action="store_true")


def write_vcf(path, chrom, ref_seq, alt_seq):
    """Write a minimal VCF of the SNPs between two equal-length sequences."""
    with open(path, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write(f"##contig=<ID={chrom},length={len(ref_seq)}>\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for pos, (r, a) in enumerate(zip(ref_seq, alt_seq), start=1):
            if r != a:
                f.write(f"{chrom}\t{pos}\t.\t{r}\t{a}\t.\t.\t.\n")


def run(args):

    print(f"Running mutation on:\nTree: {args.tree} \nPrefix: {args.prefix} \nOutput: {args.output} \nRepetition: {args.reps}")

    # solid output
    OUTPUT_PATH = os.path.join(args.output, "")
    os.makedirs(OUTPUT_PATH, exist_ok=True)

    REP = args.reps
    PREFIX = args.prefix
    TREE = args.tree
    VERBOSE = args.verbose

    # loading params
    params = {}
    if args.config:
        with open(args.config, "r") as f:
            params = yaml.safe_load(f)

    # loading seed into params for nicer printout
    if args.seed is not None:
        params["SEED"] = args.seed
    else:
        params["SEED"] = random.randint(1, 100000)

    # print params
    print("\nSeq-gen parameters")
    items = [f"{k}: {v}" for k, v in params.items()]
    width = max(len(s) for s in items)
    for i in range(0, len(items), 4):
        print(" | ".join(s.ljust(width) for s in items[i:i + 4]))
    print("_" * width * 4 + "_"*9, end="\n\n")

    # reference and partitions
    with open(TREE) as phy:
        n_refs, L = phy.readline().split()       # number of refs, reference length
        chrom, ref_seq = phy.readline().split()  # reference name, then the sequence
        partition_text = phy.read()              # remaining lines: [size, rate]tree;
    L = int(L)
    ref_seq = ref_seq.upper()
    if len(ref_seq) != L:
        raise ValueError(f"Reference sequence length {len(ref_seq)} does not match length {L} in tree file")

    # [size, rate] -> (size, rate); rate defaults to 1.0 if only [size] is given
    partitions = [
        (int(size), float(rate) if rate else 1.0)
        for size, rate in re.findall(
            r"^\s*\[\s*(\d+)\s*(?:,\s*([-+0-9.eE]+))?\s*\]", partition_text, flags=re.MULTILINE
        )
    ]
    N_PARTITIONS = len(partitions)
    if N_PARTITIONS == 0:
        raise ValueError("No [size, rate] partitions found in tree file")
    total = sum(size for size, _ in partitions)
    if total != L:
        raise ValueError(f"Partitions sum to {total} bp but the reference is {L} bp")

    print(f"Partitions: {N_PARTITIONS}")
    start = 1
    for i, (size, rate) in enumerate(partitions, start=1):
        end = start + size - 1
        print(f"  {i}: {size} bp (positions {start}-{end}), mutation rate {rate}")
        start = end + 1
    print(f"  total: {total} bp\n")

    # Seq-gen command
    cmd = [
        "seq-gen",
        f"-m{params['MODEL']}",
        f"-t{params['TS_TV']}",
        f"-f{params['A_FREQ']},{params['C_FREQ']},{params['G_FREQ']},{params['T_FREQ']}",
        "-k1",
        f"-p{N_PARTITIONS}",
        f"-n{REP}",
        f"-z{params['SEED']}"
    ]
    if not VERBOSE:
        cmd.append("-q")

    print(f"Running seq-gen ...")

    with open(TREE) as tree:
        result = subprocess.run(cmd, stdin=tree, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(f"seq-gen failed (exit code {result.returncode}):\n{result.stderr}")
    if VERBOSE and result.stderr.strip():
        print(f"seq-gen LOG:\n{result.stderr.strip()}")

    ref_written = set()
    counts = Counter()
    
    # suffixes of reference leaves, which are saved only once
    REF_SUFFIXES = tuple(str(s) for s in params["REF_SUFFIXES"])

    records = defaultdict(list)

    # Tidying seq-gen's combined fasta output
    fasta_dir = os.path.join(OUTPUT_PATH, PREFIX, "fasta")

    os.makedirs(fasta_dir, exist_ok=True)


    for record in SeqIO.parse(io.StringIO(result.stdout), "fasta"):
        leaf = record.id

        # skipping empty leaf
        if leaf == "":
            continue

        # saving reference only once
        if leaf.endswith(REF_SUFFIXES):
            if leaf in ref_written:
                continue
            ref_written.add(leaf)

        counts[leaf] += 1
        name = f"{leaf}_{counts[leaf]}"
        alt_seq = str(record.seq).upper()

        record.id = name
        record.description = ""
        records[leaf].append(record)

        # VCF group per leaf
        vcf_dir = os.path.join(OUTPUT_PATH, PREFIX, "vcf", leaf)
        os.makedirs(vcf_dir, exist_ok=True)

        # one VCF per replicate, so nothing is overwritten
        write_vcf(os.path.join(vcf_dir, f"{name}.vcf"), chrom, ref_seq, alt_seq)

    # one FASTA per leaf, holding all of its replicates
    for leaf, recs in records.items():
        SeqIO.write(recs, os.path.join(fasta_dir, f"{leaf}.fasta"), "fasta")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        prog="fauxion mutate",
        description="Generate mutated reference FASTA sequences and ground-truth VCF files.",
    )
    add_arguments(parser)
    run(parser.parse_args())