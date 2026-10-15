import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
import argparse
import random
import yaml, os, re, shutil
from Bio import SeqIO
from contextlib import ExitStack


def add_arguments(parser):
    parser.add_argument("-r", "--ref", required=True, help="reference fasta file")
    parser.add_argument("-t", "--tree", required=True, help="defined newick tree with divergence rates")
    parser.add_argument("-p", "--prefix", required=True, help="prefix for output file naming, ex: sabin1 or sabin2")
    parser.add_argument("-o", "--output", required=True, help="Output destination for results. Folder will be made if not present.")
    parser.add_argument("-n", "--reps", required=False, help="Number of mutatant sequences per divergence rate in tree. ex: 10 repetition of 5 leaves will produce 50 mutated sequences.", default=10, type=int)
    parser.add_argument("-c", "--config", required=False, help="Configuration file for phastsim simulation parameters", default="configs/mutation_config.yaml")
    parser.add_argument("-v", "--verbose", required=False, help="To show PhastSim log", action="store_true")


def run(args):


    print(f"Running mutation on: {args.ref} \nTree: {args.tree} \nPrefix: {args.prefix} \nOutput: {args.output} \nRepetition: {args.reps}")

    # solid output
    OUTPUT_PATH = os.path.join(args.output, "")
    os.makedirs(OUTPUT_PATH, exist_ok=True)

    REP = args.reps  
    PREFIX = args.prefix
    REFERENCE = args.ref
    TREE = args.tree
    VERBOSE = args.verbose

    # loading params
    params = {}
    if args.config:
        with open(args.config, "r") as f:
            params = yaml.safe_load(f)

    # loading seed into params for nicer printout
    params["SEED"] = random.randint(1, 100000)

    # print params
    print("\nPhastSim parameters")
    items = [f"{k}: {v}" for k, v in params.items()]
    width = max(len(s) for s in items)
    for i in range(0, len(items), 4):
        print(" | ".join(s.ljust(width) for s in items[i:i + 4]))
    print("_" * width * 4 + "_"*9, end="\n\n")

    # Running phastsim
    def run_phastsim(i):
        cmd = [
            "phastSim",
            "--outpath", str(OUTPUT_PATH),
            "--outputFile", f"{PREFIX}_{i}",
            "--reference", str(REFERENCE),
            "--treeFile", str(TREE),
            "--scale", "1.0",
            "--seed", str(params["SEED"] + i),
            "--mutationRate", str(params["SUB_MODEL"]), str(params["TS"]), str(params["TV"]), str(params["A_FREQ"]), str(params["T_FREQ"]), str(params["G_FREQ"]), str(params["C_FREQ"]),
            "--indels",
            "--insertionRate", str(params["INSERTION_RATE_MODEL"]), str(params["INSERTION_RATE_VALUE"]),
            "--insertionLength", str(params["INSERTION_LEN_MODEL"]), str(params["INSERTION_LEN_VALUE"]),
            "--deletionRate", str(params["DELETION_RATE_MODEL"]), str(params["DELETION_RATE_VALUE"]),
            "--deletionLength", str(params["DELETION_LEN_MODEL"]), str(params["DELETION_LEN_VALUE"]),
            "--createFasta",
        ]
        result = subprocess.run(cmd, capture_output=True, text=True)
        return i, result.returncode, result.stderr, result.stdout

    print("Running phastSim:")
    with ThreadPoolExecutor(max_workers=8) as executor:
        futures = [executor.submit(run_phastsim, i) for i in range(1, REP + 1)]
        for future in as_completed(futures):
            i, returncode, stderr, stdout = future.result()
            if returncode != 0:
                print(f"Replicate {i} failed (exit code {returncode}):\n{stderr}")
            else:
                print(f"Replicate {i} done")
                if stderr.strip():
                    print(f"phastSim ERROR:: {stderr.strip()}")
                if stdout.strip():
                    if VERBOSE:
                        print(f"phastSim OUTPUT:{stdout.strip()}")
                if "--help" in stdout.strip():
                    print(f"phastSim ERROR:{stdout.strip()}")

    
    # extracting divergences from tree
    with open(args.tree) as f:
        newick = f.read()

    leaves = re.findall(r"[(,]([^:,()]+):", newick)
    # print(leaves)

    # Tidying PhastSim standard output
    fasta_dir = os.path.join(OUTPUT_PATH, "fasta")
    mut_dir = os.path.join(OUTPUT_PATH, "mut_text")
    os.makedirs(fasta_dir, exist_ok=True)
    os.makedirs(mut_dir, exist_ok=True)

    with ExitStack() as stack:
        outfiles = {
            leaf: stack.enter_context(
                open(os.path.join(fasta_dir, f"{leaf}.fasta"), "w")
            )
            for leaf in leaves
        }

        ref_written = set()
        for i in range(1, REP + 1):
            base = os.path.join(OUTPUT_PATH, f"{PREFIX}_{i}")
            fasta_path = base + ".fasta"
            txt_path = base + ".txt"

            if not os.path.exists(fasta_path):
                print(f"Warning: {fasta_path} not found, skipping replicate {i}")
                continue

            # parse each replicate once, route records to their leaf file
            for record in SeqIO.parse(fasta_path, "fasta"):
                if record.id not in outfiles:
                    continue
                if record.id.endswith("ref"):
                    if record.id in ref_written:
                        continue          # identical reference, already saved
                    ref_written.add(record.id)
                SeqIO.write(record, outfiles[record.id], "fasta")
                


            # remove the replicate fasta now that it has been split up
            os.remove(fasta_path)

            # move mutation text (full destination path overwrites if it exists)
            if os.path.exists(txt_path):
                shutil.move(txt_path, os.path.join(mut_dir, os.path.basename(txt_path)))

   
if __name__ == "__main__":
    parser = argparse.ArgumentParser(prog="ddns_simulation mutation")
    add_arguments(parser)
    run(parser.parse_args())