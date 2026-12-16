import argparse
import subprocess
import csv, os, shutil, yaml
from datetime import datetime
from Bio import SeqIO
import random
from concurrent.futures import ThreadPoolExecutor, as_completed


# get date for default run name
# date = datetime.now().strftime("%Y-%m-%d_%H:%M")
date = datetime.now().strftime("%Y-%m-%d")

def add_arguments(parser):
    parser.add_argument("-c", "--config", required=False, help="Config file", default="configs/build_config.yaml")
    parser.add_argument("-r", "--recipe", required=True, help="Recipe file for ddns run")
    parser.add_argument("-m", "--mutants", required=True, help="Folder containing mutant sequences")
    parser.add_argument("-o", "--output", required=True, help="Output directory")
    parser.add_argument("-n", "--name", required=False, help=f"Run name, this will be the output folder. Default: DDNS_run_{date}", default=f'DDNS_run_{date}')


def make_fastq(ref,quantity,quality,CR,params,out_path):
    Q = params['quality'][quality]
    length = f"{params['length']['size']},{params['length']['stdev']}"

    cmd = [
        "badread","simulate",
        "--reference", str(ref),
        "--quantity", str(quantity), 
        "--length", str(length),
        "--junk_reads", str(Q['JR']),
        "--random_reads", str(Q['RR']),
        "--chimeras", str(CR),
        "--glitches", str(Q['G']),
    ]
    with open(out_path, "w") as out:
        result = subprocess.run(cmd, stdout=out, stderr=subprocess.PIPE, text=True)
    return result.returncode, result.stderr
    

def run(args):
    print(f"Building run from {args.config} into {args.output}")

    # build ddns run directory
    RUN_DIR = os.path.join(args.output,args.name)
    REF_DIR = os.path.join(RUN_DIR,"barcode_references")
    FASTQ_DIR = os.path.join(RUN_DIR,"fastq_pass")
    GT_VCF_DIR = os.path.join(RUN_DIR, "GT_VCFs")
    os.makedirs(RUN_DIR, exist_ok=True)
    os.makedirs(REF_DIR, exist_ok=True)
    os.makedirs(FASTQ_DIR, exist_ok=True)
    os.makedirs(GT_VCF_DIR, exist_ok=True)

    # parsing config
    params = {}
    if args.config:
        with open(args.config, "r") as f:
            params = yaml.safe_load(f)

    print('-----------------')
    print('CONFIG PARAMETERS')
    print('-----------------')
    for group, section in params.items():
        print(f"[{group}]")
        if isinstance(section, dict):
            width = max(len(k) for k in section)
            for k, v in section.items():
                print(f"  {k.ljust(width)} : {v}")
        else:
            print(f"  {section}")

    # make barcode.csv
    barcode_csv = os.path.join(RUN_DIR, 'barcodes.csv')
    with open(args.recipe, newline="") as infile, open(barcode_csv, "w", newline="") as outfile:
        reader = csv.reader(infile)
        writer = csv.writer(outfile)

        header = next(reader)
        writer.writerow([header[0], "sample"])

        for row in reader:
            writer.writerow(row[:2])

    # run through recipe
    jobs = []
    with open(args.recipe, newline="") as f:
        reader = csv.reader(f)
        next(reader)  # header
        for row in reader:
            barcode, combination, abundance, quantity, quality, chimera_rate = [x.strip() for x in row]
            combos = combination.split("+")

            try:
                abunds = [int(x) for x in abundance.split(":")]
            except ValueError:
                print(f"{barcode}: abundances must be whole integers, skipping")
                continue
            if sum(abunds) != 100:
                print(f"{barcode}: abundances do not add up to 100, skipping")
                continue
            if len(combos) != len(abunds):
                print(f"{barcode}: number of combos and abundances differ, skipping "
                      f"(e.g. type1 <-> 100, type1+type2 <-> 50:50)")
                continue

            selected = []
            for combo, abun in zip(combos, abunds):
                serotype = combo.split("_")[0]
                fasta = os.path.join(args.mutants, serotype, "fasta", combo + ".fasta")
                pool = list(SeqIO.parse(fasta, "fasta"))
                if not pool:
                    raise ValueError(f"No FASTA sequences found in {fasta}")
                record = random.choice(pool)
                vcf = os.path.join(
                    args.mutants, serotype, "vcf", combo, f"{record.id}.vcf"
                )
                if not os.path.isfile(vcf):
                    raise FileNotFoundError(
                        f"VCF for selected sequence {record.id!r} in barcode "
                        f"{barcode!r} not found: {vcf}"
                    )
                shutil.copy2(vcf, os.path.join(GT_VCF_DIR, f"{barcode}_{record.id}.vcf"))
                record.description = f"depth={abun}"
                selected.append(record)

            barcode_ref = os.path.join(REF_DIR, barcode + "_ref.fasta")
            SeqIO.write(selected, barcode_ref, "fasta")

            barcode_dir = os.path.join(FASTQ_DIR, barcode)
            os.makedirs(barcode_dir, exist_ok=True)
            out_path = os.path.join(barcode_dir, f"{barcode}.fastq")
            jobs.append((barcode, barcode_ref, quantity, quality, chimera_rate, out_path))

    with ThreadPoolExecutor(max_workers=8) as executor:
        futures = {
            executor.submit(make_fastq, ref, qty, qual, cr, params, out): bc
            for bc, ref, qty, qual, cr, out in jobs
        }
        for future in as_completed(futures):
            returncode, stderr = future.result()
            bc = futures[future]
            if returncode != 0:
                print(f"{bc} failed (exit code {returncode}):\n{stderr}")
            else:
                print(f"{bc} done")
    
if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        prog="fauxion build",
        description="Build FASTQ reads for one simulated barcoded sequencing run.",
    )
    add_arguments(parser)
    run(parser.parse_args())