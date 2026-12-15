import argparse
import csv
import os
import subprocess
import sys

EXPECTED = ["barcode", "combination", "abundance", "quantity", "quality", "chimera_rate"]


def add_arguments(parser):
    parser.add_argument("-c", "--config", required=False, help="Config file", default="configs/runbuilder_config.yaml")
    parser.add_argument("-r", "--recipes", required=True, help="Folder that contains recipes for ddns run")
    parser.add_argument("-m", "--mutants", required=True, help="Folder containing mutant sequences")
    parser.add_argument("-o", "--output", required=True, help="Output directory")


def run(args):
    for root, _, files in os.walk(args.recipes):
        for fname in sorted(files):
            path = os.path.join(root, fname)

            if not fname.lower().endswith(".csv"):
                print(f"Skipping {fname}: not a CSV")
                continue

            with open(path, newline="", encoding="utf-8-sig") as f:
                header = next(csv.reader(f), None)

            if header is None or [h.strip() for h in header] != EXPECTED:
                print(f"Skipping {fname}: unexpected header {header}")
                continue

            name = os.path.splitext(fname)[0]
            print(f"Building run '{name}' from {path}")

            cmd = [
                sys.executable, "-m", "fauxion.cli",
                "build",
                "--config", str(args.config),
                "--recipe", path,
                "--mutants", str(args.mutants),
                "--output", str(args.output),
                "--name", name,
            ]
            result = subprocess.run(cmd, capture_output=True, text=True)

            if result.returncode != 0:
                print(f"  FAILED (exit code {result.returncode}):\n{result.stderr}")
            else:
                print("  done")
                if result.stdout.strip():
                    print(result.stdout)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        prog="fauxion batchbuild",
        description="Build simulated runs for every valid recipe in a directory.",
    )
    add_arguments(parser)
    run(parser.parse_args())