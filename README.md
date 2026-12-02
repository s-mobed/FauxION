# FauxION

FauxION builds simulated Nanopore sequencing runs from mutated reference
sequences.

It provides commands to:

1. Generate mutated sequences and ground-truth VCF files with seq-gen.
2. Build per-barcode FASTQ reads with Badread from a recipe CSV.
3. Batch-build runs for every valid recipe in a directory.

## Requirements

- Python with Biopython and PyYAML.
- [seq-gen](https://github.com/rambaut/Seq-Gen) available on `PATH`.
- [Badread](https://github.com/rrwick/Badread) available on `PATH`.
- Conda, optionally using the provided `simulation` environment:

```bash
conda env create -f simulation_env.yml
conda activate simulation
pip install -e .
```

The package depends on the external `seq-gen` and `badread` executables; they
are not installed by `pip install -e .`.

## Commands

Run these commands from the FauxION directory so default configuration paths
(`configs/...`) resolve correctly.

### Generate mutated references

```bash
fauxion mutate \
  --tree example/newicks/sabin1.nwk \
  --prefix sabin1 \
  --output mutants/sabin1 \
  --reps 10
```

The mutate command accepts:

- `--tree`: seq-gen input containing the reference name and sequence, partition
  definitions, and Newick tree.
- `--prefix`: prefix used below the output directory.
- `--output`: output directory, created if needed.
- `--reps`: number of mutated sequences generated per leaf (default: `10`).
- `--seed`: random seed for reproducibility. A random seed is generated when
  omitted.
- `--config`: mutation YAML file (default: `configs/mutate_config.yaml`).
- `--verbose`: also print seq-gen log output.

The seq-gen tree file starts with the number of sequences and sequence length,
followed by the reference name and sequence, partition lines of the form
`[size, rate]`, and the Newick tree. Partitions must cover the complete
reference sequence. Examples trees can be seen under examples/newicks.

For each seq-gen record, FauxION writes:

```
<output>/<prefix>/<leaf>/fasta/<name>.fasta
<output>/<prefix>/<leaf>/vcf/<name>.vcf
```

Each VCF is the ground truth for the matching generated FASTA. It contains the
SNP differences between the reference sequence and that generated sequence.
Reference leaves are written once.

### Build one simulated run

```bash
fauxion build \
  --recipe example/recipes/S1-S1_good_50-50.csv \
  --mutants mutants \
  --output runs \
  --name S1-S1_good_50-50
```

The `--name` option is optional; by default, the output folder is named
`DDNS_run_YYYY-MM-DD`. Other options are `--config` (default:
`configs/runbuilder_config.yaml`), `--recipe`, `--mutants`, and `--output`.
The `--mutants` option is the output directory of the mutation command.

The recipe CSV must have these columns, in this order:

```text
barcode,combination,abundance,quantity,quality,chimera_rate
```

Each row describes one barcode. For example:

```csv
barcode01,sabin1_0.5+sabin1_1.0,50:50,300x,good,2
```

- `combination` names one or more mutant FASTA records separated by `+`.
  Each name is resolved as
  `<mutants>/<serotype>/fasta/<combination>.fasta`, where the serotype is the
  part before the first underscore. For example,
  `sabin1_0.5` is read from `mutants/sabin1/fasta/sabin1_0.5.fasta`.
- `abundance` gives the corresponding integer percentages separated by `:`.
  The values must add up to 100 and must match the number of entries in
  `combination`.
- `quantity` is the read depth passed to Badread (for example, `300x`) If there are
   multiple combinations the depth will divided that numbers. Sabin1+Sabin2, each
   will have a depth 150x.
- `quality` selects a preset under `quality` in the run-builder config. Use the
   quality guide from Badreads if you want to make different quality presets.
- `chimera_rate` is passed to Badread as the chimera rate. This is the percentage
   of chimeric reads that will generated in the sample.

The example recipes use the `good` and `bad` quality presets. These configure
Badread junk-read, random-read, and glitch settings. Read length and standard
deviation are configured under `length`.

The output run directory contains:

```
<output>/<name>/
├── barcodes.csv
├── barcode_references/
│   └── <barcode>_ref.fasta
└── fastq_pass/
    └── <barcode>/
        └── <barcode>.fastq
```

The builder chooses a random sequence from each requested mutant FASTA,
records its abundance as depth, combines the selections into a per-barcode
reference, and runs Badread. Up to eight barcode simulations run concurrently.

### Build runs from a directory of recipes

```bash
fauxion batchbuild \
  --recipes example/recipes \
  --mutants mutants \
  --output runs
```

`batchbuild` searches the recipes directory recursively, processes CSV files
whose header matches the required columns exactly, and names each run after
the CSV filename (without `.csv`). Other CSV files are skipped with a message.
It accepts `--config` to select a run-builder configuration.

## Configuration

- [`configs/mutate_config.yaml`](configs/mutate_config.yaml) contains seq-gen
  mutation parameters.
- [`configs/runbuilder_config.yaml`](configs/runbuilder_config.yaml) contains
  the Badread quality presets and read-length settings.

Pass `--config PATH` to `mutate`, `build`, or `batchbuild` to use a different
YAML configuration. Configuration paths are interpreted relative to the
current working directory.
