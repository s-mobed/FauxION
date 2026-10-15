# DDNS simulation

This package builds simulated sequencing runs from mutated reference sequences.
It provides commands to:

1. Generate mutated sequences with PhastSim from a reference FASTA and a
   Newick tree.
2. Build per-barcode FASTQ reads with Badread from a recipe CSV.
3. A batch mode for step 2 if a folder with recipes is provided.

## Requirements

- Python with Biopython and PyYAML available in the environments used by the
  package.
- [PhastSim](https://github.com/NicolaDM/phastSim) for mutation simulation.
- [Badread](https://github.com/rrwick/Badread) for FASTQ simulation.
- Conda, with environments named `phastsim` and `simulation`. The command-line
  dispatcher sends `mutation` to `phastsim` and `runbuilder`/`batchbuild` to
  `simulation`. If already running in the matching environment, it runs the
  command there directly.

The package's `pyproject.toml` defines the command-line entry point but does
not install these Python or external-tool dependencies. Install this package
and its required dependencies in both named environments, or invoke each
module from its matching environment.

From this directory, install the package in each environment:

```bash
conda env create -f simulation_env.yml
conda activate simulation

conda env create -f phastsim_env.yml
conda activate phastsim
```

## Commands

Run these commands from the `ddns_simulation` directory so the default
configuration paths (`configs/...`) resolve correctly. The installed
`ddns_simulation` command dispatches to the configured Conda environment.

### Generate mutated references

```bash
ddns_simulation mutation \
  --ref references/sabin_overhangs/AY184219_VP1_amplicon.fasta \
  --tree example/newicks/sabin1.nwk \
  --prefix sabin1 \
  --output mutants/sabin1 \
  --reps 10
```

The mutation command accepts:

- `--ref`: input reference FASTA.
- `--tree`: Newick tree whose leaf names and branch lengths define the
  sequences to generate.
- `--prefix`: prefix for PhastSim replicate files.
- `--output`: output directory, created if needed.
- `--reps`: number of PhastSim replicates (default: `10`).
- `--config`: mutation YAML file (default:
  `configs/mutation_config.yaml`).
- `--verbose`: also print PhastSim standard output.

The example Newick trees contain a reference leaf and divergence leaves such
as `sabin1_0.5` through `sabin1_5.0`, e.g. serotype_divergence-rate. The command
runs PhastSim in parallel, then separates its FASTA records into `mutants/sabin1/fasta/<leaf>.fasta` and moves replicate mutation text files into `mutants/sabin1/mut_text/`. This
directory layout is what the run builder expects. A random base seed is selected and
printed for each mutation invocation; replicate seeds are derived from it.

### Build one simulated run

```bash
ddns_simulation runbuilder \
  --recipe example/recipes/S1-S1_good_50-50.csv \
  --mutants mutants \
  --output runs \
  --name S1-S1_good_50-50
```

The `--name` option is optional; by default, the output folder is named
`DDNS_run_YYYY-MM-DD`. Other options are `--config` (default:
`configs/runbuilder_config.yaml`), `--recipe`, `--mutants`, and `--output`.
The `--mutants` option is the output folder of the first command mutation. Make
sure that the mutated outfolder name matches the names in the combination column.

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
Badread's junk-read, random-read, and glitch settings. Read length and standard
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
ddns_simulation batchbuild \
  --recipes example/recipes \
  --mutants mutants \
  --output runs
```

`batchbuild` searches the recipes directory recursively, processes CSV files
whose header matches the required columns exactly, and names each run after
the CSV filename (without `.csv`). Other CSV files are skipped with a message.
It accepts `--config` to select a run-builder configuration.

## Configuration

- [`configs/mutation_config.yaml`](configs/mutation_config.yaml) contains
  PhastSim mutation, insertion, and deletion parameters.
- [`configs/runbuilder_config.yaml`](configs/runbuilder_config.yaml) contains
  the Badread quality presets and read-length settings.

Pass `--config PATH` to either command to use a different YAML configuration.
Configuration paths are interpreted relative to the current working directory.