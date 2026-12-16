# FauxION

FauxION builds simulated Nanopore sequencing runs from mutated reference
sequences.

It provides commands to:

1. Generate mutated sequences and ground-truth VCF files with seq-gen.
2. Build per-barcode FASTQ reads with Badread from a recipe CSV.
3. Batch-build runs for every valid recipe in a directory.
4. Generate seq-gen phylogenetic tree input with selected mutation distributions.
5. View the average windowed variant distribution across a directory of VCF files.

## Requirements

Use the `simulation` conda environment to run Fauxion.

```bash
conda env create -f environment.yaml
conda activate simulation
pip install -e .
```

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
<output>/<prefix>/fasta/<leaf>.fasta
<output>/<prefix>/vcf/<leaf>/<name>.vcf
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
The `--mutants` option is the selected mutant collection directory. For a
database laid out as `mutant_db/coarse_flat/sabin1/fasta/...`, pass
`mutant_db/coarse_flat`; the builder resolves each recipe combination under
`<mutants>/<serotype>/fasta/`.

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
├── GT_VCFs/
│   └── <barcode>_<selected_sequence>.vcf
└── fastq_pass/
    └── <barcode>/
        └── <barcode>.fastq
```

The builder chooses a random sequence from each requested mutant FASTA,
copies the matching ground-truth VCF into `GT_VCFs/` with the barcode as a
filename prefix, records its abundance as depth, combines the selections into
a per-barcode reference, and runs Badread. Up to eight barcode simulations run
concurrently.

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

### Generate phylogenetic tree input

```bash
fauxion phygen \
  --reference example/mutant_db/high_divergence/sabin1/sabin1_00/fasta/sabin1_00_1.fasta \
  --output example/newicks \
  --name sabin1_custom.nwk \
  --shape convex \
  --partitions 5 \
  --divergence_max 0.05 \
  --divergence_interval 0.01
```

`phygen` creates a seq-gen input file from a reference FASTA. It divides the
reference into mutation partitions and builds a ladder tree whose leaves
represent the configured divergence levels. Pass the generated file to the
`--tree` input to `mutate`.

The options are:

- `--reference`, `-r`: reference FASTA file.
- `--output`, `-o`: directory for the generated tree file.
- `--name`, `-n`: output file name (default: `tree.nwk`).
- `--shape`, `-s`: mutation distribution shape: `flat`, `concave`, `convex`,
  `left-bias`, or `right-bias`.
- `--partitions`, `-p`: number of mutation partitions (default: `3`).
- `--five_end`, `-5`: 1-based unmutated distance from the 5' end.
- `--three_end`, `-3`: 1-based unmutated distance from the 3' end.
- `--unmutated_regions`, `-u`: comma-separated 1-based inclusive regions that
  must not mutate, such as `200-300,900-950`.
- `--divergence_max`, `-d`: maximum leaf divergence in substitutions per site
  (default: `0.05`).
- `--divergence_interval`, `-i`: divergence step between leaves (default:
  `0.01`). The root and all interval levels through the maximum are included.
- `--min_len`: minimum partition length (default: `50` bp).

Short mutable regions are absorbed into unmutated regions. Partition options
that would create partitions shorter than `--min-len` are adjusted or rejected
with a message.

### Inspect VCF variant distributions

```bash
fauxion view example/mutant_db/high_divergence/sabin1/sabin1_05/vcf --window 20
```

`view` reads all `.vcf` and `.vcf.gz` files in a directory and reports an
average variant distribution by reference window. It uses the contig and
sequence length from the VCF header, binning variant positions by the selected
window size.

- The positional argument is the directory containing the VCF files.
- `--window`, `-w`: window size in bases (default: `20`).

The report includes the contig, reference length, file count, variants per
file, overall divergence, and, for each window, the mean variant count,
standard deviation, and mutation rate with a text bar. A VCF header must
contain `##contig=<ID=...,length=...>`.

This provides a quick sanity check that `phygen` generated the desired distribution
of mutations before using the mutated sequence to generate simulated reads. The example
below shows that first and last 100bp were not mutated, which was acheived with the
-5 and -3 flags of `mutate`.

Example output:
```
Contig: AY184219 | Length: 1106 | Files: 50 | Window: 90
Variants per file: mean 54.9 (min 41, max 71) | Divergence: 0.0497

window                mean       sd     rate  distribution
      1-90           0.000    0.000   0.0000  
     91-180          4.980    2.124   0.0553  ████████████████████████████████
    181-270          6.080    1.805   0.0676  ████████████████████████████████████████
    271-360          5.380    2.740   0.0598  ███████████████████████████████████
    361-450          5.000    1.895   0.0556  ████████████████████████████████
    451-540          4.940    2.307   0.0549  ████████████████████████████████
    541-630          5.440    2.177   0.0604  ███████████████████████████████████
    631-720          5.660    2.210   0.0629  █████████████████████████████████████
    721-810          5.460    2.121   0.0607  ███████████████████████████████████
    811-900          5.660    2.654   0.0629  █████████████████████████████████████
    901-990          5.520    2.451   0.0613  ████████████████████████████████████
    991-1080         0.820    0.873   0.0091  █████
   1081-1106         0.000    0.000   0.0000  
```

## Configuration

- [`configs/mutate_config.yaml`](configs/mutate_config.yaml) contains seq-gen
  mutation parameters.
- [`configs/runbuilder_config.yaml`](configs/runbuilder_config.yaml) contains
  the Badread quality presets and read-length settings.

Pass `--config PATH` to `mutate`, `build`, or `batchbuild` to use a different
YAML configuration. Configuration paths are interpreted relative to the
current working directory.
