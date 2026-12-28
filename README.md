# DBiT-spatial-Methylation

DBiT-spatial-Methylation processes paired-end DBiT methylation sequencing data from TAPS, TAPS-v2, EM-seq, Cabernet or SmC experiments. The command-line workflow supports local execution and SLURM submission.

## Input organization

Place exactly one R1/R2 FASTQ pair in an input directory. The filenames must
contain an independent `R1` or `R2` token.

```text
sample/
└── fastq/
    ├── sample_R1.fastq.gz
    └── sample_R2.fastq.gz
```

Pipeline results are written to `sample/dbitm/`, next to the input FASTQ
directory.

## Installation

Install [Pixi](https://pixi.prefix.dev/latest/installation/) first. Then clone
the repository and install the locked environment and the `dbitm` command:

```bash
cd /path/to/DBiT-spatial-Methylation
pixi run init
source ~/.bashrc
dbitm --help
```

By default, the command is installed at `~/.local/bin/dbitm`. Set
`DBITM_INSTALL_DIR` before installation to use another directory.

## Reference preparation

Build the reference indexes required by the selected assay.

For TAPS and TAPS-v2:

```bash
pixi run -e default bwa index /path/to/genome.fa
pixi run -e default samtools faidx /path/to/genome.fa
```

For EM-seq, Cabernet or SmC:

```bash
pixi run -e default biscuit index /path/to/genome.fa
pixi run -e default samtools faidx /path/to/genome.fa
```

When using multiple spike-ins, combine their contigs in a single FASTA with
unique sequence names and build one spike-in index for the assay's aligner.

## Configuration

Create the local configuration:

```bash
cp config/dbitm.config.example.sh config/dbitm.config.sh
```

Edit `config/dbitm.config.sh` and set at least the following values.

For TAPS or TAPS-v2:

```bash
BWA_INDEX=/path/to/genome.fa
CALL_REFERENCE=/path/to/genome.fa
BWA_SPIKE_IN_INDEX=/path/to/lambda-ecoli/bwa/genome.fa
```

For EM-seq, Cabernet or SmC:

```bash
BISCUIT_REFERENCE=/path/to/genome.fa
CALL_REFERENCE=/path/to/genome.fa
BISCUIT_SPIKE_IN_INDEX=/path/to/lambda-ecoli/biscuit/genome.fa
```

Use the same target configuration with either aligner. Each calling FASTA
needs a `.fai` index. The optional contig lists control which records can enter
each target BAM. An omitted list uses all contigs in that target's FASTA.

```bash
declare -A CALL_SPIKE_IN_REFERENCES=(
    [lambda]="/path/to/lambda.fa"
    [ecoli]="/path/to/ecoli.fa"
)
declare -A CALL_SPIKE_IN_CHROMOSOMES=(
    [lambda]="chrL"
    [ecoli]="E.coli"
)
```

Other commonly changed settings are:

```bash
RUN_MODE=hpc                 # hpc or local
SCRATCH_ROOT=/path/to/scratch
BARCODE_WHITELIST=           # empty uses docs/barcodes/barcodes50.tsv
SMC_BARCODE_WHITELIST=       # empty uses docs/barcodes/barcodes-smc.tsv
CALL_CONTEXT_MODE=both       # cg, ch, or both
```

Set `SCRATCH_ROOT` to a directory on a fast SSD when local scratch is desired
for `barcode`, `pool`, `call`, and `methscan`. Other stages always read and
write the persistent sample directory. Adjust the SLURM CPU, memory, time, and
partition settings near the end of the configuration file.

## Usage

The command format is:

```text
dbitm <assay> <step> --input <FASTQ_directory> [--config <config_file>] \
    [--resume <step>] [--dependency JOB_ID[:JOB_ID...]] [--dry-run]
```

Supported assays:

```text
taps
taps-v2
emseq
cabernet
smc
```

Run the complete workflow:

```bash
dbitm taps all --input /path/to/sample/fastq
```

With `RUN_MODE=local`, the steps run sequentially in the current process. With
`RUN_MODE=hpc`, they are submitted to SLURM with the required dependencies.

Resume at any step and run or submit that step plus all later steps with
`step=all` and `--resume`. Outputs required by earlier steps must already be
complete. For example:

```bash
dbitm taps all --resume mbias --input /path/to/sample/fastq
```

In HPC mode, use `--dependency JOB_ID` to make the first submitted job wait
for an existing Slurm job to finish successfully. Use colon-separated IDs
to wait for multiple jobs.

```bash
dbitm taps all --resume mbias --input /path/to/sample/fastq --dependency 12345
```

Use `--dry-run` to validate configuration and print the execution plan without
writing pipeline outputs. In HPC mode, this prints the `sbatch` commands and
dependencies without submitting jobs. Each option has a short form listed in
`dbitm -h`.

```bash
dbitm taps all -i /path/to/sample/fastq -n
```

The required order is:

```text
fastp -> barcode -> (spike-align + align) -> pool -> mbias -> [smc-filter] -+-> spike-call ---------+
                                                                       +-> call -> saturation -+-> summary -> methscan
```

For SmC, `smc-filter` writes persistent XXX-filtered BAMs before `call` and
`spike-call`.

Use another configuration file with:

```bash
dbitm taps all \
    --input /path/to/sample/fastq \
    --config /path/to/dbitm.config.sh
```

## Output organization

```text
sample/
├── fastq/
└── dbitm/
    ├── fastp/
    ├── barcode/
    ├── align/
    ├── spike_align/
    ├── pooled/
    ├── mbias/
    ├── smc_xxx_filter/  # SmC only
    ├── coverage/
    ├── saturation/
    ├── summary/
    └── methscan/
```

Run `dbitm --help` to view the current command options.
