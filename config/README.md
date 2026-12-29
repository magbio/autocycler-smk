# Configuration

The workflow needs two things in this folder: a sample sheet and the settings in `config.yaml`. The defaults are set for ONT R10 reads, so often only the sample sheet needs to change.

| File | Purpose |
|---|---|
| `samples.csv` | Example sample sheet. Replace its rows with your samples |
| `config.yaml` | Workflow settings, with the default values |

Git ignores files named like `samples.local.csv` or `config.local.yaml` in this folder. Use such names for sheets and settings that should stay on your computer.

## Sample sheet

A comma-separated table with one row per sample.

```csv
sample,nanopore,nanopore_2,genome_size
isolate_01,reads/isolate_01.fastq.gz,,2300000
isolate_02,reads/isolate_02_part1.fastq.gz,reads/isolate_02_part2.fastq.gz,
```

| Column | Required | Content |
|---|---|---|
| `sample` | Yes | Unique sample ID without path separators |
| `nanopore` | Yes | ONT FASTQ file, optionally gzip-compressed |
| `nanopore_2`, `nanopore_3`, … | No | Further FASTQ files of the same sample, pooled with the first |
| `genome_size` | No | Known genome size in bp. Leave it blank to use `autocycler.genome_size.bp`, or to estimate the size with Raven |
| `data_type` | No | `nanopore` (default) or `hybrid`. Rows with another value are skipped, and only the ONT reads of a hybrid sample are used |

Relative FASTQ paths start from the folder that contains the CSV.

## Paths in `config.yaml`

- A relative `working_dir` or `input` starts from the folder that contains `config/`. This is also where plain Snakemake runs.
- In a settings file stored elsewhere and given with `--configfile`, they start from the folder of that file.
- A relative `temp_dir` starts from `working_dir`.

## Own settings file

Write only the values that you want to change, with the same names and indentation as in `config.yaml`. This also applies to the flags of the Autocycler commands:

```yaml
autocycler:
  cluster:
    cutoff: 0.1
  trim:
    min_identity: 0.9
  assemblers:
    flye:
      args: "--min-overlap 3000"
```

Save this for example as `my_settings.yaml` and add `--configfile my_settings.yaml` to the command. All other settings keep their defaults.

The file can also contain the input and the results folder. It is then the only option that the command needs:

```yaml
input: samples.csv
working_dir: results
execution:
  cores: 32
autocycler:
  selected_assemblers: [flye, raven]
  cluster:
    cutoff: 0.1
```

```bash
pixi run --locked autocycler-smk --configfile my_settings.yaml
```

Relative paths are explained in [Paths](#paths-in-configyaml). Options given on the command line replace the values in the file.

`autocycler-smk` checks `config.yaml` and your file before the run starts. A misspelled or repeated name, or a value outside its limits, stops the run, and the message shows the line and how to correct it:

```text
my_settings.yaml has 1 problem:

Line 3: autocycler.cluster.cutof
  Problem:  this setting does not exist
  Correct:  did you mean "cutoff"?
  Allowed:  cutoff, min_assemblies, max_contigs, manual
```

Plain Snakemake also checks names and values, but its message does not show the line, and it does not find names that are written twice. Extra arguments in `args` are not checked.

## Plassembler database

Plassembler needs its PLSDB database. With Pixi, `pixi run --locked plassembler-db` installs it. With Conda, install Plassembler, download the database once and set `PLASSEMBLER_DB` before each run:

```bash
conda create -n plassembler -c conda-forge -c bioconda plassembler=1.9.0
conda run -n plassembler plassembler download -d /path/to/plassembler_db
export PLASSEMBLER_DB=/path/to/plassembler_db
```

Without the database, the Plassembler assemblies fail and the workflow continues with the other assemblers. To leave Plassembler out, remove it from `autocycler.selected_assemblers`.

## Settings

### General and read preprocessing

| Configuration key | Default | Description |
|---|---:|---|
| `working_dir` | results | Workflow results directory |
| `input` | config/samples.csv | Sample CSV, or one sample's FASTQ path or list of paths |
| `sample_name` | null | Name for direct FASTQ input, defaulting to the first FASTQ basename |
| `temp_dir` | temp | Working directory, relative to the output directory |
| `filesystem_delay` | 1 | Seconds to allow filesystem timestamps to settle before and after each job |
| `execution.cores` | 16 | Total CPU cores. Also sets the default threads per assembler |
| `execution.keep_going` | true | Continue independent samples after a failure |
| `execution.latency_wait` | 60 | Seconds to wait for output files to become visible |
| `execution.dry_run` | false | Preview the scheduled jobs |
| `read_qc.downsampling` | off | `rasusa` to pick reads at random as the first step, or `off` |
| `read_qc.filtering` | filtlong | Read filtering tool or `off` |
| `read_qc.trimming` | porechop_abi | Adapter trimming tool or `off` |
| `read_qc.porechop_args` | `""` | Additional Porechop_ABI arguments |
| `read_qc.porechop_threads` | 16 | Porechop_ABI threads |
| `read_qc.max_depth` | 300 | Read depth that Rasusa keeps, when it is switched on |
| `read_qc.filtlong.min_mean_q` | 10 | Filtlong threshold on its 0–100 quality scale |
| `read_qc.filtlong.min_length` | 1000 | Minimum read length in bp |
| `read_qc.filtlong.target_depth` | 100 | Keep the best reads up to this depth. 0 keeps all reads that pass the other limits |
| `read_qc.filtlong.length_weight` | 1 | Weight of read length in the Filtlong ranking. 0 ranks reads by quality only |
| `read_qc.filtlong.keep_percent` | null | Optional percentage of bases to retain by read ranking |
| `read_qc.filtlong.threads` | 4 | Filtering and compression threads |
| `autocycler.selected_assemblers` | All six | Assemblers to run on each read subset |
| `autocycler.threads_per_assembly` | null | Threads for each assembler and the other multithreaded Autocycler steps. `null` uses a quarter of the cores, and at least 4 |
| `autocycler.assembly_timeout` | 4h | Time limit per assembler attempt |
| `autocycler.read_type` | ont_r10 | ONT R10 sequencing preset |
| `autocycler.min_depth_rel` | 0.1 | Relative contig depth filter |
| `autocycler.min_depth_abs` | null | Optional absolute contig depth filter |

The `execution` settings apply to the `autocycler-smk` command, where `--cores` overrides `execution.cores`. With plain Snakemake, use its own options for these and set `execution.cores` to the same number as `--cores`, because the default threads per assembler are calculated from it. Snakemake scales each rule's thread request to fit that budget. By default each assembler receives a quarter of the cores, and at least 4, so four assemblies run at once. To run more assemblies side by side, set a lower `autocycler.threads_per_assembly`. For example, 8 threads lets all twelve default assemblies of a sample run together on 100 cores. The default uses six assemblers and two subsets. Each additional subset schedules one assembly attempt for every selected assembler.

The default read selection favours long reads and can remove the reads of small plasmids. The [README](../README.md#small-plasmids) lists the settings for samples in which small plasmids matter.

### Individual assemblers

The `autocycler.assemblers` section accepts independent settings for `plassembler`, `raven`, `myloasm`, `miniasm`, `flye` and `metamdbg`.

| Setting | Default | Description |
|---|---|---|
| `threads` | null | Inherit `threads_per_assembly` or set a tool-specific thread count |
| `timeout` | null | Inherit `assembly_timeout` or set a tool-specific time limit |
| `args` | `""` | Additional native assembler options, passed through `autocycler helper --args` |
| `min_depth_rel` | Global setting | Override the relative contig depth filter for this assembler |
| `min_depth_abs` | Global setting | Override the absolute contig depth filter for this assembler |
| `flye.consensus_weight` | 2 | Weight assigned to Flye contigs during consensus resolution |
| `plassembler.cluster_weight` | 3 | Clustering weight assigned to circular Plassembler contigs |

Omitting a per-assembler depth filter inherits the corresponding global value. An explicit `null` disables that filter. Enter `args` as a quoted, whitespace-separated string. For example, the following configuration requests additional Flye polishing iterations and a separate Raven polishing setting.

```yaml
autocycler:
  assemblers:
    flye:
      timeout: 6h
      args: "--iterations 2 --min-overlap 3000"
    raven:
      args: "--polishing-rounds 3"
```

The helper supplies the assembler's input and output paths, allocated threads and sequencing preset where applicable. With the locked Autocycler 0.8.2 version, the helper splits the extra-argument string on whitespace, so values such as paths must be single tokens. For the Miniasm/Minipolish combination the extra arguments reach Miniasm. [Autocycler helper documentation](https://github.com/rrwick/Autocycler/wiki/Autocycler-helper)

### Autocycler stages

The configuration also exposes options in the locked Autocycler version for subsampling and consensus generation.

| Configuration key under `autocycler` | Default | Description |
|---|---:|---|
| `genome_size.bp` | null | Known size in bases for samples without a CSV value, estimated with Raven when null |
| `genome_size.args` | `""` | Additional Raven arguments used during genome size estimation |
| `genome_size.sample_bases` | 250000000 | Number of bases in the random read sample for the estimate |
| `subsample.count` | 2 | Number of read subsets, at least two |
| `subsample.min_read_depth` | 75 | Minimum subset read depth. Lowered automatically to 75% of the read depth for samples below 100×, but not below 25× |
| `subsample.seed` | 0 | Seed for reproducible read downsampling and subsampling |
| `compress.kmer` | 51 | Graph k-mer length, an odd number from 11 to 501 |
| `compress.max_contigs` | 25 | Maximum mean contig count per input assembly |
| `cluster.cutoff` | 0.2 | Hierarchical clustering distance cutoff, above 0 and below 1 |
| `cluster.min_assemblies` | null | Minimum number of supporting assemblies, at least 1, automatic when null |
| `cluster.max_contigs` | 25 | Maximum mean contig count per input assembly |
| `cluster.manual` | null | Optional comma-separated clustering tree node numbers |
| `trim.min_identity` | 0.75 | Minimum identity for trimming alignments, from 0 to 1 |
| `trim.max_unitigs` | 5000 | Maximum unitigs used in overlap alignment. 0 switches trimming off |
| `trim.mad` | 5.0 | Permitted cluster length variability in median absolute deviations. 0 keeps contigs of any length |
| `combine.depth_kmer` | 19 | K-mer length for estimating read depth, an odd number from 11 to 31 |

### Quality check

| Configuration key | Default | Description |
|---|---:|---|
| `quality_check.chromosomes` | 1 | Number of large chromosomes of the species, for example 2 for *Vibrio*. With 2, the two longest contigs are checked together |
| `quality_check.min_chromosome_percent` | `null` | Minimum length of the chromosomes, in % of the genome size. Shorter drafts are left out, and shorter final assemblies are marked `INCOMPLETE`. `null` uses 80 for one chromosome, and 90 for two or more. 0 switches both off |
| `quality_check.draft_filter` | on | Leave out fragmented drafts before the consensus, or `"off"` to use all drafts |
| `quality_check.min_read_n50` | 8000 | Warn when the N50 of the prepared reads is below this length in bp. 0 switches the warning off |
| `quality_check.medaka_indel_bp` | 50 | Warn when Medaka inserts, deletes or replaces at least this many bp at once. 0 switches the warning off |
| `quality_check.medaka_clustered_changes` | 10 | Warn when Medaka makes at least this many changes with at most 100 unchanged bases between them. 0 switches the warning off |

The number of chromosomes applies to all samples of a run. Run species with different numbers separately.

### Polishing

| Configuration key | Default | Description |
|---|---|---|
| `polishing.tool` | medaka | Use `medaka` for ONT-read consensus polishing or `"off"` to export the Autocycler consensus directly |
| `polishing.medaka.model` | r1041_e82_400bps_bacterial_methylation | Model name or local model file |
| `polishing.medaka.args` | `""` | Additional `medaka_consensus` options |
| `polishing.medaka.threads` | 4 | Medaka threads |

### DCS removal

| Configuration key | Default | Description |
|---|---|---|
| `dcs_removal.tool` | minimap2 | Use `minimap2` to find and remove contigs of the ONT control strand DCS (phage lambda), or `"off"` to keep them |
| `dcs_removal.min_dcs_percent` | 50 | Remove contigs that consist of DCS to at least this percentage |

### Contig length and coverage filter

| Configuration key | Default | Description |
|---|---|---|
| `contig_filter.min_length` | 1000 | Remove contigs shorter than this length in bp from the final assembly. 0 keeps all contigs |
| `contig_filter.min_coverage` | 10 | Remove contigs with a lower mean read coverage from the final assembly. 0 keeps all contigs |

## Example

This file sets the read depth that Filtlong keeps to 150×, a budget of 32 cores and a longer time limit for the assemblers. Settings that you leave out keep their default values.

```yaml
working_dir: results
input: samples.csv
temp_dir: temp
filesystem_delay: 2

execution:
  cores: 32
  keep_going: true
  latency_wait: 120
  dry_run: false

read_qc:
  downsampling: "off"
  filtering: filtlong
  trimming: porechop_abi
  filtlong:
    target_depth: 150
autocycler:
  selected_assemblers: [flye, raven, myloasm, miniasm, metamdbg, plassembler]
  assembly_timeout: 6h
  subsample:
    count: 2
polishing:
  tool: medaka
```
