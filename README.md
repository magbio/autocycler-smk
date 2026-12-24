# Autocycler-smk

**Version 0.1.0**

**ONT-only bacterial genome assembly with Snakemake and Autocycler.**

The workflow begins with demultiplexed Oxford Nanopore FASTQ files, optionally trims sequencing adapters and filters reads by length and quality, and builds a consensus genome from multiple long-read assembly attempts. Each sample is processed independently. By default, six assemblers run on two read subsets, and Autocycler reconciles their contigs to recover chromosomes and plasmids. Medaka then polishes the consensus. The assembler set and subset count are configurable, and polishing can be switched off.

1. [Workflow overview](#1-workflow-overview)
2. [Installation](#2-installation)
3. [Running the pipeline](#3-running-the-pipeline)
4. [Workflow stages](#4-workflow-stages)
5. [Configuration](#5-configuration)
6. [Results and interpretation](#6-results-and-interpretation)
7. [Workflow diagrams](#7-workflow-diagrams)
8. [References and attribution](#8-references-and-attribution)
9. [License](#9-license)

## 1. Workflow overview

Each sample starts with demultiplexed ONT reads from one or more FASTQ files. Give FASTQ files directly for one sample, or use a sample CSV for multiple samples. Snakemake schedules the same workflow independently for each sample.

[![ONT workflow with optional adapter trimming and read filtering, six parallel assemblers, Autocycler consensus, and Medaka polishing](docs/figures/workflow.png)](docs/figures/workflow.svg)

1. **Prepare the reads.** Raw reads above 300× depth are randomly downsampled. Porechop_ABI trims adapters, and Filtlong filters reads by length and quality. Trimming and filtering are on by default and can be switched independently with `--trimming` and `--filtering`.
2. **Generate draft assemblies.** Autocycler uses the supplied genome size or estimates it with Raven, then generates two read subsets by default. Each of the six assemblers in the figure processes both subsets, giving 12 draft attempts per sample. Use `--assemblers` and `--subsamples` to change this.
3. **Build the consensus.** Autocycler compresses the usable drafts into a shared graph, groups similar contigs, then trims and resolves each cluster that passes quality checks. It combines the resolved graphs into the sample consensus and uses the preprocessed reads to estimate depth.
4. **Export the final assembly.** By default, Medaka uses the preprocessed reads to polish the Autocycler consensus before export. With `--medaka_polishing off`, the final FASTA is the Autocycler consensus.

Final FASTAs are collected in `3_results_all_samples/0_final_assembly/`. The cohort summary and sample status table are described in [Results and interpretation](#6-results-and-interpretation).

## 2. Installation

The locked Pixi workspace targets Linux x86-64, including WSL2. Its default environment provides Snakemake, Autocycler and assembly tools. Porechop_ABI runs in a separate environment. Medaka polishing uses an isolated CPU environment, and the `figures` environment contains SnakeVision for documentation.

Run these commands from the pipeline directory.

```bash
pixi config set --local run-post-link-scripts false
pixi install --locked --quiet
pixi install --locked -e porechop --quiet
pixi install --locked -e medaka --quiet
pixi run --locked plassembler-db
```

The local Pixi setting disables package post-link scripts. Quiet mode suppresses their skipped-script notice. The Plassembler database setup checks for its required files and reuses an existing installation. On a new machine it downloads PLSDB into `plassembler_db/`.

The [manifest](pixi.toml) defines the dependencies, and the [lockfile](pixi.lock) records their resolved versions. The current lock includes Autocycler 0.8.2, Snakemake 9.27.2, Porechop_ABI 0.5.0, Filtlong 0.3.1, and DNAapler 1.4.0.

### 2.1 Medaka model

Medaka polishing is on by default. Retrieve the bacterial model in advance if the execution server has restricted internet access.

```bash
pixi run --locked -e medaka medaka tools download_models --models r1041_e82_400bps_bacterial_methylation
```

The workflow uses Medaka 2.2.1 with the selected model. Medaka can also resolve and download a model by name when it is first used. An absolute path to a local model file can be supplied with `--medaka-model`. [Medaka documentation](https://github.com/nanoporetech/medaka)

## 3. Running the pipeline

### 3.1 Input sample sheet

Create a comma-separated sample sheet with one row per sample. Give each sample a unique identifier and an ONT FASTQ path.

```csv
sample,nanopore,nanopore_2,genome_size
isolate_01,reads/isolate_01.fastq.gz,,2300000
isolate_02,reads/isolate_02_part1.fastq.gz,reads/isolate_02_part2.fastq.gz,
```

The required columns are `sample` and `nanopore`. Add `nanopore_2`, `nanopore_3` and further numbered columns to pool additional FASTQs for the same sample. Fill in the optional `genome_size` column with a known size in bases. Leave it blank to use `--genome-size`, the YAML fallback, or automatic estimation. A supplied size also sets an exact 300× read cap (see [section 4.1](#41-adapter-trimming-and-read-filtering)).

The optional `data_type` column defaults to `nanopore`. Rows labelled `nanopore` or `hybrid` are processed using their ONT reads. Relative FASTQ paths are resolved from the directory containing the CSV. Use unique sample IDs without path separators.

```bash
pixi run --locked autocycler-smk -i samples.csv -o results
```

### 3.2 Direct FASTQ input

Supply one or more FASTQ files using `-i` or `--input`. All files in the command are pooled as **one sample**. Both `.fastq` and `.fq` are accepted, with optional gzip compression. The sample name defaults to the first FASTQ filename with its extension removed. Use `--sample-name` to set it explicitly.

```bash
pixi run --locked autocycler-smk -i isolate_01.fastq.gz --outdir results
```

To pool files from the same isolate, list them together.

```bash
pixi run --locked autocycler-smk \
  -i reads/isolate_01_part1.fastq.gz reads/isolate_01_part2.fastq.gz \
  --sample-name isolate_01 -o results
```

Use a sample CSV when working with different isolates. For direct FASTQ input the wrapper generates the sample CSV automatically. A YAML list in `input` also represents one sample.

```yaml
input:
  - reads/isolate_01_part1.fastq.gz
  - reads/isolate_01_part2.fastq.gz
sample_name: isolate_01
```

### 3.3 Set genome size, assemblers and read subsets

The workflow estimates genome size with Raven from each sample's preprocessed reads by default. If you have a known or expected size, give it in bases using `--genome-size` or `autocycler.genome_size.bp` in YAML. A value in the sample CSV applies to that row. Autocycler uses the resulting size to calculate read depth for subsampling and passes it to assemblers where applicable.

Use `-a` or `--assemblers` to select any combination of the six supported assembly programs, and `-s` or `--subsamples` to choose the number of read subsets per assembler.

```bash
pixi run --locked autocycler-smk \
  -i reads.fastq.gz -o results -c 16 --genome-size 2300000 \
  -a flye raven myloasm -s 3
```

This example schedules nine draft assemblies per sample. With the default settings, all six assemblers process two subsets, giving twelve draft assembly attempts per sample. The number of subsets must be at least two.

### 3.4 Select read preprocessing and polishing

Use `--trimming on` to trim adapters with Porechop_ABI and `--filtering on` to filter reads with Filtlong. Both steps are on by default. For reads that you have already trimmed and filtered, turn both steps off.

```bash
pixi run --locked autocycler-smk \
  -i filtered.fastq.gz -o results --trimming off --filtering off
```

By default, Medaka polishes the Autocycler consensus with the preprocessed ONT reads and the polished FASTA is exported. Use `--medaka_polishing off` to skip this step and export the Autocycler consensus directly.

```bash
pixi run --locked autocycler-smk -i reads.fastq.gz -o results --medaka_polishing off
```

For finer control, set the thresholds under `read_qc.filtlong` in your YAML file or override them on the command line.

```bash
pixi run --locked autocycler-smk \
  -i reads.fastq.gz -o results \
  --trim-args="--adapter_threshold 95" \
  --filter-min-length 1500 --filter-min-mean-q 10 \
  --filter-keep-percent 90
```

Filtlong requires `--filter-keep-percent` to be greater than zero and less than 100. Autocycler sets the assembly subset sizes during subsampling. For Medaka, set the model and extra arguments under `polishing.medaka` in YAML or pass `--medaka-model` and `--medaka-args` on the command line.

### 3.5 Preview and execute

Run the wrapper without arguments to display the command-line options and examples.

```bash
pixi run --locked autocycler-smk
```

The bundled [`config.yaml`](config.yaml) controls the input sample sheet, output directory, read filtering, assembly and execution settings. After editing it, run the workflow with the configured settings.

```bash
pixi run --locked autocycler-smk --configfile config.yaml
```

Use `--configfile settings.yaml` to supply a separate configuration. Command-line options override the corresponding YAML settings. To check the workflow version, run `pixi run --locked autocycler-smk --version`.

Check the configured inputs and scheduled jobs with a dry run.

```bash
pixi run --locked autocycler-smk \
  --input samples.csv \
  --outdir results \
  --cores 16 \
  --dry-run
```

Then run the workflow with the desired output and scratch directories.

```bash
pixi run --locked autocycler-smk \
  --input samples.csv \
  --outdir results \
  --cores 16 \
  --temp-dir /path/to/local/scratch/autocycler-smk
```

Snakemake schedules jobs across all samples within the specified CPU budget. Running the same command again resumes the workflow using existing up-to-date outputs and reruns incomplete jobs. During an initial run, the per-cluster jobs are added after the clustering checkpoint has identified their inputs.

Independent samples continue by default when an individual sample fails. If a FASTQ is missing, the workflow reports the path and skips the affected sample. The final execution status remains nonzero if any samples fail or remain incomplete.

For network storage, the workflow pauses for one second before and after each shell job to allow file modification times to settle. The wrapper also allows up to 60 seconds for output files to become visible. These settings are defined in the YAML configuration.

### 3.6 Command-line options

| Option | Meaning | Default |
|---|---|---|
| `-i`, `--input` | Sample CSV or one sample's FASTQ files | `config.yaml` → `input` |
| `--sample-name` | Sample name for direct FASTQ input | First FASTQ basename |
| `--genome-size BP` | Genome size in bases for samples without a CSV size | Estimate with Raven |
| `-o`, `--outdir` | Workflow output directory | `config.yaml` → `working_dir` |
| `-c`, `--cores` | Total CPU cores available to Snakemake | 16 |
| `--temp-dir` | Location for retained working files | `<outdir>/temp` |
| `-a`, `--assemblers` | Select one or more assembly programs | plassembler, raven, myloasm, miniasm, flye, metamdbg |
| `-s`, `--subsamples` | Number of read subsets per assembler | 2 |
| `--trimming {on,off}` | Trim adapters with Porechop_ABI | on |
| `--filtering {on,off}` | Filter reads with Filtlong | on |
| `--medaka_polishing {on,off}` | Polish the Autocycler consensus with Medaka | on |
| `--configfile` | YAML file overriding the standard settings | Bundled `config.yaml` |
| `--dry-run`, `--no-dry-run` | Preview the scheduled work | Disabled |
| `--version` | Display the workflow version | |
| `--help` | Display CLI help | |

The [command-line wrapper](workflow/autocycler-smk.py) supplies the sample sheet and output directory to the [Snakefile](workflow/Snakefile), which includes the read-quality and assembly rules.

Existing commands using `--samples` and configuration files using `samples` are also accepted.

## 4. Workflow stages

### 4.1 Adapter trimming and read filtering

The [read-quality rules](workflow/rules/00_read_quality.smk) perform the following steps for each sample.

1. **SeqKit** randomly downsamples the raw reads when they exceed 300 times the genome size. It uses the genome size supplied for the sample, or assumes 5 Mb when none is given, which gives a cap of 1.5 Gb. Samples below the cap keep all their reads. Random selection retains the read-length distribution, so reads from small plasmids are kept in proportion. Change the cap with `read_qc.max_depth`, or set it to `null` to switch it off. This step also pools multiple FASTQs for a sample.
2. **Porechop_ABI** searches for sequencing adapters and trims the reads. SeqKit then assigns distinct identifiers where necessary, for example to the two parts of a read that Porechop_ABI has split.
3. **Filtlong** ranks reads by their FASTQ-derived quality. The default configuration applies a minimum length of 500 bp, a mean-quality threshold of 10, and a 95% keep fraction. Read length is left out of the ranking (`length_weight: 0`) because Filtlong's standard length weighting removes the shortest reads first, including those from small plasmids. Pigz compresses the filtered reads to `filtered.fastq.gz`.

In Filtlong 0.3.1, `min_mean_q` is expressed on a 0–100 mean-quality scale derived from FASTQ base correctness probabilities. A value of 10 is a permissive threshold on that scale. The quality ranking still affects the selected subset. See the [Filtlong documentation](https://github.com/rrwick/Filtlong) and [mean-quality calculation](https://github.com/rrwick/Filtlong/blob/v0.3.1/src/read.cpp).

When adapter trimming is disabled, SeqKit still assigns distinct read identifiers. When filtering is disabled, the reads are compressed without applying the Filtlong thresholds. The resulting FASTQ is used by subsequent assembly stages.

### 4.2 Genome size estimation and read subsampling

Autocycler uses the supplied genome size or estimates it with Raven on the preprocessed read set. It uses genome size and available read depth to size two read subsets by default (`autocycler subsample --count 2`). Subsampling reduces the amount of data processed by individual assemblers and introduces variation between their inputs. The subsets can overlap, depending on the available sequencing depth.

The genome size used, subset FASTQs, and subsampling metrics are retained under the sample's working directory. The number of subsets, random seed and minimum read depth are configurable.

### 4.3 Parallel long-read assembly

The [assembly rules](workflow/rules/10_assembly_autocycler.smk) define a separate Snakemake rule for each assembler. Each assembler processes every read subset, giving a total of 12 attempted assemblies per sample with the default settings.

| Assembler | Role in the workflow |
|---|---|
| [Plassembler](https://github.com/gbouras13/plassembler) | Long-read plasmid recovery |
| [Raven](https://github.com/lbcb-sci/raven) | Long-read assembly |
| [Myloasm](https://github.com/bluenote-1577/myloasm) | Alternative long-read assembly |
| [miniasm](https://github.com/lh3/miniasm) + [Minipolish](https://github.com/rrwick/Minipolish) | Overlap-based assembly with consensus polishing |
| [Flye](https://github.com/mikolmogorov/Flye) | Repeat-graph assembly with internal polishing |
| [metaMDBG](https://github.com/GaetanBenoitDev/metaMDBG) | Minimizer-space assembly |

The assemblers run through `autocycler helper` with the selected read type, estimated genome size and default relative contig depth cutoff of 0.1. Where helper output includes suitable depth information, this filters contigs below 10% of the longest contig's depth.

The default weighting follows the upstream Autocycler script. Flye contigs receive a consensus weight of 2, and circular Plassembler contigs receive a clustering weight of 3 to help retain small plasmid candidates. Each assembler has its own configurable arguments, working directory and log.

### 4.4 Consensus assembly

The assembly pool is processed by the following Autocycler commands.

| Command | Processing | Principal output |
|---|---|---|
| `compress` | Represent usable draft contigs as a common unitig graph | `input_assemblies.gfa` |
| `cluster` | Group similar contigs and identify clusters that pass assembly QC | `clustering.tsv`, `1_untrimmed.gfa` |
| `trim` | Reconcile overlaps at contig ends and exclude length outliers | `2_trimmed.gfa`, `2_trimmed.yaml` |
| `resolve` | Resolve repeat paths and derive the cluster consensus graph | `3_bridged.gfa`, `4_merged.gfa`, `5_final.gfa` |
| `combine` | Combine the resolved cluster graphs and calculate read-based depth estimates | `autocycler_assembly.fasta`, `autocycler_assembly.gfa`, `autocycler_assembly.yaml` |

Autocycler clustering is implemented as a Snakemake checkpoint. Once it finishes, Snakemake determines the QC-passing cluster IDs and schedules the corresponding trim and resolve jobs. The combine rule then waits for their final graphs.

The quality of the Autocycler consensus reflects the input assemblies and the consensus process. It is polished with Medaka before export unless polishing is switched off. Individual assembly tools can include their own polishing stages, as described above.

### 4.5 Medaka consensus polishing

Medaka is on by default. It aligns the preprocessed ONT read set to the Autocycler consensus and applies the configured neural-network model to polish the nucleotide sequence. The polished FASTA is exported as the final assembly, while the initial consensus FASTA and graph remain available in the per-sample results.

To polish existing assemblies independently of the assembly workflow, supply a folder containing FASTAs named for the sample IDs and a CSV listing the corresponding ONT reads.

```bash
pixi run --locked python workflow/medaka_correct_assemblies.py \
  --assemblies results/3_results_all_samples/0_final_assembly \
  --samples samples.csv --outdir results/medaka_corrected --threads 8
```

Add `--sample ID` to polish selected samples. The script uses the reads listed in the CSV before workflow trimming, filtering, or subsampling. It saves each corrected FASTA and its log in the separate output directory. Working files are retained in `<outdir>/temp` or the location specified by `--temp-dir`. On retry, existing corrected FASTAs are kept. Use a new output directory to compare a different Medaka model.

## 5. Configuration

The defaults are defined in [`config.yaml`](config.yaml).

### 5.1 General and read preprocessing settings

| Configuration key | Default | Description |
|---|---:|---|
| `working_dir` | . | Workflow results directory |
| `input` | 1_input_samples/samples.csv | Sample CSV or one sample's FASTQ path or list of paths. The default CSV is not included, so create it or use `-i` |
| `sample_name` | null | Name for direct FASTQ input, defaulting to the first FASTQ basename |
| `temp_dir` | temp | Working directory, relative to the output directory |
| `filesystem_delay` | 1 | Seconds to allow filesystem timestamps to settle before and after each job |
| `execution.cores` | 16 | Total CPU cores for Snakemake |
| `execution.keep_going` | true | Continue independent samples after a failure |
| `execution.latency_wait` | 60 | Seconds to wait for output files to become visible |
| `execution.dry_run` | false | Preview the scheduled jobs |
| `read_qc.trimming` | porechop_abi | Adapter trimming tool or `off` |
| `read_qc.filtering` | filtlong | Read filtering tool or `off` |
| `read_qc.porechop_args` | `""` | Additional Porechop_ABI arguments |
| `read_qc.max_depth` | 300 | Randomly downsample raw reads above this depth, or `null` to keep all reads |
| `read_qc.assumed_genome_size` | 5000000 | Genome size in bases used for the depth cap when none is supplied |
| `read_qc.filtlong.min_mean_q` | 10 | Filtlong threshold on its 0–100 quality scale |
| `read_qc.filtlong.min_length` | 500 | Minimum read length in bp |
| `read_qc.filtlong.keep_percent` | 95 | Percentage of bases to retain by read ranking |
| `read_qc.filtlong.length_weight` | 0 | Weight of read length in the Filtlong ranking. Filtlong's own default is 1 |
| `autocycler.selected_assemblers` | All six | Assemblers to run on each read subset |
| `autocycler.threads_per_assembly` | null | Threads for each assembler and the other multithreaded Autocycler steps. `null` uses a quarter of the cores, and at least 4 |
| `autocycler.assembly_timeout` | 4h | Time limit per assembler attempt |
| `autocycler.read_type` | ont_r10 | ONT R10 sequencing preset |
| `autocycler.min_depth_rel` | 0.1 | Relative contig depth filter |
| `autocycler.min_depth_abs` | null | Optional absolute contig depth filter |

Set the total CPU budget through `execution.cores` or `--cores`. Snakemake scales each rule's thread request to fit that budget. By default each assembler receives a quarter of the cores, and at least 4, so four assemblies run at once. To run more assemblies side by side, set a lower `autocycler.threads_per_assembly`. For example, 8 threads lets all twelve default assemblies of a sample run together on 100 cores. The default uses six assemblers and two subsets. Each additional subset schedules one assembly attempt for every selected assembler.

### 5.2 Individual assembler settings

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

### 5.3 Autocycler stage settings

The configuration also exposes options in the locked Autocycler version for subsampling and consensus generation.

| Configuration key under `autocycler` | Default | Description |
|---|---:|---|
| `genome_size.bp` | null | Known size in bases for samples without a CSV value, estimated with Raven when null |
| `genome_size.args` | `""` | Additional Raven arguments used during genome size estimation |
| `subsample.count` | 2 | Number of read subsets, at least two |
| `subsample.min_read_depth` | 25.0 | Minimum subset read depth |
| `subsample.seed` | 0 | Seed for reproducible read subsampling |
| `compress.kmer` | 51 | Graph k-mer length |
| `compress.max_contigs` | 25 | Maximum mean contig count per input assembly |
| `cluster.cutoff` | 0.2 | Hierarchical clustering distance cutoff |
| `cluster.min_assemblies` | null | Minimum number of supporting assemblies, automatic when null |
| `cluster.max_contigs` | 25 | Maximum mean contig count per input assembly |
| `cluster.manual` | null | Optional comma-separated clustering tree node numbers |
| `trim.min_identity` | 0.75 | Minimum identity for trimming alignments |
| `trim.max_unitigs` | 5000 | Maximum unitigs used in overlap alignment |
| `trim.mad` | 5.0 | Permitted cluster length variability in median absolute deviations |
| `combine.depth_kmer` | 19 | K-mer length for estimating read depth |

### 5.4 Polishing settings

| Configuration key | Default | Description |
|---|---|---|
| `polishing.tool` | medaka | Use `medaka` for ONT-read consensus polishing or `"off"` to export the Autocycler consensus directly |
| `polishing.medaka.model` | r1041_e82_400bps_bacterial_methylation | Model name or local model file |
| `polishing.medaka.args` | `""` | Additional `medaka_consensus` options |

### 5.5 Configuration file example

Relative `working_dir` and `input` paths in YAML are interpreted relative to the configuration file in which they are defined. Relative `temp_dir` values are interpreted relative to `working_dir`. Paths supplied through command-line options are resolved from the invoking directory.

The following YAML sets the Filtlong keep fraction to 90%, a total CPU budget of 32 cores and continued processing after individual failures. Save it as `settings.yaml`.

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
  trimming: porechop_abi
  filtering: filtlong
  filtlong:
    keep_percent: 90
autocycler:
  selected_assemblers: [flye, raven, myloasm, miniasm, metamdbg, plassembler]
  assembly_timeout: 6h
  subsample:
    count: 2
polishing:
  tool: medaka
```

```bash
pixi run --locked autocycler-smk --configfile settings.yaml
```

The configuration override merges with the bundled defaults. Explicit command-line arguments take precedence over their configuration entries, including the execution options.

## 6. Results and interpretation

### 6.1 Output structure

```text
results/
├── autocycler-smk_<run_id>.log
├── sample_status.tsv
├── 1_input_samples/
│   └── <run_id>/
│       ├── samples_original.csv   # when a CSV is supplied
│       ├── samples.csv
│       └── config.yaml
├── 2_results_per_sample/
│   └── <sample>/
│       ├── 1_quality_ont_reads/
│       │   ├── filtered.fastq.gz
│       │   ├── seqkit_sample.log
│       │   ├── porechop.log
│       │   ├── seqkit_rename.log
│       │   └── filtlong.log
│       ├── 2_autocycler_assembly_ont/
│       │   ├── autocycler_assembly.fasta
│       │   ├── autocycler_assembly.gfa
│       │   ├── autocycler_assembly.yaml
│       │   ├── clustering.tsv
│       │   ├── clustering.yaml
│       │   ├── joblog.tsv
│       │   └── logs/
│       └── 3_medaka_polishing/       # unless Medaka is off
│           ├── medaka_assembly.fasta
│           └── medaka.log
├── 3_results_all_samples/
│   ├── 0_final_assembly/
│   │   └── <sample>.fasta
│   ├── assembly_summary.tsv
│   └── version/
│       └── <run_id>/
│           ├── software_versions.tsv
│           └── installed_packages.tsv
└── temp/
    └── <sample>/
        ├── read_qc/
        ├── genome_size.txt
        ├── subsampled_reads/
        ├── assemblies/
        ├── input_assemblies.gfa
        ├── input_assemblies.yaml
        ├── qc_pass_graphs.txt
        └── clusters/
```

With `--temp-dir` set, the working files appear under the supplied directory in place of `results/temp/`. Separate attempt directories retain intermediate assembler data and generated graphs for diagnosis. Keep these files until you have finished reviewing the assemblies and any planned retries.

### 6.2 Final assemblies and metrics

Use `3_results_all_samples/0_final_assembly/<sample>.fasta` for downstream genomic analyses. The final FASTA contains the Medaka-polished consensus by default, or the Autocycler consensus when polishing is off. Inspect the associated Autocycler GFA to examine graph topology, especially when consensus components remain unresolved.

The cohort-wide `assembly_summary.tsv` contains one row per successfully completed or verified sample. It combines SeqKit statistics from the exported FASTA with the Autocycler consensus and clustering metrics, including the selected polishing tool, assembly length, number of sequences, N50, L50, largest sequence, GC content, N bases, resolution status, cluster topology counts, length-weighted mean cluster read depth, clustering score and successful or failed draft assembly attempts. When Medaka is enabled, the FASTA statistics describe the polished sequence and the graph metrics describe the preceding Autocycler consensus. Individual cluster metrics are available in the corresponding per-sample `autocycler_assembly.yaml`. Missing source metadata is recorded as `NA`.

| Output | Interpretation |
|---|---|
| `autocycler_assembly.yaml` | Total assembly length, number of unitigs, resolution status, and per-cluster length, topology and estimated read depth |
| `clustering.tsv` and `clustering.yaml` | Support for candidate genomic components across the input draft assemblies and cluster QC results |
| `joblog.tsv` | Assembler name, subset, exit code and directory of the assembly attempt |
| `medaka_assembly.fasta` | Polished consensus, produced unless Medaka is off |
| `subsample.yaml` | Input reads and bases, read subset sizes and associated metrics |
| `logs/trim_*.log`, `logs/resolve_*.log` | Evidence used for overlap trimming and consensus path resolution |

For example, the following fields describe the structure of an exported chromosome.

```yaml
consensus_assembly_unitigs: 1
consensus_assembly_fully_resolved: true
consensus_assembly_clusters:
  - topology: circular
```

A fully resolved circular cluster is consistent with a circular replicon. Evaluate its length, draft assembly support and local read agreement. Read-depth estimates describe coverage, while structural resolution describes the graph. Base-level consensus accuracy requires sequence-level validation.

### 6.3 Assembler failures and retries

The workflow can continue when an individual assembler times out or produces an empty or unusable FASTA. The corresponding entry in `joblog.tsv` records a nonzero exit code. For Plassembler, an empty plasmid output can also arise when no plasmid candidate is recovered. Read the corresponding assembler log to distinguish these cases.

Compression uses only the nonempty draft FASTAs. The workflow fails with an explicit message when none are usable or when clustering yields no QC-passing graphs. A failure at a later consensus stage is reported through Snakemake and its per-rule log.

### 6.4 Sample status and execution log

At the end of each execution, the wrapper reports the successful and failed or incomplete samples on the terminal and writes `sample_status.tsv` directly in the output directory. The table contains two columns, `sample` and `status` (`success` or `failed`). Snakemake checks that the final assembly and consensus FASTA are available and records completion with the intermediate working files. Previously completed assemblies count as successful when verified in the current run.

A timestamped `autocycler-smk_<run_id>.log` is always saved directly in the output directory. It includes the invoking user, host, operating system, Python version, working directory, command-line arguments, Snakemake commands and all captured standard output and standard error, sample status summary, execution times and exit code. Per-rule logs are also available under each sample's results directory. Dry runs are logged and preserve the execution status table.

Snakemake displays color in interactive terminals. Set `NO_COLOR=1` to disable Snakemake colors. Redirected Snakemake output and the saved log use plain text.

### 6.5 Input archive and software versions

Every wrapper invocation archives the ONT sample list with absolute read paths and the effective `config.yaml` together in `1_input_samples/<run_id>/`. When a CSV is supplied, the original is also archived as `samples_original.csv`. Direct FASTQ input generates the resolved sample list automatically. The workflow uses this archived configuration and resolved list. Each new invocation receives its own archive.

The folder `3_results_all_samples/version/<run_id>/` contains `software_versions.tsv` with the workflow version, Pixi version and installed command-line tool package versions, and `installed_packages.tsv` with the full package inventory of the execution environments. The Medaka environment is included when polishing is on or the environment is installed. Package versions and builds are taken from the installed environments. Each version folder describes the environment of that invocation, including dry runs and resumed executions. Earlier runs retain their own version reports.

## 7. Workflow diagrams

### 7.1 Rule dependencies

[![SnakeVision rule dependency graph showing individual assembler rules and the complete consensus path](docs/figures/snakevision.png)](docs/figures/snakevision.svg)

*Rule-level view of the default workflow. Each named assembler rule represents two independent jobs for a sample at the default subset count. The cluster-to-trim connection represents the dynamic checkpoint callback. The separate read-input connection to `autocycler_combine` is used for read depth estimation.*

## 8. References and attribution

- Wick RR et al. Autocycler: long-read consensus assembly for bacterial genomes. *Bioinformatics* (2025). [doi:10.1093/bioinformatics/btaf474](https://doi.org/10.1093/bioinformatics/btaf474).
- The assembly stages and weighting are adapted from Ryan Wick’s Autocycler workflow. [Autocycler documentation](https://github.com/rrwick/Autocycler/wiki) and [upstream assembly workflow](https://github.com/rrwick/Autocycler/tree/dabc1a9c5bfb2ab089863ee50124e90438916ed5/pipelines/Automated_Autocycler_Bash_script_by_Ryan_Wick).
- [Porechop_ABI](https://github.com/bonsai-team/Porechop_ABI) and [Filtlong](https://github.com/rrwick/Filtlong) for ONT read processing.
- [Medaka](https://github.com/nanoporetech/medaka) for consensus polishing.
- [Snakemake](https://snakemake.readthedocs.io/) and [Pixi](https://pixi.sh/) for workflow scheduling and environment management.
- [SlitherFlow](https://github.com/mikemartinez99/slitherFlow) and [SnakeVision](https://github.com/OpenOmics/snakevision) for the workflow figures.

## 9. License

The autocycler-smk wrapper is licensed under the BSD 3-Clause License. See [LICENSE](LICENSE).

[Autocycler](https://github.com/rrwick/Autocycler) itself, by Ryan Wick, is licensed under the GNU General Public License, version 3 (GPL-3.0). The wrapper installs and runs it as a separate program, and its license is unchanged.

One file is an exception to the BSD license. The [assembly rules](workflow/rules/10_assembly_autocycler.smk) are adapted from Ryan Wick's GPL-3.0 Autocycler script and remain under [GPL-3.0](LICENSES/GPL-3.0.txt). The other tools used by the workflow keep their own licenses.
