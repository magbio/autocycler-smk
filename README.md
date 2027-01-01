# Autocycler-smk

**Version 0.5.1** ([changes](CHANGELOG.md))

**Autocycler-smk** is a Snakemake pipeline around [Autocycler](https://github.com/rrwick/Autocycler) for ONT-only bacterial genome assembly. It runs Autocycler unchanged and automates the steps before and after the consensus, **for one or many samples**. It includes fallbacks for failed assemblers, fragmented drafts and low read depth, and checks each genome for completeness, circularity and suspicious polishing changes.

1. [Workflow overview](#1-workflow-overview)
2. [Installation](#2-installation)
3. [Running the pipeline](#3-running-the-pipeline)
4. [Workflow stages](#4-workflow-stages)
5. [Configuration](#5-configuration)
6. [Results and interpretation](#6-results-and-interpretation)
7. [Workflow diagrams](#7-workflow-diagrams)
8. [Repository layout](#8-repository-layout)
9. [References and attribution](#9-references-and-attribution)
10. [License](#10-license)

## 1. Workflow overview

Each sample starts with demultiplexed ONT reads from one or more FASTQ files. Give FASTQ files directly for one sample, or use a sample CSV for multiple samples. Snakemake schedules the same workflow independently for each sample.

[![ONT workflow with genome size estimation, read filtering and adapter trimming, six parallel assemblers, draft filter, Autocycler consensus, Medaka polishing, DCS removal and contig filter](docs/figures/workflow.png)](docs/figures/workflow.svg?raw=true)

1. **Prepare the reads.** Autocycler uses the supplied genome size or estimates it with Raven from a random read sample. Filtlong then keeps the best reads up to 100× depth and favours long reads, and Porechop_ABI trims adapters. Rasusa can randomly downsample the reads first, but is off by default. Switch the steps with `--downsampling`, `--filtering` and `--trimming`.
2. **Generate draft assemblies.** Autocycler generates two read subsets by default. Each of the six assemblers in the figure processes both subsets, giving 12 draft attempts per sample. Use `--assemblers` and `--subsamples` to change this. Use at least three assemblers if possible: drafts from only one assembler can share the same errors, and the sample then gets a warning.
3. **Build the consensus.** Fragmented drafts are left out: the longest contig of a draft must reach 80% of the genome size. If fewer than two drafts reach it, all drafts are used. For species with two large chromosomes, such as *Vibrio*, use `--chromosomes 2`: the two longest contigs together must then reach 90%. Autocycler compresses the selected drafts into a shared graph, groups similar contigs, then trims and resolves each cluster that passes quality checks. It combines the resolved graphs into the sample consensus and uses the prepared reads to estimate depth.
4. **Export and check the final assembly.** By default, Medaka uses the prepared reads to polish the Autocycler consensus, and three kinds of contigs are removed before export: the ONT control strand DCS (phage lambda), contigs shorter than 1,000 bp, and contigs with a mean read coverage below 10×. Switch these steps off with `--medaka_polishing off`, `--dcs-removal off`, `--min-contig-length 0` and `--min-contig-coverage 0`. Each sample is then marked `OK`, `WARNING`, `INCOMPLETE` or `FAILED` (see [section 4.7](#47-quality-check)). If there is no complete consensus but at least one draft is complete, the quality table shows where to find it.

Final FASTAs are collected in `3_results_all_samples/0_final_assembly/`. The quality summary, assembly summary and sample status table are described in [Results and interpretation](#6-results-and-interpretation).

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

The [manifest](pixi.toml) defines the dependencies, and the [lockfile](pixi.lock) records their resolved versions. The optional Conda environments in [`workflow/envs/`](workflow/envs) repeat the main tool versions, so update them together with the lockfile. The current lock includes Autocycler 0.8.2, Snakemake 9.27.2, Rasusa 5.1.1, Porechop_ABI 0.5.0, Filtlong 0.3.1, and DNAapler 1.4.0.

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

The required columns are `sample` and `nanopore`. Add `nanopore_2`, `nanopore_3` and further numbered columns to pool additional FASTQs for the same sample. Fill in the optional `genome_size` column with a known size in bases. Leave it blank to use `--genome-size`, the YAML fallback, or automatic estimation. The genome size determines how many reads are kept (see [section 4.1](#41-genome-size-and-read-preparation)). [`config/samples.csv`](config/samples.csv) is an example to copy.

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

The workflow estimates the genome size of each sample with `autocycler helper genome_size`, which runs Raven on a random sample of the raw reads. If you have a known or expected size, give it in bases using `--genome-size` or `autocycler.genome_size.bp` in YAML. A value in the sample CSV applies to that row. The estimate is then skipped. The genome size determines how many reads are kept, the depth of the read subsets, and whether an assembly is complete. It is also passed to the assemblers where applicable.

Use `-a` or `--assemblers` to select any combination of the six supported assembly programs, and `-s` or `--subsamples` to choose the number of read subsets per assembler.

```bash
pixi run --locked autocycler-smk \
  -i reads.fastq.gz -o results -c 16 --genome-size 2300000 \
  -a flye raven myloasm -s 3
```

This example schedules nine draft assemblies per sample. With the default settings, all six assemblers process two subsets, giving twelve draft assembly attempts per sample. The number of subsets must be at least two. Plassembler assembles only plasmids, so select at least one other assembler with it.

If you use only one assembler, add subsets, for example `-a flye -s 4`. Autocycler needs at least two drafts that agree.

For species with two large chromosomes, such as *Vibrio*, *Brucella* or *Burkholderia*, give the number of chromosomes. The setting applies to all samples of a run, so run species with different numbers separately.

```bash
pixi run --locked autocycler-smk -i vibrio.csv -o results_vibrio --chromosomes 2
```

### 3.4 Select read preprocessing and polishing

Filtlong keeps the best reads up to 100× depth, and Porechop_ABI trims adapters. Both are on by default. Rasusa is an optional first step that picks reads at random. Switch each one with `--filtering`, `--trimming` and `--downsampling`.

Set another depth for Filtlong with `--target-depth`. With 0, all reads that pass the length and quality limits are kept.

```bash
pixi run --locked autocycler-smk -i reads.fastq.gz -o results --target-depth 150
```

To use only Rasusa, switch the other two steps off. `--max-depth` sets its read depth and also switches Rasusa on.

```bash
pixi run --locked autocycler-smk \
  -i reads.fastq.gz -o results --max-depth 100 --filtering off --trimming off
```

For reads that you have already trimmed and filtered, turn both steps off.

```bash
pixi run --locked autocycler-smk \
  -i filtered.fastq.gz -o results --trimming off --filtering off
```

If small plasmids matter for your samples, read [Small plasmids](#small-plasmids) first, because the default read selection can remove their reads.

By default, Medaka polishes the Autocycler consensus with the prepared ONT reads and the polished FASTA is exported. Use `--medaka_polishing off` to skip this step and export the Autocycler consensus directly.

```bash
pixi run --locked autocycler-smk -i reads.fastq.gz -o results --medaka_polishing off
```

By default, contigs of the ONT control strand DCS, contigs shorter than 1,000 bp and contigs with a mean read coverage below 10× are removed from the final assembly (see [section 4.6](#46-contig-filter)). Use `--dcs-removal off` to keep DCS. Change the other two limits as follows, or set them to 0 to keep all contigs.

```bash
pixi run --locked autocycler-smk -i reads.fastq.gz -o results --min-contig-length 500 --min-contig-coverage 5
```

For finer control, set the thresholds under `read_qc.filtlong` in your YAML file or override them on the command line.

```bash
pixi run --locked autocycler-smk \
  -i reads.fastq.gz -o results \
  --trim-args="--adapter_threshold 95" \
  --filter-min-length 1500 --filter-min-mean-q 10 \
  --filter-length-weight 2
```

Autocycler sets the assembly subset sizes during subsampling. For Medaka, set the model and extra arguments under `polishing.medaka` in YAML or pass `--medaka-model` and `--medaka-args` on the command line.

### 3.5 Preview and execute

Run the wrapper without arguments to display the command-line options and examples.

```bash
pixi run --locked autocycler-smk
```

The bundled [`config/config.yaml`](config/config.yaml) controls the input sample sheet, output directory, read preparation, assembly and execution settings. After editing it, run the workflow with the configured settings.

```bash
pixi run --locked autocycler-smk --configfile config/config.yaml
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

### 3.6 Run with Snakemake directly

The workflow follows the standard Snakemake layout, so it also runs without the wrapper. Edit `config/samples.csv` and `config/config.yaml`, then run Snakemake from the repository root. Pixi is the default way to install the software. As an alternative, `--sdm conda` makes Snakemake install the same tool versions from [`workflow/envs/`](workflow/envs), without Pixi. Install the [Plassembler database](config/README.md#plassembler-database) first.

```bash
snakemake --cores 16 --sdm conda --dry-run
snakemake --cores 16 --sdm conda
```

Snakemake loads [`profiles/default`](profiles/default/config.yaml) automatically. The wrapper adds the run log, sample status table, quality and assembly summaries, Excel file and version reports, which plain Snakemake runs do not produce.

To check an installation, run the small simulated test case with Pixi or with Conda. The results appear in `.test/results/`. Both Plassembler attempts fail in this test because the simulated 60 kb genome is too small to be recognised as a chromosome. The other assemblers and the final assembly should succeed.

```bash
pixi run --locked autocycler-smk --configfile .test/config/config.yaml -c 4
snakemake --cores 4 --sdm conda --directory .test
```

### 3.7 Command-line options

| Option | Meaning | Default |
|---|---|---|
| `-i`, `--input` | Sample CSV or one sample's FASTQ files | `config/config.yaml` → `input` |
| `--sample-name` | Sample name for direct FASTQ input | First FASTQ basename |
| `--genome-size BP` | Genome size in bases for samples without a CSV size | Estimate with Raven |
| `-o`, `--outdir` | Workflow output directory | `config/config.yaml` → `working_dir` |
| `-c`, `--cores` | Total CPU cores available to Snakemake | 16 |
| `--temp-dir` | Location for retained working files | `<outdir>/temp` |
| `-a`, `--assemblers` | Select one or more assembly programs | plassembler, raven, myloasm, miniasm, flye, metamdbg |
| `-s`, `--subsamples` | Number of read subsets per assembler | 2 |
| `--downsampling {on,off}` | Randomly downsample deeply sequenced samples with Rasusa | off |
| `--max-depth X` | Read depth that Rasusa keeps. Also switches Rasusa on | 300 |
| `--filtering {on,off}` | Filter reads with Filtlong | on |
| `--target-depth X` | Read depth that Filtlong keeps. 0 keeps all reads that pass the other limits | 100 |
| `--trimming {on,off}` | Trim adapters with Porechop_ABI | on |
| `--medaka_polishing {on,off}` | Polish the Autocycler consensus with Medaka | on |
| `--dcs-removal {on,off}` | Remove contigs of the ONT control strand DCS (phage lambda) | on |
| `--min-contig-length BP` | Remove shorter contigs from the final assembly. 0 keeps all contigs | 1000 |
| `--min-contig-coverage X` | Remove contigs with a lower mean read coverage. 0 keeps all contigs | 10 |
| `--chromosomes N` | Number of large chromosomes of the species. With 2, the two longest contigs are checked together | 1 |
| `--min-chromosome-percent PCT` | Minimum length of the chromosomes in % of the genome size, for drafts and final assemblies. 0 switches it off | 80, or 90 with two or more chromosomes |
| `--configfile` | YAML file overriding the standard settings | Bundled `config/config.yaml` |
| `--dry-run`, `--no-dry-run` | Preview the scheduled work | Disabled |
| `--version` | Display the workflow version | |
| `--help` | Display CLI help | |

The [command-line wrapper](bin/autocycler-smk.py) supplies the sample sheet and output directory to the [Snakefile](workflow/Snakefile), which includes the read-quality, assembly, polishing, contig filter and final assembly rules. Its fixed Snakemake options are in the [default profile](profiles/default/config.yaml).

Existing commands using `--samples` and configuration files using `samples` are also accepted.

## 4. Workflow stages

### 4.1 Genome size and read preparation

The [read-quality rules](workflow/rules/00_read_quality.smk) prepare the reads of each sample. When a sample has several FASTQs, SeqKit first pools them into one file.

1. **Genome size.** Autocycler uses the supplied genome size, or estimates it with Raven (`autocycler helper genome_size`). For the estimate, Rasusa picks 250 Mb of the raw reads at random (`autocycler.genome_size.sample_bases`), which is 50× for a 5 Mb genome.
2. **Rasusa** (off by default) randomly downsamples the reads to 300 times the genome size. Change the depth with `--max-depth` or `read_qc.max_depth`.
3. **Filtlong** removes reads that are shorter than 1,000 bp or have a mean quality below 10. It then ranks the reads by length and quality and keeps the best ones up to 100 times the genome size.
4. **Porechop_ABI** searches for sequencing adapters and trims the reads. It splits reads that have an adapter in the middle, and SeqKit gives both parts a distinct name. As Filtlong runs first, only the selected reads have to be trimmed.

Each step uses the output of the preceding one, and steps 2 to 4 can be switched off separately. The last one writes `filtered.fastq.gz`. When all three are off, the workflow uses the input reads directly. All later steps use the same reads: the assemblers, the consensus, Medaka and the coverage calculation.

In Filtlong 0.3.1, `min_mean_q` is expressed on a 0–100 mean-quality scale derived from FASTQ base correctness probabilities. A value of 10 is a permissive threshold on that scale. See the [Filtlong documentation](https://github.com/rrwick/Filtlong) and [mean-quality calculation](https://github.com/rrwick/Filtlong/blob/v0.3.1/src/read.cpp).

#### Why long reads are favoured

A draft assembly breaks at a repeat unless some reads are longer than the repeat. The longest repeats of most bacterial genomes are the rRNA operons, with 5–6 kb. In samples with short reads, only a few reads span an operon, and random selection loses most of them. The drafts then break at different operons, and Autocycler cannot build a complete consensus.

The table shows the number of reads that span each of the six rRNA operons in an isolate with a read N50 of 3.1 kb and a depth of 278×.

| Reads | Depth | Reads per operon |
|---|---:|---|
| All reads | 278× | 4, 3, 6, 12, 4, 8 |
| Read subset of version 0.3.0 | 67× | 0, 0, 1, 0, 2, 1 |
| Read subset with the current settings | 90× | 2, 2, 3, 10, 4, 6 |

#### Small plasmids

Small plasmids produce only short reads. When long reads are favoured, these reads are removed first, and small plasmids can be missing from the assembly. Plassembler cannot recover them either, because it uses the same reads. The table shows the share of reads kept when one isolate was downsampled from 515× to 300×.

| Read length | Filtlong, `length_weight: 1` | Filtlong, `length_weight: 0` | Rasusa |
|---|---:|---:|---:|
| Below 2 kb | 0% | 77% | 58% |
| 2–5 kb | 0% | 78% | 58% |
| 5–10 kb | 0% | 75% | 58% |
| 10 kb and longer | 70% | 60% | 59% |

If small plasmids matter, use these settings. They keep the mix of read lengths, as in version 0.3.0.

```yaml
read_qc:
  downsampling: rasusa
  filtlong:
    target_depth: 0
    length_weight: 0
    keep_percent: 95
```

### 4.2 Read subsampling

Autocycler uses the genome size and the available read depth to size two read subsets by default (`autocycler subsample --count 2`). The subsets give the assemblers different inputs. They overlap, and the overlap depends on the sequencing depth.

The minimum read depth of a subset is 75× (`autocycler.subsample.min_read_depth`). With 100× of prepared reads, each subset then has about 90×, so that it keeps most of the long reads. For samples with less than 100×, the workflow lowers the value to 75% of the read depth, but not below 25×. Autocycler rejects samples with a read depth below 25×.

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

### 4.4 Draft filter and consensus assembly

Autocycler needs complete drafts, in which each replicon is one contig. Before the consensus, fragmented drafts are therefore left out. A draft is complete when its longest contig reaches 80% of the genome size.

| Complete drafts | Drafts used for the consensus |
|---|---|
| 3 or more | The complete drafts |
| 2 | The complete drafts, with a warning because the support is low |
| 0 or 1 | All drafts, with a warning |

Plassembler drafts are always used, because they contain only plasmids. The table `draft_assemblies.tsv` lists each draft, the length of its chromosomes in % of the genome size, and whether it was used. A plasmid that is present mainly in the fragmented drafts can lose support. To use all drafts, set `quality_check.draft_filter: "off"`.

**Species with several large chromosomes.** With `--chromosomes 2`, the two longest contigs of a draft together must reach 90% of the genome size. The limit is stricter than for one chromosome, because a broken small chromosome changes the sum only a little. The lengths of the individual chromosomes are not needed. Change the limit with `--min-chromosome-percent`.

The filter is the script [`filter_drafts.py`](workflow/scripts/filter_drafts.py). It needs only Python and also runs without the workflow, between the assemblers and `autocycler compress`:

```bash
python3 workflow/scripts/filter_drafts.py --genome_size 2300000 \
  --out_dir complete_drafts assemblies/*.fasta > draft_assemblies.tsv
```

The selected drafts are copied to `complete_drafts/`. For species with two large chromosomes, add `--chromosomes 2`.

The selected drafts are processed by the following Autocycler commands.

| Command | Processing | Principal output |
|---|---|---|
| `compress` | Represent the contigs of the selected drafts as a common unitig graph | `input_assemblies.gfa` |
| `cluster` | Group similar contigs and identify clusters that pass assembly QC | `clustering.tsv`, `1_untrimmed.gfa` |
| `trim` | Reconcile overlaps at contig ends and exclude length outliers | `2_trimmed.gfa`, `2_trimmed.yaml` |
| `resolve` | Resolve repeat paths and derive the cluster consensus graph | `3_bridged.gfa`, `4_merged.gfa`, `5_final.gfa` |
| `combine` | Combine the resolved cluster graphs and calculate read-based depth estimates | `autocycler_assembly.fasta`, `autocycler_assembly.gfa`, `autocycler_assembly.yaml` |

Autocycler clustering is implemented as a Snakemake checkpoint. Once it finishes, Snakemake determines the QC-passing cluster IDs and schedules the corresponding trim and resolve jobs. The combine rule then waits for their final graphs.

The quality of the Autocycler consensus reflects the input assemblies and the consensus process. It is polished with Medaka before export unless polishing is switched off. Individual assembly tools can include their own polishing stages, as described above.

### 4.5 Medaka consensus polishing

Medaka is on by default. It aligns the prepared ONT reads to the Autocycler consensus and applies the configured neural-network model to polish the nucleotide sequence. The polished FASTA continues to the contig filter and export, while the initial consensus FASTA and graph remain available in the per-sample results. Medaka keeps only the contig names, so the workflow adds the depth and circularity from Autocycler back to the FASTA headers.

**Check of the changes.** Medaka corrects single errors well. When the draft lacks a longer piece of sequence, it can fill the gap with wrong sequence. The workflow therefore compares the assembly before and after polishing, and gives a warning when Medaka

- inserts, deletes or replaces 50 bp or more at once, or
- makes 10 or more changes close together, with at most 100 unchanged bases between them.

The polished assembly is still used. The table `medaka_changes.tsv` lists all changed regions with their position in the Autocycler consensus, and marks those with a warning. Compare them with `autocycler_assembly.fasta` before you use these regions. The tables `medaka_summary.tsv` and `medaka_changes.tsv` in `3_results_all_samples/` show the corrections of [all samples](#62-final-assemblies-and-metrics).

To polish existing assemblies independently of the assembly workflow, supply a folder containing FASTAs named for the sample IDs and a CSV listing the corresponding ONT reads.

```bash
pixi run --locked python bin/medaka_correct_assemblies.py \
  --assemblies results/3_results_all_samples/0_final_assembly \
  --samples samples.csv --outdir results/medaka_corrected --threads 8
```

Add `--sample ID` to polish selected samples. The script uses the reads listed in the CSV before any read preparation or subsampling. It saves each corrected FASTA and its log in the separate output directory. Working files are retained in `<outdir>/temp` or the location specified by `--temp-dir`. On retry, existing corrected FASTAs are kept. Use a new output directory to compare a different Medaka model.

### 4.6 Contig filter

Before export, the [contig filter rules](workflow/rules/25_contig_filter.smk) remove three kinds of contigs from the polished assembly, or from the Autocycler consensus when polishing is off. The steps run in this order, and each one can be switched off.

| Step | Removes | Setting | Removed contigs |
|---|---|---|---|
| DCS control strand | Contigs that consist of DCS to at least 50% | `dcs_removal.min_dcs_percent`, `--dcs-removal` | `dcs_contigs.fasta` |
| Length | Contigs shorter than 1,000 bp | `contig_filter.min_length`, `--min-contig-length` | `short_contigs.fasta` |
| Coverage | Contigs with a mean read coverage below 10× | `contig_filter.min_coverage`, `--min-contig-coverage` | `low_coverage_contigs.fasta` |

All results of these steps are saved in `4_contig_filter/`. The numbers of removed contigs are in the columns `dcs_contigs_removed`, `short_contigs_removed` and `low_coverage_contigs_removed` of `assembly_summary.tsv`. A sample fails if a step leaves no contigs.

**DCS control strand.** Some ONT library kits add the DNA control strand (DCS), a 3.6 kb fragment of phage lambda, as a positive control. Its reads can assemble into an extra contig that is not part of the isolate. minimap2 (`-x asm5`) aligns the contigs to the [DCS sequence](workflow/resources/DCS.fasta). The share of DCS in the whole contig decides, not the contig length. Contigs with several DCS copies are therefore also removed. Chromosomes with a lambda prophage, complete lambda phages, and plasmids with a short lambda-like region are kept.

**Coverage.** minimap2 (`-x map-ont`) maps the prepared reads (`filtered.fastq.gz`) to the contigs that are left. These are the reads from which Autocycler draws the subsets for the assemblers. SAMtools then calculates the mean coverage of each contig (`coverage_per_contig.tsv`). The mean coverage of the sample (`coverage_sample.tsv`) is weighted by contig length and includes the contigs that the coverage filter removes. Both tables are also written when the coverage limit is 0. It describes the reads that were kept, with at most about 100× by default, and not the full sequencing depth.

The DCS and coverage steps are adapted from [nanobacta](https://gitlab.com/FLI_Bioinfo/nanobacta).

### 4.7 Quality check

The wrapper checks each final assembly and writes the result to `quality_summary.tsv`. Samples that need attention are also listed in the terminal. No assembly is removed or changed.

| Status | Meaning |
|---|---|
| `OK` | No warnings |
| `WARNING` | The assembly reaches the minimum length, but there is at least one warning |
| `INCOMPLETE` | The longest contig is shorter than 80% of the genome size. Do not use this assembly as a complete genome |
| `FAILED` | The sample has no final assembly |

| Warning | Setting under `quality_check` |
|---|---|
| Fewer than three complete drafts | `min_chromosome_percent` |
| All drafts used for the consensus are from one assembler | |
| The longest sequence is not fully resolved by Autocycler | |
| The longest contig is not circular | |
| The assembly has fewer contigs than chromosomes | `chromosomes` |
| The read N50 is below 8 kb | `min_read_n50` |
| Medaka made large or clustered changes | `medaka_indel_bp`, `medaka_clustered_changes` |

The read N50 is calculated from the prepared reads. For linear chromosomes, the warning about circularity is expected.

With `--chromosomes 2`, the two longest contigs together must reach 90% of the genome size, and both must be fully resolved and circular.

**Complete drafts without a complete consensus.** Autocycler can fail even though a draft is complete, for example when the other drafts are fragmented. For samples that are `INCOMPLETE` or `FAILED`, the warnings therefore list the complete drafts and their folder. No other draft confirms them, so check a draft before you use it. It is neither polished nor filtered.

## 5. Configuration

The defaults are defined in [`config/config.yaml`](config/config.yaml). The [configuration guide](config/README.md) describes the sample sheet, every setting and how relative paths are resolved.

To change settings, edit `config/config.yaml`, or save only the values you want to change in your own YAML file and pass it with `--configfile`. Your file is merged with the defaults, and command-line options take precedence over both. The flags of the Autocycler commands are changed in the same way, see [Own settings file](config/README.md#own-settings-file).

Settings are checked before the run starts. For a misspelled name or a value outside its limits, the message shows the line and how to correct it.

```bash
pixi run --locked autocycler-smk --configfile settings.yaml
```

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
│       │   ├── filtered.fastq.gz    # unless all read preparation steps are off
│       │   ├── read_statistics.tsv
│       │   ├── pool_reads.log       # when a sample has several FASTQs
│       │   ├── sample_reads_for_genome_size.log  # unless the genome size is given
│       │   ├── rasusa.log           # when downsampling is on
│       │   ├── filtlong.log
│       │   ├── porechop.log
│       │   └── read_statistics.log
│       ├── 2_autocycler_assembly_ont/
│       │   ├── autocycler_assembly.fasta
│       │   ├── autocycler_assembly.gfa
│       │   ├── autocycler_assembly.yaml
│       │   ├── clustering.tsv
│       │   ├── clustering.yaml
│       │   ├── draft_assemblies.tsv
│       │   ├── joblog.tsv
│       │   └── logs/
│       ├── 3_medaka_polishing/       # unless Medaka is off
│       │   ├── medaka_assembly.fasta
│       │   ├── medaka_changes.tsv
│       │   ├── medaka.log
│       │   └── ...                  # logs of the header and comparison steps
│       └── 4_contig_filter/          # FASTAs of removed contigs are empty if there are none
│           ├── dcs_contigs.fasta     # unless DCS removal is off
│           ├── dcs_contigs.txt
│           ├── dcs_alignments.paf
│           ├── short_contigs.fasta   # unless the minimum contig length is 0
│           ├── low_coverage_contigs.fasta
│           ├── low_coverage_contigs.txt
│           ├── coverage_per_contig.tsv
│           ├── coverage_sample.tsv
│           └── logs/
├── 3_results_all_samples/
│   ├── 0_final_assembly/
│   │   └── <sample>.fasta
│   ├── autocycler-smk_summary.xlsx  # all tables in one Excel file
│   ├── quality_summary.tsv
│   ├── assembly_summary.tsv
│   ├── medaka_summary.tsv            # unless Medaka is off
│   ├── medaka_changes.tsv            # unless Medaka is off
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
        ├── medaka/
        ├── qc_pass_graphs.txt
        └── clusters/
```

With `--temp-dir` set, the working files appear under the supplied directory in place of `results/temp/`. Separate attempt directories retain intermediate assembler data and generated graphs for diagnosis. Keep these files until you have finished reviewing the assemblies and any planned retries.

### 6.2 Final assemblies and metrics

Use `3_results_all_samples/0_final_assembly/<sample>.fasta` for downstream genomic analyses. The final FASTA contains the Medaka-polished consensus by default, or the Autocycler consensus when polishing is off, without the contigs removed by the [contig filter](#46-contig-filter). Inspect the associated Autocycler GFA to examine graph topology, especially when consensus components remain unresolved.

`autocycler-smk_summary.xlsx` contains the tables of all samples in one Excel file. Each sheet has the name of its table:

| Sheet | Content |
|---|---|
| `quality_summary`, `assembly_summary` | One row per sample, described below |
| `medaka_summary`, `medaka_changes` | Corrections of Medaka, unless Medaka is off |
| `draft_assemblies`, `coverage_per_contig`, `read_statistics` | The tables of this name from the folders of all successful samples |
| `software_versions`, `installed_packages` | [Software versions](#65-input-archive-and-software-versions) of this run |

Every run writes the file again, so close it in Excel before you start a run with the same output directory.

Start with `quality_summary.tsv`, or the first sheet of the Excel file. It has one short row per sample.

| Column | Content |
|---|---|
| `status`, `warnings` | Result of the [quality check](#47-quality-check) and the reasons for it |
| `genome_size_bp` | Supplied or estimated genome size |
| `assembly_bp`, `contigs` | Length and number of contigs of the final assembly |
| `chromosome_pct` | Length of the longest contig in % of the genome size. With `--chromosomes 2`, of the two longest contigs together |
| `chromosome_circular` | Whether the longest contig is circular. With `--chromosomes 2`, whether both are |
| `circular_contigs` | Number of circular contigs in the final assembly |
| `mean_coverage_x` | Mean coverage of the prepared reads |
| `read_n50_bp` | N50 of the prepared reads |
| `drafts_used` | Draft assemblies used for the consensus |
| `medaka_warning` | Whether Medaka made large or clustered changes |

The full table `assembly_summary.tsv` contains one row per successfully completed or verified sample. It combines SeqKit statistics from the exported FASTA with the Autocycler consensus and clustering metrics, including the selected polishing tool, assembly length, number of sequences, N50, L50, largest sequence, GC content, N bases, resolution status, cluster topology counts, length-weighted mean cluster read depth, mean read coverage, clustering score, successful or failed draft assembly attempts, the numbers of removed contigs, and the values of the quality check. The FASTA statistics describe the exported sequence, after polishing and contig removal. The graph and cluster metrics describe the preceding Autocycler consensus, so they still include the removed contigs. `mean_read_depth_x` is Autocycler's k-mer based estimate for the consensus, and `mean_coverage_x` is calculated from the reads mapped to the polished contigs. Individual cluster metrics are available in the corresponding per-sample `autocycler_assembly.yaml`. Missing source metadata is recorded as `NA`.

Two tables show the corrections of Medaka in the final assemblies of all samples. `medaka_summary.tsv` has one row per sample, also for samples without corrections:

| Column | Content |
|---|---|
| `substitutions`, `insertions`, `deletions` | Number of corrections of each type. An insertion or deletion of several bases counts once |
| `largest_indel_bp` | Length of the longest insertion or deletion |
| `changed_regions` | Number of regions with corrections. Corrections with at most 100 unchanged bases between them belong to the same region |
| `warning_regions` | Number of regions with a [warning](#45-medaka-consensus-polishing) |

`medaka_changes.tsv` lists each region with its contig and its position in the Autocycler consensus. `replaced_bp` is the length of a sequence that differs so much that single corrections cannot be counted.

| Output | Interpretation |
|---|---|
| `autocycler_assembly.yaml` | Total assembly length, number of unitigs, resolution status, and per-cluster length, topology and estimated read depth |
| `clustering.tsv` and `clustering.yaml` | Support for candidate genomic components across the input draft assemblies and cluster QC results |
| `read_statistics.tsv` | Number, total length and N50 of the prepared reads |
| `draft_assemblies.tsv` | Length of the chromosomes of each draft in % of the genome size, and whether the draft was used |
| `joblog.tsv` | Assembler name, subset, exit code and directory of the assembly attempt |
| `medaka_assembly.fasta` | Polished consensus, produced unless Medaka is off |
| `medaka_changes.tsv` | Regions that Medaka changed, with a warning for large or clustered changes |
| `coverage_per_contig.tsv` | Length, number of mapped reads, percentage of covered bases and mean read coverage of each contig |
| `coverage_sample.tsv` | Mean read coverage of the sample |
| `dcs_contigs.fasta`, `short_contigs.fasta`, `low_coverage_contigs.fasta` | Contigs removed from the final assembly, by reason |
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

Compression uses only the drafts that are marked as used in `draft_assemblies.tsv`. The workflow fails with an explicit message when none are usable or when clustering yields no QC-passing graphs. A failure at a later consensus stage is reported through Snakemake and its per-rule log.

### 6.4 Sample status and execution log

At the end of each execution, the wrapper reports the successful and failed or incomplete samples on the terminal and writes `sample_status.tsv` directly in the output directory. The table contains two columns, `sample` and `status` (`success` or `failed`). Snakemake checks that the final assembly and consensus FASTA are available and records completion with the intermediate working files. Previously completed assemblies count as successful when verified in the current run.

A timestamped `autocycler-smk_<run_id>.log` is always saved directly in the output directory. It includes the invoking user, host, operating system, Python version, working directory, command-line arguments, Snakemake commands and all captured standard output and standard error, sample status summary, execution times and exit code. Per-rule logs are also available under each sample's results directory. Dry runs are logged and preserve the execution status table.

Snakemake displays color in interactive terminals. Set `NO_COLOR=1` to disable Snakemake colors. Redirected Snakemake output and the saved log use plain text.

### 6.5 Input archive and software versions

Every wrapper invocation archives the ONT sample list with absolute read paths and the effective `config.yaml` together in `1_input_samples/<run_id>/`. When a CSV is supplied, the original is also archived as `samples_original.csv`. Direct FASTQ input generates the resolved sample list automatically. The workflow uses this archived configuration and resolved list. Each new invocation receives its own archive.

The folder `3_results_all_samples/version/<run_id>/` contains two tables. `software_versions.tsv` lists the workflow, Pixi, Snakemake and the main tools selected for the run, each once. When Snakemake installs the tools with Conda, it lists Conda instead of Pixi, and the column `environment` gives the name of the file in [`workflow/envs/`](workflow/envs). Steps that are switched off and assemblers that are not selected are left out. `installed_packages.tsv` is the full package inventory of the execution environments, including the Medaka environment when polishing is on or the environment is installed. Package versions and builds are taken from the installed environments. Each version folder describes the environment of that invocation, including dry runs and resumed executions. Earlier runs retain their own version reports.

## 7. Workflow diagrams

### 7.1 Rule dependencies

[![SnakeVision rule dependency graph showing individual assembler rules and the complete consensus path](docs/figures/snakevision.png)](docs/figures/snakevision.svg?raw=true)

*Rule-level view of the default workflow. Each named assembler rule represents two independent jobs for a sample at the default subset count. The cluster-to-trim connection represents the dynamic checkpoint callback. The separate read-input connection to `autocycler_combine` is used for read depth estimation.*

## 8. Repository layout

```text
autocycler-smk/
├── bin/                             # Commands: wrapper, Medaka for existing assemblies, database setup
├── config/                          # Settings, example sample sheet and configuration guide
├── docs/                            # Figures and license texts
├── profiles/default/                # Default Snakemake options
├── workflow/
│   ├── Snakefile
│   ├── rules/                       # One file per workflow stage
│   ├── scripts/                     # Python modules used by the rules and commands
│   ├── resources/                   # DCS reference sequence
│   ├── envs/                        # Conda environments
│   └── schemas/                     # Checks and describes the settings
├── .test/                           # Small simulated test case
├── .snakemake-workflow-catalog.yml  # Settings for the Snakemake workflow catalog
├── CHANGELOG.md                     # Changes in each version
├── pixi.toml                        # Pixi environments and commands
└── pixi.lock
```

## 9. References and attribution

- Wick RR et al. Autocycler: long-read consensus assembly for bacterial genomes. *Bioinformatics* (2025). [doi:10.1093/bioinformatics/btaf474](https://doi.org/10.1093/bioinformatics/btaf474).
- The assembly stages and weighting are adapted from Ryan Wick’s Autocycler workflow. [Autocycler documentation](https://github.com/rrwick/Autocycler/wiki) and [upstream assembly workflow](https://github.com/rrwick/Autocycler/tree/dabc1a9c5bfb2ab089863ee50124e90438916ed5/pipelines/Automated_Autocycler_Bash_script_by_Ryan_Wick).
- [Rasusa](https://github.com/mbhall88/rasusa), [Porechop_ABI](https://github.com/bonsai-team/Porechop_ABI) and [Filtlong](https://github.com/rrwick/Filtlong) for ONT read processing.
- [Medaka](https://github.com/nanoporetech/medaka) for consensus polishing.
- [nanobacta](https://gitlab.com/FLI_Bioinfo/nanobacta) for the DCS removal and coverage approach, with [minimap2](https://github.com/lh3/minimap2), [SAMtools](https://github.com/samtools/samtools) and [SeqKit](https://github.com/shenwei356/seqkit).
- [Snakemake](https://snakemake.readthedocs.io/) and [Pixi](https://pixi.sh/) for workflow scheduling and environment management.
- [SlitherFlow](https://github.com/mikemartinez99/slitherFlow) and [SnakeVision](https://github.com/OpenOmics/snakevision) for the workflow figures.

## 10. License

The autocycler-smk wrapper is licensed under the BSD 3-Clause License. See [LICENSE](LICENSE).

[Autocycler](https://github.com/rrwick/Autocycler) itself, by Ryan Wick, is licensed under the GNU General Public License, version 3 (GPL-3.0). The wrapper installs and runs it as a separate program, and its license is unchanged.

The [assembly rules](workflow/rules/10_assembly_autocycler.smk) and their [settings and input functions](workflow/rules/10_assembly_common.smk) are exceptions to the BSD license. They are adapted from Ryan Wick's GPL-3.0 Autocycler script and remain under [GPL-3.0](docs/LICENSES/GPL-3.0.txt). The other tools used by the workflow keep their own licenses.
