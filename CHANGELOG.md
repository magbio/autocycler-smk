# Changelog

## 0.5.1 (2027-01-01)

This version adds one Excel file with all tables and a summary of the Medaka corrections. The assemblies are the same as with 0.5.0.

### Added

- `medaka_summary.tsv` counts the corrections of Medaka in each sample, and `medaka_changes.tsv` lists the changed regions of all samples. Both are in `3_results_all_samples/`.
- `autocycler-smk_summary.xlsx` in `3_results_all_samples/` contains the tables of all samples in one Excel file, one sheet per table. It needs the new package `openpyxl`.

### Fixed

- `software_versions.tsv` and `installed_packages.tsv` now also contain the tools that Snakemake installs with Conda. Before, their versions were `NA`.

## 0.5.0 (2026-12-29)

This version supports species with two large chromosomes, and gives clearer messages about doubtful samples. With the default settings, the draft filter selects the same drafts as in 0.4.0.

### Added

- Option `--chromosomes` for species with several large chromosomes, such as *Vibrio*. With 2, the draft filter and the quality check use the two longest contigs together, and both must be circular.
- A warning when all drafts used for the consensus are from one assembler.
- For samples that are `INCOMPLETE` or `FAILED`, the quality summary lists the complete drafts and their folder.
- Settings are checked before the run starts. The message shows the line in the settings file and how to correct it.

### Changed

- The draft filter is now the script `workflow/scripts/filter_drafts.py`, which also runs without the workflow.
- The default of `quality_check.min_chromosome_percent` is `null`. It uses 80% for one chromosome, as before, and 90% for two or more.
- The column `longest_contig_pct` of `quality_summary.tsv`, `assembly_summary.tsv` and `draft_assemblies.tsv` is now called `chromosome_pct`.
- Plassembler can no longer be the only assembler, because it assembles only plasmids.
- The command-line help (`-h`) is shorter and follows the order of the workflow.
- An unknown or repeated name in a settings file now stops the run. Before, such settings were ignored without a message.

Continuing a 0.4.0 results folder keeps the reads and draft assemblies, and repeats the draft selection and all later steps.

## 0.4.0 (2026-12-28)

This version changes how reads are selected, filters the draft assemblies before the consensus, and adds a quality summary.

### Added

- Fragmented draft assemblies are left out before the consensus. The longest contig of a draft must reach 80% of the genome size. The new table `draft_assemblies.tsv` shows which drafts were used. Use `quality_check.draft_filter: "off"` to use all drafts.
- The short table `quality_summary.tsv` marks each sample as `OK`, `WARNING`, `INCOMPLETE` or `FAILED` and gives the reasons. It includes the length of the longest contig in % of the genome size, the circularity of the chromosome, the read N50 and the drafts used. Samples that need attention are also listed in the terminal.
- A sample is marked `INCOMPLETE` when the longest contig of the final assembly is below 80% of the genome size. Change the limit for drafts and final assemblies with `--min-chromosome-percent`.
- The changes made by Medaka are listed in `medaka_changes.tsv`. Insertions and deletions of 50 bp or more, and 10 or more changes close together, give a warning. The polished assembly is still used.
- New columns in `assembly_summary.tsv`: `genome_size_bp`, `longest_contig_pct`, `chromosome_circular`, `circular_contigs`, `read_n50_bp`, `draft_assemblies_complete`, `draft_assemblies_used`, `medaka_changes`, `medaka_largest_indel_bp` and `medaka_warning_regions`.
- Options `--target-depth` and `--min-chromosome-percent`.

### Changed

- Filtlong keeps the best reads up to 100× depth and favours long reads, which are needed to assemble across repeats such as rRNA operons. **This can remove the reads of small plasmids.** The README lists the settings for samples in which small plasmids matter.
- Filtlong runs before Porechop_ABI, so that only the selected reads have to be trimmed.
- Rasusa is off by default. Switch it on with `--downsampling on` or `--max-depth`.
- The genome size is estimated before the reads are filtered, from a random sample of the raw reads. The assumed genome size of 5 Mb (`read_qc.assumed_genome_size`) is no longer needed.
- The minimum depth of the read subsets is 75× (previously 25×), so that each subset keeps most of the long reads. The value is lowered automatically for samples with less than 100×.
- The SeqKit step that makes read names unique is part of the Porechop_ABI rule. It is skipped when trimming is off.
- The final FASTA keeps the depth and circularity from Autocycler in its headers after polishing with Medaka.

Continuing an existing results folder with this version repeats the read preparation and all later steps. Use a new output folder to keep the earlier results.

## 0.3.0 (2026-12-28)

### Added

- Contigs of the ONT control strand DCS, a 3.6 kb fragment of phage lambda, are removed from the final assembly. The removed contigs are saved for each sample and counted in the new column `dcs_contigs_removed` of `assembly_summary.tsv`. Use `--dcs-removal off` or `dcs_removal.tool: "off"` to keep them.
- Contigs shorter than 1,000 bp are removed from the final assembly. The removed contigs are saved for each sample and counted in the new column `short_contigs_removed`. Change the length with `--min-contig-length` or `contig_filter.min_length`, and use 0 to keep all contigs.
- The preprocessed reads are mapped to the assembly to calculate the mean coverage of each contig and sample. The sample value is in the new column `mean_coverage_x`.
- Contigs with a mean read coverage below 10× are removed from the final assembly, saved for each sample and counted in the new column `low_coverage_contigs_removed`. Change the limit with `--min-contig-coverage` or `contig_filter.min_coverage`, and use 0 to keep all contigs.
- The results of all contig filters are in one folder for each sample, `4_contig_filter/`.

### Changed

- Filtlong keeps reads from 1,000 bp (previously 500 bp). Continuing an existing results folder with the new default repeats the filtering and all later steps. To avoid this, set `read_qc.filtlong.min_length: 500`.
- The `seqkit stats` command of the assembly summary is written only to the run log, so that the list of successful and failed samples stays visible in the terminal.
- `software_versions.tsv` lists only the main tools selected for the run, each once. All installed packages remain in `installed_packages.tsv`.

## 0.2.0 (2026-12-25)

### Added

- Rasusa randomly downsamples samples above 300× read depth, so that trimming, filtering and polishing process less data. The step is optional: change the depth with `--max-depth`, or keep all reads with `--downsampling off`.
- Settings `read_qc.downsampling`, `read_qc.max_depth`, `read_qc.assumed_genome_size` and `read_qc.filtlong.length_weight`.
- The workflow also runs with plain Snakemake and Conda (`--sdm conda`). Pixi remains the default.
- Settings with invalid values are reported before a run starts.
- A small simulated test case in `.test/`, a default Snakemake profile, a configuration guide and settings for the Snakemake workflow catalog.

### Changed

- Medaka polishing is on by default. Use `--medaka_polishing off` to export the Autocycler consensus, as in 0.1.0.
- Filtlong keeps reads from 500 bp (previously 1,000 bp) and ranks them by quality only, so that reads from small plasmids are retained.
- Each assembler uses a quarter of the available cores, and at least 4 (previously always 4).
- The repository follows the standard Snakemake layout. The settings moved from `config.yaml` to `config/config.yaml`, the example sample sheet to `config/samples.csv`, and the command scripts from `workflow/` to `bin/`.
- Without `--outdir` or your own settings file, results are written to `results/` instead of the repository folder.
- The workflow is licensed under BSD-3-Clause. The assembly rules adapted from Autocycler remain under GPL-3.0.

### Upgrading from 0.1.0

- Run `pixi install --locked`, and `pixi install --locked -e medaka` for the polishing step.
- Continuing a 0.1.0 results folder with this version repeats all steps. Use 0.1.0 to finish runs that are in progress.
- Move changes you made in `config.yaml` to `config/config.yaml`, or keep them in a separate file and pass it with `--configfile`.

## 0.1.0 (2026-12-24)

First version: ONT-only bacterial genome assembly with six assemblers, an Autocycler consensus, and optional adapter trimming, read filtering and Medaka polishing.
