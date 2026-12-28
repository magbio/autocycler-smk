# Changelog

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
