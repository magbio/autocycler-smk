import csv
import json
import os
import re
import shlex
import subprocess
import sys
from pathlib import Path

import yaml
from openpyxl import Workbook
from openpyxl.styles import Font


# Packages that provide each assembler.
ASSEMBLER_PACKAGES = {
    "plassembler": ("plassembler",),
    "raven": ("raven-assembler",),
    "myloasm": ("myloasm",),
    "miniasm": ("miniasm", "minipolish"),
    "flye": ("flye",),
    "metamdbg": ("metamdbg",),
}


# Fewer complete draft assemblies than this give a warning.
MIN_COMPLETE_DRAFTS = 3


# Tables in the folder of each sample that are joined in the Excel file.
SAMPLE_TABLES = {
    "draft_assemblies": "2_autocycler_assembly_ont/draft_assemblies.tsv",
    "coverage_per_contig": "4_contig_filter/coverage_per_contig.tsv",
    "read_statistics": "1_quality_ont_reads/read_statistics.tsv",
}


# Columns that stay text in the Excel file. As numbers, sample 001 would become 1, and version 1.20 would become 1.2.
TEXT_COLUMNS = {"sample", "contig", "software", "version", "build"}


def write_tsv(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field) if row.get(field) is not None else "NA"
                             for field in fields})


def read_metrics(path, emit):
    try:
        with path.open() as handle:
            metrics = yaml.safe_load(handle)
        if not isinstance(metrics, dict):
            raise ValueError("expected a YAML mapping")
        return metrics
    except (OSError, ValueError, yaml.YAMLError) as error:
        emit(f"Assembly metadata unavailable in {path}: {error}")
        return {}


def draft_statistics(path, emit):
    try:
        with path.open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if not {"assembler", "subset", "exit_code"} <= set(reader.fieldnames or ()):
                raise ValueError("missing assembly attempt columns")
            attempts = list(reader)
        failed = [f"{row['assembler']}:{row['subset']}" for row in attempts if int(row['exit_code']) != 0]
        return {
            "draft_assemblies_attempted": len(attempts),
            "draft_assemblies_successful": len(attempts) - len(failed),
            "draft_assemblies_failed": len(failed),
            "failed_assembly_attempts": ",".join(failed) or "none",
        }
    except (OSError, KeyError, ValueError) as error:
        emit(f"Assembly attempt metadata unavailable in {path}: {error}")
        return {}


def count_contigs(path, emit):
    try:
        with path.open() as handle:
            return sum(line.startswith(">") for line in handle)
    except OSError as error:
        emit(f"Removed contigs unavailable in {path}: {error}")
        return None


def read_table(path, emit):
    try:
        with path.open(newline="") as handle:
            return list(csv.DictReader(handle, delimiter="\t"))
    except OSError as error:
        emit(f"Table unavailable in {path}: {error}")
        return None


def read_genome_size(path, emit):
    try:
        return int(path.read_text().strip())
    except (OSError, ValueError) as error:
        emit(f"Genome size unavailable in {path}: {error}")
        return None


def read_contigs(fasta):
    """Return {contig: (length, circular)} for a FASTA with Autocycler headers."""
    contigs = {}
    with fasta.open() as handle:
        for line in handle:
            if line.startswith(">"):
                name, *details = line[1:].split()
                contigs[name] = [0, "circular=true" in details]
            else:
                contigs[name][0] += len(line.strip())
    return contigs


def draft_selection(path, emit):
    """Count the complete draft assemblies and those used for the consensus, and list the assemblers."""
    drafts = read_table(path, emit)
    if drafts is None:
        return {}
    # The value is NA for Plassembler drafts, which contain only plasmids.
    used = [draft["draft"] for draft in drafts if draft["used"] == "yes" and draft["complete"] != "NA"]
    return {"draft_assemblies_complete": sum(draft["complete"] == "yes" for draft in drafts),
            "draft_assemblies_used": sum(draft["used"] == "yes" for draft in drafts),
            "assemblers_used": {draft.rsplit("_", 1)[0] for draft in used}}


def list_complete_drafts(outdir, temp_dir, sample):
    """Return a hint to the complete draft assemblies of a sample without a complete consensus."""
    table = outdir / "2_results_per_sample" / sample / "2_autocycler_assembly_ont" / "draft_assemblies.tsv"
    if not table.is_file():
        return []
    with table.open(newline="") as handle:
        drafts = [draft["draft"] for draft in csv.DictReader(handle, delimiter="\t") if draft["complete"] == "yes"]
    folder = temp_dir / sample / "assemblies"
    drafts = [draft for draft in drafts if (folder / f"{draft}.fasta").is_file()]
    if not drafts:
        return []
    if folder.is_relative_to(outdir):
        folder = folder.relative_to(outdir)
    return [f"complete drafts in {folder}: {', '.join(drafts)}"]


def medaka_statistics(path, contigs, emit):
    """Summarize Medaka's changes to the contigs of the final assembly."""
    regions = read_table(path, emit)
    if regions is None:
        return {}
    regions = [region for region in regions if region["contig"] in contigs]
    counts = {kind: sum(int(region[kind]) for region in regions)
              for kind in ("substitutions", "insertions", "deletions")}
    return {
        **counts,
        "medaka_changes": sum(counts.values()),
        "medaka_largest_indel_bp": max((int(region["largest_indel_bp"]) for region in regions), default=0),
        "medaka_warning_regions": sum(region["warning"] == "yes" for region in regions),
        "medaka_regions": regions,
    }


def report_medaka_changes(results_dir, rows, emit):
    """Write the corrections of Medaka in all samples: one row per sample, and one row per changed region."""
    summary = results_dir / "medaka_summary.tsv"
    write_tsv(summary, (
        "sample", "substitutions", "insertions", "deletions", "largest_indel_bp", "changed_regions", "warning_regions",
    ), [{
        **row,
        "largest_indel_bp": row.get("medaka_largest_indel_bp"),
        "changed_regions": len(row["medaka_regions"]) if "medaka_regions" in row else None,
        "warning_regions": row.get("medaka_warning_regions"),
    } for row in rows])
    write_tsv(results_dir / "medaka_changes.tsv", (
        "sample", "contig", "start", "end", "substitutions", "insertions", "deletions", "largest_indel_bp",
        "replaced_bp", "warning",
    ), [{"sample": row["sample"], **region} for row in rows for region in row.get("medaka_regions", ())])
    emit(f"Medaka summary: {summary}")


def check_quality(row, chromosome_pieces, quality_check):
    """Return the status of a sample and the reasons for it."""
    warnings = []
    incomplete = False
    min_percent = quality_check["min_chromosome_percent"]
    count = quality_check["chromosomes"]
    if min_percent and row["chromosome_pct"] is not None:
        incomplete = row["chromosome_pct"] < min_percent
        if incomplete:
            contigs = "longest contig is" if count == 1 else f"{count} longest contigs together are"
            warnings.append(f"{contigs} only {row['chromosome_pct']}% of the genome size")
    if int(row["contigs"]) < count:
        warnings.append(f"fewer contigs than chromosomes: {row['contigs']} of {count}")
    complete_drafts = row.get("draft_assemblies_complete")
    if min_percent and complete_drafts is not None and complete_drafts < MIN_COMPLETE_DRAFTS:
        warnings.append(f"low support, complete drafts: {complete_drafts}")
    if len(row.get("assemblers_used", ())) == 1:
        warnings.append(f"all drafts are from one assembler ({', '.join(row['assemblers_used'])})")
    if chromosome_pieces and chromosome_pieces > 1:
        warnings.append(f"{'longest sequence' if count == 1 else 'chromosome'} not fully resolved "
                        f"({chromosome_pieces} pieces)")
    if not incomplete and row["chromosome_circular"] == "no":
        warnings.append("longest contig is not circular" if count == 1 else
                        f"not all of the {count} longest contigs are circular")
    if row["read_n50_bp"] is not None and row["read_n50_bp"] < quality_check["min_read_n50"]:
        warnings.append(f"short reads (N50 {row['read_n50_bp']} bp)")
    if row.get("medaka_warning_regions"):
        warnings.append(f"large or clustered Medaka changes in {row['medaka_warning_regions']} region(s), "
                        "see medaka_changes.tsv")
    return "INCOMPLETE" if incomplete else "WARNING" if warnings else "OK", warnings


def report_quality(path, rows, emit):
    """Write the short quality table and list the samples that need attention."""
    write_tsv(path, (
        "sample", "status", "warnings", "genome_size_bp", "assembly_bp", "contigs", "chromosome_pct",
        "chromosome_circular", "circular_contigs", "mean_coverage_x", "read_n50_bp", "drafts_used", "medaka_warning",
    ), rows)
    counts = {status: sum(row["status"] == status for row in rows)
              for status in ("OK", "WARNING", "INCOMPLETE", "FAILED")}
    emit("\nAssembly quality: " + ", ".join(f"{count} {status}" for status, count in counts.items() if count))
    for row in rows:
        if row["status"] != "OK":
            emit(f"  {row['status']} {row['sample']}: {row['warnings']}")
    emit(f"Quality summary: {path}")


def read_mean_coverage(path, emit):
    try:
        with path.open(newline="") as handle:
            return next(csv.DictReader(handle, delimiter="\t"))["mean_coverage"]
    except (OSError, KeyError, StopIteration) as error:
        emit(f"Mean coverage unavailable in {path}: {error}")
        return None


def summarize_assemblies(outdir, temp_dir, assemblies, failed, threads, config, emit, log):
    """Summarize the final FASTAs with the metrics of the preceding steps, and check their quality."""
    results_dir = outdir / "3_results_all_samples"
    polishing = config["polishing"]["tool"]
    dcs_removal = config["dcs_removal"]["tool"]
    min_contig_length = config["contig_filter"]["min_length"]
    chromosome_count = config["quality_check"]["chromosomes"]
    stats = {}
    if assemblies:
        command = ["seqkit", "stats", "--all", "--tabular", "--threads", str(threads),
                   *map(str, assemblies.values())]
        # The command lists every sample, so it goes to the log file and not to the terminal.
        print(shlex.join(command), file=log, flush=True)
        result = subprocess.run(command, capture_output=True, text=True, check=True)
        if result.stderr.strip():
            emit(result.stderr.rstrip())
        stats = {Path(row["file"]).resolve(): row
                 for row in csv.DictReader(result.stdout.splitlines(), delimiter="\t")}

    assembly_rows = []
    quality_rows = []
    for sample, fasta in assemblies.items():
        stat = stats[fasta.resolve()]
        results_per_sample = outdir / "2_results_per_sample" / sample
        sample_dir = results_per_sample / "2_autocycler_assembly_ont"
        contig_filter = results_per_sample / "4_contig_filter"
        consensus = read_metrics(sample_dir / "autocycler_assembly.yaml", emit)
        clustering = read_metrics(sample_dir / "clustering.yaml", emit)
        row = {
            "sample": sample,
            "polishing": polishing,
            "assembly_bp": stat["sum_len"],
            "contigs": stat["num_seqs"],
            "n50_bp": stat["N50"],
            "l50": stat["N50_num"],
            "largest_contig_bp": stat["max_len"],
            "gc_pct": stat["GC(%)"],
            "n_bases": stat["sum_n"],
            "consensus_unitigs": consensus.get("consensus_assembly_unitigs"),
            "fully_resolved": consensus.get("consensus_assembly_fully_resolved"),
            "qc_pass_clusters": clustering.get("pass_cluster_count"),
            "qc_fail_clusters": clustering.get("fail_cluster_count"),
            "overall_clustering_score": clustering.get("overall_clustering_score"),
            "mean_coverage_x": read_mean_coverage(contig_filter / "coverage_sample.tsv", emit),
            "dcs_contigs_removed": None if dcs_removal == "off" else count_contigs(
                contig_filter / "dcs_contigs.fasta", emit),
            "short_contigs_removed": None if min_contig_length == 0 else count_contigs(
                contig_filter / "short_contigs.fasta", emit),
            "low_coverage_contigs_removed": count_contigs(contig_filter / "low_coverage_contigs.fasta", emit),
            "assembly": fasta,
            **draft_statistics(sample_dir / "joblog.tsv", emit),
            **draft_selection(sample_dir / "draft_assemblies.tsv", emit),
        }
        contigs = read_contigs(fasta)
        genome_size = read_genome_size(temp_dir / sample / "genome_size.txt", emit)
        chromosomes = sorted(contigs.values(), key=lambda contig: contig[0], reverse=True)[:chromosome_count]
        chromosome_bp = sum(length for length, _ in chromosomes)
        reads = read_table(results_per_sample / "1_quality_ont_reads" / "read_statistics.tsv", emit)
        row.update(
            genome_size_bp=genome_size,
            chromosome_pct=round(100 * chromosome_bp / genome_size, 1) if genome_size else None,
            chromosome_circular="yes" if all(circular for _, circular in chromosomes) else "no",
            circular_contigs=f"{sum(circular for _, circular in contigs.values())} of {len(contigs)}",
            read_n50_bp=int(reads[0]["N50"]) if reads else None,
        )
        if polishing != "off":
            row.update(medaka_statistics(results_per_sample / "3_medaka_polishing" / "medaka_changes.tsv",
                                         contigs, emit))
        chromosome_pieces = None
        clusters = consensus.get("consensus_assembly_clusters")
        if isinstance(clusters, list) and all(isinstance(cluster, dict) for cluster in clusters):
            circular = sum(cluster.get("topology") == "circular" for cluster in clusters)
            linear = sum(cluster.get("topology") == "linear" for cluster in clusters)
            row.update(clusters=len(clusters), circular_clusters=circular, linear_clusters=linear,
                       other_clusters=len(clusters) - circular - linear)
            if clusters:
                longest = sorted(clusters, key=lambda cluster: cluster.get("length") or 0, reverse=True)
                chromosome_pieces = max(cluster.get("unitigs") or 0 for cluster in longest[:chromosome_count])
            depth_and_length = [(cluster.get("read_depth"), cluster.get("length")) for cluster in clusters]
            if depth_and_length and all(isinstance(depth, (int, float)) and isinstance(length, (int, float))
                                        and length > 0 for depth, length in depth_and_length):
                row["mean_read_depth_x"] = round(sum(depth * length for depth, length in depth_and_length)
                                                 / sum(length for _, length in depth_and_length), 3)
        assembly_rows.append(row)
        status, warnings = check_quality(row, chromosome_pieces, config["quality_check"])
        if status == "INCOMPLETE":
            warnings += list_complete_drafts(outdir, temp_dir, sample)
        medaka_regions = row.get("medaka_warning_regions")
        quality_rows.append({
            **row, "status": status, "warnings": "; ".join(warnings) or "none",
            "drafts_used": (f"{row['draft_assemblies_used']} of {row['draft_assemblies_attempted']}"
                            if {"draft_assemblies_used", "draft_assemblies_attempted"} <= set(row) else None),
            "medaka_warning": None if medaka_regions is None else "yes" if medaka_regions else "no",
        })
    for sample in failed:
        warnings = ["no final assembly, see the run log"]
        if config["quality_check"]["min_chromosome_percent"]:
            warnings += list_complete_drafts(outdir, temp_dir, sample)
        quality_rows.append({"sample": sample, "status": "FAILED", "warnings": "; ".join(warnings)})

    summary = results_dir / "assembly_summary.tsv"
    write_tsv(summary, (
        "sample", "polishing", "assembly_bp", "contigs", "n50_bp", "l50", "largest_contig_bp", "gc_pct", "n_bases",
        "consensus_unitigs", "fully_resolved", "clusters", "circular_clusters", "linear_clusters", "other_clusters",
        "mean_read_depth_x", "mean_coverage_x", "qc_pass_clusters", "qc_fail_clusters", "overall_clustering_score",
        "draft_assemblies_attempted", "draft_assemblies_successful", "draft_assemblies_failed",
        "failed_assembly_attempts", "dcs_contigs_removed", "short_contigs_removed",
        "low_coverage_contigs_removed", "genome_size_bp", "chromosome_pct", "chromosome_circular",
        "circular_contigs", "read_n50_bp", "draft_assemblies_complete", "draft_assemblies_used",
        "medaka_changes", "medaka_largest_indel_bp", "medaka_warning_regions", "assembly",
    ), assembly_rows)
    report_quality(results_dir / "quality_summary.tsv", quality_rows, emit)
    emit(f"Assembly summary: {summary}")
    if polishing != "off":
        report_medaka_changes(results_dir, assembly_rows, emit)


def list_main_software(config, estimate_genome_size):
    """List the main tools of a run as (environment, package), each once and in workflow order."""
    read_qc = config["read_qc"]
    assemblers = config["autocycler"]["selected_assemblers"]
    software = [("default", "snakemake-minimal")]
    if read_qc["downsampling"] != "off" or estimate_genome_size:
        software.append(("default", "rasusa"))
    if read_qc["filtering"] != "off":
        software.append(("default", "filtlong"))
    if read_qc["trimming"] != "off":
        software.append(("porechop", "porechop_abi"))
    software.append(("default", "seqkit"))
    software.append(("default", "autocycler"))
    if estimate_genome_size:
        software.append(("default", "raven-assembler"))
    software += [("default", package) for assembler in assemblers for package in ASSEMBLER_PACKAGES[assembler]]
    if config["polishing"]["tool"] != "off":
        software.append(("medaka", "medaka"))
    software += [("default", "minimap2"), ("default", "samtools")]
    return list(dict.fromkeys(software))


def find_environments(outdir, medaka_selected):
    """Return the folders of the software environments, and whether Snakemake created them with Conda."""
    prefix = Path(sys.prefix)
    # With Pixi, the tools are in the same environment as Snakemake.
    if any((prefix / "conda-meta").glob("autocycler-[0-9]*.json")):
        environments = {"default": prefix, "porechop": prefix.parent / "porechop"}
        medaka_prefix = prefix.parent / "medaka"
        if medaka_selected or (medaka_prefix / "conda-meta").is_dir():
            environments["medaka"] = medaka_prefix
        return environments, False
    # Next to each Conda environment, Snakemake keeps a copy of the file that describes it.
    environments = {"default": prefix}
    conda_prefix = Path(os.environ.get("SNAKEMAKE_CONDA_PREFIX") or outdir / ".snakemake" / "conda").expanduser()
    copies = {copy.read_bytes(): copy.with_suffix("") for copy in conda_prefix.glob("*.yaml")}
    for definition in sorted((Path(__file__).resolve().parents[1] / "envs").glob("*.yaml")):
        if definition.read_bytes() in copies:
            environments[definition.stem] = copies[definition.read_bytes()]
    return environments, True


def save_versions(directory, outdir, manifest, emit, software, medaka_selected=False):
    """Record the versions of the main tools, and of all packages in the execution environments."""
    directory.mkdir(parents=True, exist_ok=True)
    version_fields = ("environment", "software", "version", "build")
    environments, with_conda = find_environments(outdir, medaka_selected)
    tools = [{"environment": "workflow", "software": "autocycler-smk",
              "version": manifest["workspace"]["version"]}]
    installer = "conda" if with_conda else "pixi"
    try:
        result = subprocess.run([installer, "--version"], capture_output=True, text=True, check=True, timeout=30)
        tools.append({"environment": "host", "software": installer,
                      "version": result.stdout.strip().removeprefix(f"{installer} ")})
    except (OSError, subprocess.SubprocessError) as error:
        emit(f"Could not determine the version of {installer}: {error}")
        tools.append({"environment": "host", "software": installer})

    packages = []
    for environment, environment_prefix in environments.items():
        for metadata in sorted((environment_prefix / "conda-meta").glob("*.json")):
            try:
                package = json.loads(metadata.read_text())
                packages.append({"environment": environment, "software": package["name"],
                                 "version": package["version"], "build": package.get("build")})
            except (OSError, ValueError, KeyError) as error:
                emit(f"Could not read package metadata {metadata}: {error}")

    installed = {(row["environment"], row["software"]): row for row in packages}
    missing = []
    for environment, name in software:
        # With Conda, the tools of the default environment of Pixi are in two environments.
        places = ("read_qc", "autocycler", "default") if with_conda and environment == "default" else (environment,)
        row = next((installed[place, name] for place in places if (place, name) in installed), None)
        if row is None:
            missing.append(name)
        tools.append(row or {"environment": environment, "software": name})
    if missing:
        emit(f"No installed version found for: {', '.join(missing)}")
    write_tsv(directory / "software_versions.tsv", version_fields, tools)
    write_tsv(directory / "installed_packages.tsv", version_fields, packages)
    emit(f"Software versions: {directory / 'software_versions.tsv'}")


def excel_value(field, value):
    """Return numbers as numbers, so that Excel can sort them, and everything else as text."""
    if field not in TEXT_COLUMNS and re.fullmatch(r"-?[0-9]+(\.[0-9]+)?", value):
        return float(value) if "." in value else int(value)
    return value


def add_sheet(workbook, name, files, emit):
    """Add one table as a sheet. `files` maps each sample to its table, or None to a table of all samples."""
    sheet = workbook.create_sheet(name)
    widths = []
    for sample, path in files.items():
        if not path.is_file():
            emit(f"Table unavailable for the Excel file: {path}")
            continue
        with path.open(newline="", encoding="utf-8") as handle:
            fields, *rows = csv.reader(handle, delimiter="\t")
        if "sample" not in fields and sample is not None:
            fields, rows = ["sample", *fields], [[sample, *row] for row in rows]
        if not widths:
            sheet.append(fields)
            widths = [len(field) for field in fields]
        for row in rows:
            sheet.append([excel_value(field, value) for field, value in zip(fields, row)])
            widths = [max(width, len(value)) for width, value in zip(widths, row)]
    if not widths:
        workbook.remove(sheet)
        return
    for cell, width in zip(sheet[1], widths):
        cell.font = Font(bold=True)
        sheet.column_dimensions[cell.column_letter].width = min(width, 50) + 2
    sheet.freeze_panes = "B2"


def save_excel(path, outdir, samples, version_dir, medaka_selected, emit):
    """Write all tables of a run to one Excel file, with one sheet per table."""
    results_dir = outdir / "3_results_all_samples"
    summaries = ["quality_summary", "assembly_summary"]
    if medaka_selected:
        summaries += ["medaka_summary", "medaka_changes"]
    workbook = Workbook()
    workbook.remove(workbook.active)
    for name in summaries:
        add_sheet(workbook, name, {None: results_dir / f"{name}.tsv"}, emit)
    for name, table in SAMPLE_TABLES.items():
        add_sheet(workbook, name, {sample: outdir / "2_results_per_sample" / sample / table for sample in samples},
                  emit)
    for name in ("software_versions", "installed_packages"):
        add_sheet(workbook, name, {None: version_dir / f"{name}.tsv"}, emit)
    workbook.save(path)
    emit(f"All tables in one Excel file: {path}")
