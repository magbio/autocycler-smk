import csv
import json
import shlex
import subprocess
import sys
from pathlib import Path

import yaml


# Packages that provide each assembler.
ASSEMBLER_PACKAGES = {
    "plassembler": ("plassembler",),
    "raven": ("raven-assembler",),
    "myloasm": ("myloasm",),
    "miniasm": ("miniasm", "minipolish"),
    "flye": ("flye",),
    "metamdbg": ("metamdbg",),
}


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


def read_mean_coverage(path, emit):
    try:
        with path.open(newline="") as handle:
            return next(csv.DictReader(handle, delimiter="\t"))["mean_coverage"]
    except (OSError, KeyError, StopIteration) as error:
        emit(f"Mean coverage unavailable in {path}: {error}")
        return None


def summarize_assemblies(outdir, assemblies, threads, emit, log, polishing="off", dcs_removal="off",
                         min_contig_length=0):
    """Summarize final FASTAs and the corresponding Autocycler metrics."""
    results_dir = outdir / "3_results_all_samples"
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
        }
        clusters = consensus.get("consensus_assembly_clusters")
        if isinstance(clusters, list) and all(isinstance(cluster, dict) for cluster in clusters):
            circular = sum(cluster.get("topology") == "circular" for cluster in clusters)
            linear = sum(cluster.get("topology") == "linear" for cluster in clusters)
            row.update(clusters=len(clusters), circular_clusters=circular, linear_clusters=linear,
                       other_clusters=len(clusters) - circular - linear)
            depth_and_length = [(cluster.get("read_depth"), cluster.get("length")) for cluster in clusters]
            if depth_and_length and all(isinstance(depth, (int, float)) and isinstance(length, (int, float))
                                        and length > 0 for depth, length in depth_and_length):
                row["mean_read_depth_x"] = round(sum(depth * length for depth, length in depth_and_length)
                                                 / sum(length for _, length in depth_and_length), 3)
        assembly_rows.append(row)

    summary = results_dir / "assembly_summary.tsv"
    write_tsv(summary, (
        "sample", "polishing", "assembly_bp", "contigs", "n50_bp", "l50", "largest_contig_bp", "gc_pct", "n_bases",
        "consensus_unitigs", "fully_resolved", "clusters", "circular_clusters", "linear_clusters", "other_clusters",
        "mean_read_depth_x", "mean_coverage_x", "qc_pass_clusters", "qc_fail_clusters", "overall_clustering_score",
        "draft_assemblies_attempted", "draft_assemblies_successful", "draft_assemblies_failed",
        "failed_assembly_attempts", "dcs_contigs_removed", "short_contigs_removed",
        "low_coverage_contigs_removed", "assembly",
    ), assembly_rows)
    emit(f"Assembly summary: {summary}")


def list_main_software(config, estimate_genome_size):
    """List the main tools of a run as (environment, package), each once and in workflow order."""
    read_qc = config["read_qc"]
    assemblers = config["autocycler"]["selected_assemblers"]
    software = [("default", "snakemake-minimal")]
    if read_qc["downsampling"] != "off":
        software.append(("default", "rasusa"))
    if read_qc["trimming"] != "off":
        software.append(("porechop", "porechop_abi"))
    software.append(("default", "seqkit"))
    if read_qc["filtering"] != "off":
        software.append(("default", "filtlong"))
    software.append(("default", "autocycler"))
    if estimate_genome_size:
        software.append(("default", "raven-assembler"))
    software += [("default", package) for assembler in assemblers for package in ASSEMBLER_PACKAGES[assembler]]
    if config["polishing"]["tool"] != "off":
        software.append(("medaka", "medaka"))
    software += [("default", "minimap2"), ("default", "samtools")]
    return list(dict.fromkeys(software))


def save_versions(directory, manifest, emit, software, medaka_selected=False):
    """Record the versions of the main tools, and of all packages in the execution environments."""
    directory.mkdir(parents=True, exist_ok=True)
    version_fields = ("environment", "software", "version", "build")
    tools = [{"environment": "workflow", "software": "autocycler-smk",
              "version": manifest["workspace"]["version"]}]
    try:
        pixi = subprocess.run(["pixi", "--version"], capture_output=True, text=True, check=True, timeout=10)
        tools.append({"environment": "host", "software": "pixi", "version": pixi.stdout.strip().removeprefix("pixi ")})
    except (OSError, subprocess.SubprocessError) as error:
        emit(f"Could not determine Pixi version: {error}")
        tools.append({"environment": "host", "software": "pixi"})

    prefix = Path(sys.prefix)
    environments = {"default": prefix, "porechop": prefix.parent / "porechop"}
    medaka_prefix = prefix.parent / "medaka"
    if medaka_selected or (medaka_prefix / "conda-meta").is_dir():
        environments["medaka"] = medaka_prefix
    packages = []
    for environment, environment_prefix in environments.items():
        observed = False
        for metadata in sorted((environment_prefix / "conda-meta").glob("*.json")):
            try:
                package = json.loads(metadata.read_text())
                name = package["name"]
                row = {"environment": environment, "software": name, "version": package["version"],
                       "build": package.get("build")}
            except (OSError, ValueError, KeyError) as error:
                emit(f"Could not read package metadata {metadata}: {error}")
                continue
            observed = True
            packages.append(row)
        if not observed:
            emit(f"Installed package metadata unavailable for environment {environment}: {environment_prefix}")

    installed = {(row["environment"], row["software"]): row for row in packages}
    tools += [installed.get(tool, {"environment": tool[0], "software": tool[1]}) for tool in software]
    write_tsv(directory / "software_versions.tsv", version_fields, tools)
    write_tsv(directory / "installed_packages.tsv", version_fields, packages)
    emit(f"Software versions: {directory / 'software_versions.tsv'}")
