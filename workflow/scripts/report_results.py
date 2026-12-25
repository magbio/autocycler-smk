import csv
import json
import shlex
import subprocess
import sys
from pathlib import Path

import yaml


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


def count_removed_dcs(path, emit):
    try:
        return len(path.read_text().split())
    except OSError as error:
        emit(f"DCS removal metadata unavailable in {path}: {error}")
        return None


def summarize_assemblies(outdir, assemblies, threads, emit, polishing="off", dcs_removal="off"):
    """Summarize final FASTAs and the corresponding Autocycler metrics."""
    results_dir = outdir / "3_results_all_samples"
    stats = {}
    if assemblies:
        command = ["seqkit", "stats", "--all", "--tabular", "--threads", str(threads),
                   *map(str, assemblies.values())]
        emit(shlex.join(command))
        result = subprocess.run(command, capture_output=True, text=True, check=True)
        if result.stderr.strip():
            emit(result.stderr.rstrip())
        stats = {Path(row["file"]).resolve(): row
                 for row in csv.DictReader(result.stdout.splitlines(), delimiter="\t")}

    assembly_rows = []
    for sample, fasta in assemblies.items():
        stat = stats[fasta.resolve()]
        sample_dir = outdir / "2_results_per_sample" / sample / "2_autocycler_assembly_ont"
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
            "dcs_contigs_removed": None if dcs_removal == "off" else count_removed_dcs(
                outdir / "2_results_per_sample" / sample / "4_dcs_removal" / "dcs_contigs.txt", emit),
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
        "mean_read_depth_x", "qc_pass_clusters", "qc_fail_clusters", "overall_clustering_score",
        "draft_assemblies_attempted", "draft_assemblies_successful", "draft_assemblies_failed",
        "failed_assembly_attempts", "dcs_contigs_removed", "assembly",
    ), assembly_rows)
    emit(f"Assembly summary: {summary}")


def save_versions(directory, manifest, emit, medaka_selected=False):
    """Record installed package versions from the execution environments."""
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
    environments = {
        "default": (prefix, set(manifest["dependencies"]) | {"python"}),
        "porechop": (prefix.parent / "porechop", set(manifest["feature"]["porechop"]["dependencies"]) | {"python"}),
    }
    medaka_prefix = prefix.parent / "medaka"
    if medaka_selected or (medaka_prefix / "conda-meta").is_dir():
        environments["medaka"] = (medaka_prefix, set(manifest["feature"]["medaka"]["dependencies"]) | {"python"})
    packages = []
    for environment, (environment_prefix, expected) in environments.items():
        observed = set()
        for metadata in sorted((environment_prefix / "conda-meta").glob("*.json")):
            try:
                package = json.loads(metadata.read_text())
                name = package["name"]
                row = {"environment": environment, "software": name, "version": package["version"],
                       "build": package.get("build")}
            except (OSError, ValueError, KeyError) as error:
                emit(f"Could not read package metadata {metadata}: {error}")
                continue
            observed.add(name)
            packages.append(row)
            if name in expected or any(file.startswith("bin/") for file in package.get("files", [])):
                tools.append(row)
        for name in sorted(expected - observed):
            tools.append({"environment": environment, "software": name})
        if not observed:
            emit(f"Installed package metadata unavailable for environment {environment}: {environment_prefix}")

    write_tsv(directory / "software_versions.tsv", version_fields, tools)
    write_tsv(directory / "installed_packages.tsv", version_fields, packages)
    emit(f"Software versions: {directory / 'software_versions.tsv'}")
