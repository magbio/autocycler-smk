# SPDX-License-Identifier: GPL-3.0-only
# Assembly stages adapted from Ryan Wick's autocycler_full.sh, Copyright 2025 Ryan Wick (GPL-3.0).
# https://github.com/rrwick/Autocycler
# This file stays under GPL-3.0, see docs/LICENSES/GPL-3.0.txt. The rest of autocycler-smk is BSD-3-Clause.
# Settings and input functions of the assembly rules.
from assembly_selection import (
    SUPPORTED_ASSEMBLERS,
    get_chromosome_settings,
    get_selected_assemblers,
    get_subsample_count,
)

autocycler_settings = config.get("autocycler", {})
# Each assembler gets a quarter of the cores above 16 cores, and 4 threads otherwise.
# The launcher stores its --cores value in execution.cores.
autocycler_threads = autocycler_settings.get("threads_per_assembly")
if autocycler_threads is None:
    autocycler_threads = max(4, int(config.get("execution", {}).get("cores", 16)) // 4)
autocycler_threads = min(100, int(autocycler_threads))
autocycler_read_type = autocycler_settings.get("read_type", "ont_r10")
autocycler_timeout = autocycler_settings.get("assembly_timeout", "4h")
genome_size_settings = autocycler_settings.get("genome_size", {})
subsample_settings = autocycler_settings.get("subsample", {})
assembler_settings = autocycler_settings.get("assemblers", {})
compress_settings = autocycler_settings.get("compress", {})
cluster_settings = autocycler_settings.get("cluster", {})
trim_settings = autocycler_settings.get("trim", {})
combine_settings = autocycler_settings.get("combine", {})
if autocycler_threads < 1:
    raise ValueError("Autocycler threads_per_assembly must be positive")
if autocycler_read_type not in {"ont_r9", "ont_r10", "pacbio_clr", "pacbio_hifi"}:
    raise ValueError(f"Unknown Autocycler read type: {autocycler_read_type}")
autocycler_assemblers = get_selected_assemblers(autocycler_settings)
unknown_assemblers = set(assembler_settings) - set(SUPPORTED_ASSEMBLERS)
if unknown_assemblers:
    raise ValueError(
        f"Unknown assembler settings: {', '.join(sorted(unknown_assemblers))}"
    )
subsample_count = get_subsample_count(autocycler_settings)
autocycler_subsets = tuple(f"{index:02d}" for index in range(1, subsample_count + 1))


quality_check = config.get("quality_check", {})
chromosome_count, min_chromosome_percent = get_chromosome_settings(quality_check)
draft_filter = select_tool(quality_check.get("draft_filter", "on"), "on") == "on"


def reads_for_genome_size(wildcards):
    """Return a random read sample, or nothing when the genome size is known."""
    if known_genome_size(wildcards.sample):
        return []
    return rules.sample_reads_for_genome_size.output.reads.format(
        sample=wildcards.sample
    )


def configured_threads(settings):
    value = settings.get("threads")
    threads = autocycler_threads if value is None else min(100, int(value))
    if threads < 1:
        raise ValueError("Autocycler thread counts must be positive")
    return threads


def assembler_config(wildcards):
    return assembler_settings.get(wildcards.assembler, {})


def assembler_timeout(wildcards):
    timeout = assembler_config(wildcards).get("timeout")
    return autocycler_timeout if timeout is None else timeout


def optional_argument(flag, value):
    return [] if value is None else [flag, str(value)]


def helper_extra_args(settings):
    args = settings.get("args", "")
    if not isinstance(args, str):
        raise ValueError("Autocycler helper args must be a quoted string")
    return [f"--args={args}"] if args.strip() else []


def assembler_depth_args(wildcards):
    settings = assembler_config(wildcards)
    relative = settings.get(
        "min_depth_rel", autocycler_settings.get("min_depth_rel", 0.1)
    )
    absolute = settings.get("min_depth_abs", autocycler_settings.get("min_depth_abs"))
    return optional_argument("--min_depth_rel", relative) + optional_argument(
        "--min_depth_abs", absolute
    )


def cluster_work_dir(wildcards):
    return str(temp_dir / wildcards.sample / "clusters" / wildcards.cluster)


def autocycler_cluster_graphs(wildcards):
    manifest = checkpoints.autocycler_cluster.get(sample=wildcards.sample).output.graphs
    with manifest.open() as handle:
        graphs = [Path(line.rstrip("\n")) for line in handle if line.strip()]
    return {graph.parent.name: str(graph) for graph in graphs}


def autocycler_untrimmed_graph(wildcards):
    return autocycler_cluster_graphs(wildcards)[wildcards.cluster]


def autocycler_final_graphs(wildcards):
    return expand(
        autocycler_resolved,
        sample=wildcards.sample,
        cluster=list(autocycler_cluster_graphs(wildcards)),
    )
