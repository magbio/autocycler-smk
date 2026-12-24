# SPDX-License-Identifier: GPL-3.0-only
# Assembly stages adapted from Ryan Wick's autocycler_full.sh, Copyright 2025 Ryan Wick (GPL-3.0).
# https://github.com/rrwick/Autocycler
# This file stays under GPL-3.0, see LICENSES/GPL-3.0.txt. The rest of autocycler-smk is BSD-3-Clause.
from pathlib import Path
from assembly_selection import SUPPORTED_ASSEMBLERS, get_selected_assemblers, get_subsample_count
from sample_sheet import parse_genome_size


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
default_genome_size = parse_genome_size(genome_size_settings.get("bp"))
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
    raise ValueError(f"Unknown assembler settings: {', '.join(sorted(unknown_assemblers))}")
subsample_count = get_subsample_count(autocycler_settings)
autocycler_subsets = tuple(f"{index:02d}" for index in range(1, subsample_count + 1))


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
    relative = settings.get("min_depth_rel", autocycler_settings.get("min_depth_rel", 0.1))
    absolute = settings.get("min_depth_abs", autocycler_settings.get("min_depth_abs"))
    return optional_argument("--min_depth_rel", relative) + optional_argument("--min_depth_abs", absolute)

autocycler_work = temp_dir / "{sample}"
autocycler_sample_dir = (
    Path(results_per_sample_dir) / "{sample}" / "2_autocycler_assembly_ont"
)
autocycler_logs = autocycler_sample_dir / "logs"
autocycler_size = str(autocycler_work / "genome_size.txt")
autocycler_subset = str(autocycler_work / "subsampled_reads" / "sample_{subset}.fastq")
autocycler_fasta = str(autocycler_work / "assemblies" / "{assembler}_{subset}.fasta")
autocycler_status = str(autocycler_work / "assemblies" / "{assembler}_{subset}.tsv")
autocycler_input_graph = str(autocycler_work / "input_assemblies.gfa")
autocycler_cluster_dir = autocycler_work / "clusters" / "{cluster}"
autocycler_trimmed = str(autocycler_cluster_dir / "2_trimmed.gfa")
autocycler_resolved = str(autocycler_cluster_dir / "5_final.gfa")


rule autocycler_genome_size:
    input:
        reads=get_autocycler_reads,
    output:
        genome_size=ensure(autocycler_size, non_empty=True),
    log:
        str(autocycler_logs / "genome_size.log"),
    threads:
        autocycler_threads
    params:
        work=str(autocycler_work),
        known_bp=lambda wildcards: str(samples[wildcards.sample].genome_size or default_genome_size or ""),
        extra_args=helper_extra_args(genome_size_settings),
    shell:
        r"""
        known_bp={params.known_bp:q}
        if [[ -n "$known_bp" ]]; then
            printf '%s\n' "$known_bp" > {output.genome_size:q}
            printf 'Using supplied genome size of %s bp\n' "$known_bp" > {log:q}
        else
            work=$(mktemp -d -- {params.work:q}/genome_size.XXXXXX)
            autocycler helper genome_size --reads {input.reads:q} --threads {threads} \
                --dir "$work" {params.extra_args:q} > {output.genome_size:q} 2> {log:q}
        fi
        """


rule autocycler_subsample:
    input:
        reads=get_autocycler_reads,
        genome_size=autocycler_size,
    output:
        subsets=expand(autocycler_subset, subset=autocycler_subsets, allow_missing=True),
        metrics=str(autocycler_work / "subsampled_reads" / "subsample.yaml"),
    log:
        str(autocycler_logs / "subsample.log"),
    params:
        work=str(autocycler_work),
        subset_count=subsample_count,
        min_read_depth=float(subsample_settings.get("min_read_depth", 25.0)),
        seed=int(subsample_settings.get("seed", 0)),
    shell:
        """
        work=$(mktemp -d -- {params.work:q}/subsample.XXXXXX)
        autocycler subsample --reads {input.reads:q} --out_dir "$work/reads" \
            --genome_size "$(cat {input.genome_size:q})" --count {params.subset_count} \
            --min_read_depth {params.min_read_depth} --seed {params.seed} > {log:q} 2>&1
        for subset in {output.subsets:q}; do
            mv -- "$work/reads/$(basename -- "$subset")" "$subset"
        done
        mv -- "$work/reads/subsample.yaml" {output.metrics:q}
        """


rule autocycler_assembly_template:
    input:
        reads=autocycler_subset,
        genome_size=autocycler_size,
    output:
        fasta=autocycler_fasta,
        status=autocycler_status,
    log:
        str(autocycler_logs / "{assembler}_{subset}.log"),
    wildcard_constraints:
        assembler=r"(?!)",
    threads:
        lambda wildcards: configured_threads(assembler_config(wildcards))
    params:
        work=str(autocycler_work),
        read_type=autocycler_read_type,
        timeout=assembler_timeout,
        depth_args=assembler_depth_args,
        extra_args=lambda wildcards: helper_extra_args(assembler_config(wildcards)),
        cluster_weight=lambda wildcards: int(assembler_config(wildcards).get("cluster_weight", 3)),
        consensus_weight=lambda wildcards: int(assembler_config(wildcards).get("consensus_weight", 2)),
    shell:
        r"""
        assembler={wildcards.assembler:q}
        subset={wildcards.subset:q}
        work=$(mktemp -d -- {params.work:q}/"$assembler"."$subset".XXXXXX)
        status=0
        {{
            printf 'Working directory %s\n' "$work"
            nice -n 19 timeout --kill-after=30s {params.timeout:q} autocycler helper "$assembler" \
                --reads {input.reads:q} --out_prefix "$work/assembly" \
                --genome_size "$(cat {input.genome_size:q})" --read_type {params.read_type:q} \
                --threads {threads} --dir "$work/assembler" {params.depth_args:q} {params.extra_args:q} || status=$?
            if (( status == 0 )) && [[ -s "$work/assembly.fasta" ]]; then
                case "$assembler" in
                    plassembler)
                        sed '/^>/s/circular=True/circular=True Autocycler_cluster_weight={params.cluster_weight}/' \
                            "$work/assembly.fasta" > {output.fasta:q}
                        ;;
                    flye)
                        sed '/^>/s/$/ Autocycler_consensus_weight={params.consensus_weight}/' \
                            "$work/assembly.fasta" > {output.fasta:q}
                        ;;
                    *)
                        cp -- "$work/assembly.fasta" {output.fasta:q}
                        ;;
                esac
            else
                if (( status == 0 )); then status=1; fi
                printf 'No usable assembly for %s subset %s (exit %s)\n' "$assembler" "$subset" "$status"
                : > {output.fasta:q}
            fi
            printf '%s\t%s\t%s\t%s\n' "$assembler" "$subset" "$status" "$work" > {output.status:q}
        }} > {log:q} 2>&1
        """


use rule autocycler_assembly_template as autocycler_plassembler with:
    wildcard_constraints:
        assembler="plassembler",


use rule autocycler_assembly_template as autocycler_raven with:
    wildcard_constraints:
        assembler="raven",


use rule autocycler_assembly_template as autocycler_myloasm with:
    wildcard_constraints:
        assembler="myloasm",


use rule autocycler_assembly_template as autocycler_miniasm with:
    wildcard_constraints:
        assembler="miniasm",


use rule autocycler_assembly_template as autocycler_flye with:
    wildcard_constraints:
        assembler="flye",


use rule autocycler_assembly_template as autocycler_metamdbg with:
    wildcard_constraints:
        assembler="metamdbg",


rule autocycler_collect_assembly_status:
    input:
        expand(autocycler_status, assembler=autocycler_assemblers, subset=autocycler_subsets,
               allow_missing=True),
    output:
        str(autocycler_sample_dir / "joblog.tsv"),
    shell:
        r"""
        {{
            printf 'assembler\tsubset\texit_code\tworking_dir\n'
            cat -- {input:q}
        }} > {output:q}
        """


rule autocycler_compress:
    input:
        fastas=expand(autocycler_fasta, assembler=autocycler_assemblers, subset=autocycler_subsets,
                      allow_missing=True),
        joblog=rules.autocycler_collect_assembly_status.output,
    output:
        graph=autocycler_input_graph,
        metrics=str(autocycler_work / "input_assemblies.yaml"),
    log:
        str(autocycler_logs / "compress.log"),
    threads:
        autocycler_threads
    params:
        work=str(autocycler_work),
        kmer=int(compress_settings.get("kmer", 51)),
        max_contigs=int(compress_settings.get("max_contigs", 25)),
    shell:
        r"""
        {{
            work=$(mktemp -d -- {params.work:q}/compress.XXXXXX)
            mkdir -- "$work/assemblies"
            count=0
            for fasta in {input.fastas:q}; do
                if [[ -s "$fasta" ]]; then
                    cp -- "$fasta" "$work/assemblies/"
                    count=$((count + 1))
                fi
            done
            if (( count == 0 )); then
                printf 'No usable assemblies. Review %s\n' {input.joblog:q}
                exit 1
            fi
            autocycler compress --assemblies_dir "$work/assemblies" \
                --autocycler_dir "$work/graph" --threads {threads} \
                --kmer {params.kmer} --max_contigs {params.max_contigs}
            cp -- "$work/graph/input_assemblies.gfa" {output.graph:q}
            cp -- "$work/graph/input_assemblies.yaml" {output.metrics:q}
        }} > {log:q} 2>&1
        """


checkpoint autocycler_cluster:
    input:
        graph=autocycler_input_graph,
    output:
        graphs=str(autocycler_work / "qc_pass_graphs.txt"),
        table=str(autocycler_sample_dir / "clustering.tsv"),
        metrics=str(autocycler_sample_dir / "clustering.yaml"),
    log:
        str(autocycler_logs / "cluster.log"),
    params:
        work=str(autocycler_work),
        cutoff=float(cluster_settings.get("cutoff", 0.2)),
        max_contigs=int(cluster_settings.get("max_contigs", 25)),
        min_assemblies=optional_argument("--min_assemblies", cluster_settings.get("min_assemblies")),
        manual=optional_argument("--manual", cluster_settings.get("manual")),
    shell:
        r"""
        {{
            work=$(mktemp -d -- "$(realpath -- {params.work:q})"/cluster.XXXXXX)
            cp -- {input.graph:q} "$work/input_assemblies.gfa"
            autocycler cluster --autocycler_dir "$work" --cutoff {params.cutoff} \
                --max_contigs {params.max_contigs} {params.min_assemblies:q} {params.manual:q}
            cp -- "$work/clustering/clustering.tsv" {output.table:q}
            cp -- "$work/clustering/clustering.yaml" {output.metrics:q}
            shopt -s nullglob
            set -- "$work"/clustering/qc_pass/cluster_*/1_untrimmed.gfa
            if (( $# == 0 )); then
                printf 'No Autocycler clusters passed QC. Review the clustering results in %s\n' "$work"
                exit 1
            fi
            printf '%s\n' "$@" > {output.graphs:q}
        }} > {log:q} 2>&1
        """


def autocycler_cluster_graphs(wildcards):
    manifest = checkpoints.autocycler_cluster.get(sample=wildcards.sample).output.graphs
    with manifest.open() as handle:
        graphs = [Path(line.rstrip("\n")) for line in handle if line.strip()]
    return {graph.parent.name: str(graph) for graph in graphs}


def autocycler_untrimmed_graph(wildcards):
    return autocycler_cluster_graphs(wildcards)[wildcards.cluster]


def autocycler_final_graphs(wildcards):
    return expand(
        autocycler_resolved, sample=wildcards.sample,
        cluster=list(autocycler_cluster_graphs(wildcards)),
    )


rule autocycler_trim:
    input:
        graph=autocycler_untrimmed_graph,
    output:
        graph=autocycler_trimmed,
        metrics=str(autocycler_cluster_dir / "2_trimmed.yaml"),
    log:
        str(autocycler_logs / "trim_{cluster}.log"),
    threads:
        autocycler_threads
    params:
        cluster_dir=str(autocycler_cluster_dir),
        min_identity=float(trim_settings.get("min_identity", 0.75)),
        max_unitigs=int(trim_settings.get("max_unitigs", 5000)),
        mad=float(trim_settings.get("mad", 5.0)),
    shell:
        """
        cp -- {input.graph:q} {params.cluster_dir:q}/1_untrimmed.gfa
        autocycler trim --cluster_dir {params.cluster_dir:q} --threads {threads} \
            --min_identity {params.min_identity} --max_unitigs {params.max_unitigs} \
            --mad {params.mad} > {log:q} 2>&1
        """


rule autocycler_resolve:
    input:
        graph=autocycler_trimmed,
    output:
        bridged=str(autocycler_cluster_dir / "3_bridged.gfa"),
        merged=str(autocycler_cluster_dir / "4_merged.gfa"),
        final=autocycler_resolved,
    log:
        str(autocycler_logs / "resolve_{cluster}.log"),
    params:
        cluster_dir=str(autocycler_cluster_dir),
    shell:
        "autocycler resolve --cluster_dir {params.cluster_dir:q} > {log:q} 2>&1"


rule autocycler_combine:
    input:
        graphs=autocycler_final_graphs,
        reads=get_autocycler_reads,
    output:
        fasta=ensure(str(autocycler_sample_dir / "autocycler_assembly.fasta"), non_empty=True),
        gfa=str(autocycler_sample_dir / "autocycler_assembly.gfa"),
        metrics=str(autocycler_sample_dir / "autocycler_assembly.yaml"),
    log:
        str(autocycler_logs / "combine.log"),
    threads:
        autocycler_threads
    params:
        work=str(autocycler_work),
        depth_kmer=int(combine_settings.get("depth_kmer", 19)),
    shell:
        """
        work=$(mktemp -d -- {params.work:q}/combine.XXXXXX)
        autocycler combine --autocycler_dir "$work" --in_gfas {input.graphs:q} \
            --reads {input.reads:q} --threads {threads} --depth_kmer {params.depth_kmer} > {log:q} 2>&1
        cp -- "$work/consensus_assembly.fasta" {output.fasta:q}
        cp -- "$work/consensus_assembly.gfa" {output.gfa:q}
        cp -- "$work/consensus_assembly.yaml" {output.metrics:q}
        """
