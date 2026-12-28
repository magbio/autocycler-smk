# SPDX-License-Identifier: GPL-3.0-only
# Assembly stages adapted from Ryan Wick's autocycler_full.sh, Copyright 2025 Ryan Wick (GPL-3.0).
# https://github.com/rrwick/Autocycler
# This file stays under GPL-3.0, see docs/LICENSES/GPL-3.0.txt. The rest of autocycler-smk is BSD-3-Clause.

autocycler_work = temp_dir / "{sample}"
autocycler_sample_dir = (
    Path(results_per_sample_dir) / "{sample}" / "2_autocycler_assembly_ont"
)
autocycler_logs = autocycler_sample_dir / "logs"
autocycler_subset = str(autocycler_work / "subsampled_reads" / "sample_{subset}.fastq")
autocycler_fasta = str(autocycler_work / "assemblies" / "{assembler}_{subset}.fasta")
autocycler_status = str(autocycler_work / "assemblies" / "{assembler}_{subset}.tsv")
autocycler_draft_table = str(autocycler_sample_dir / "draft_assemblies.tsv")
autocycler_input_graph = str(autocycler_work / "input_assemblies.gfa")
autocycler_cluster_dir = autocycler_work / "clusters" / "{cluster}"
autocycler_trimmed = str(autocycler_cluster_dir / "2_trimmed.gfa")
autocycler_resolved = str(autocycler_cluster_dir / "5_final.gfa")


# Runs before the reads are filtered, because the read depth to keep depends on the genome size.
rule autocycler_genome_size:
    input:
        reads=reads_for_genome_size,
    output:
        genome_size=ensure(genome_size_file, non_empty=True),
    log:
        str(autocycler_logs / "genome_size.log"),
    conda:
        "../envs/autocycler.yaml"
    threads: autocycler_threads
    params:
        work=sample_work_dir,
        known_bp=lambda wildcards: str(known_genome_size(wildcards.sample) or ""),
        extra_args=helper_extra_args(genome_size_settings),
    shell:
        r"""
        known_bp={params.known_bp:q}
        if [[ -n "$known_bp" ]]; then
            printf '%s\n' "$known_bp" >{output.genome_size:q}
            printf 'Using supplied genome size of %s bp\n' "$known_bp" >{log:q}
        else
            work=$(mktemp -d -- {params.work:q}/genome_size.XXXXXX)
            autocycler helper genome_size --reads {input.reads:q} --threads {threads} \
                --dir "$work" {params.extra_args:q} >{output.genome_size:q} 2>{log:q}
        fi
        """


# Autocycler rejects samples with a read depth below min_read_depth. The value is therefore
# lowered to 75% of the read depth for samples with few reads, but not below 25x.
rule autocycler_subsample:
    input:
        reads=get_autocycler_reads,
        genome_size=genome_size_file,
        statistics=rules.calculate_read_statistics.output.table,
    output:
        subsets=expand(autocycler_subset, subset=autocycler_subsets, allow_missing=True),
        metrics=str(autocycler_work / "subsampled_reads" / "subsample.yaml"),
    log:
        str(autocycler_logs / "subsample.log"),
    conda:
        "../envs/autocycler.yaml"
    params:
        work=sample_work_dir,
        subset_count=subsample_count,
        min_read_depth=float(subsample_settings.get("min_read_depth", 75)),
        seed=int(subsample_settings.get("seed", 0)),
    shell:
        r"""
        work=$(mktemp -d -- {params.work:q}/subsample.XXXXXX)
        genome_size=$(cat {input.genome_size:q})
        min_read_depth=$(awk -F '\t' -v size="$genome_size" -v limit={params.min_read_depth} \
            'NR == 2 {{
                depth = 0.75 * $5 / size
                if (depth < 25) depth = 25
                print (depth < limit ? depth : limit)
            }}' {input.statistics:q})
        autocycler subsample --reads {input.reads:q} --out_dir "$work/reads" \
            --genome_size "$genome_size" --count {params.subset_count} \
            --min_read_depth "$min_read_depth" --seed {params.seed} >{log:q} 2>&1
        for subset in {output.subsets:q}; do
            mv -- "$work/reads/$(basename -- "$subset")" "$subset"
        done
        mv -- "$work/reads/subsample.yaml" {output.metrics:q}
        """


rule autocycler_assembly_template:
    input:
        reads=autocycler_subset,
        genome_size=genome_size_file,
    output:
        fasta=autocycler_fasta,
        status=autocycler_status,
    log:
        str(autocycler_logs / "{assembler}_{subset}.log"),
    wildcard_constraints:
        assembler=r"(?!)",
    conda:
        "../envs/autocycler.yaml"
    threads: lambda wildcards: configured_threads(assembler_config(wildcards))
    params:
        work=sample_work_dir,
        read_type=autocycler_read_type,
        timeout=assembler_timeout,
        depth_args=assembler_depth_args,
        extra_args=lambda wildcards: helper_extra_args(assembler_config(wildcards)),
        cluster_weight=lambda wildcards: int(
            assembler_config(wildcards).get("cluster_weight", 3)
        ),
        consensus_weight=lambda wildcards: int(
            assembler_config(wildcards).get("consensus_weight", 2)
        ),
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
        }} >{log:q} 2>&1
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
        expand(
            autocycler_status,
            assembler=autocycler_assemblers,
            subset=autocycler_subsets,
            allow_missing=True,
        ),
    output:
        str(autocycler_sample_dir / "joblog.tsv"),
    log:
        str(autocycler_logs / "joblog.log"),
    conda:
        "../envs/autocycler.yaml"
    shell:
        r"""
        {{
            printf 'assembler\tsubset\texit_code\tworking_dir\n'
            cat -- {input:q}
        }} >{output:q} 2>{log:q}
        """


rule calculate_draft_statistics:
    input:
        fastas=expand(
            autocycler_fasta,
            assembler=autocycler_assemblers,
            subset=autocycler_subsets,
            allow_missing=True,
        ),
    output:
        table=str(autocycler_work / "assemblies" / "draft_statistics.tsv"),
    log:
        str(autocycler_logs / "draft_statistics.log"),
    conda:
        "../envs/read_qc.yaml"
    shell:
        "seqkit stats --tabular --basename {input.fastas:q} > {output.table:q} 2> {log:q}"


# Autocycler needs complete drafts. A draft is complete when its longest contig reaches the
# minimum share of the genome size. With fewer than two complete drafts, all drafts are used.
# Plassembler drafts are always used, because they contain only plasmids.
rule select_draft_assemblies:
    input:
        statistics=rules.calculate_draft_statistics.output.table,
        genome_size=genome_size_file,
    output:
        table=autocycler_draft_table,
    log:
        str(autocycler_logs / "select_draft_assemblies.log"),
    conda:
        "../envs/autocycler.yaml"
    params:
        min_percent=min_chromosome_percent,
        filter=int(draft_filter),
    shell:
        r"""
        awk -F '\t' -v OFS='\t' -v size="$(cat {input.genome_size:q})" -v min={params.min_percent} \
            -v filter={params.filter} '
            NR > 1 {{
                draft[NR] = $1; sub(/\.fasta$/, "", draft[NR])
                contigs[NR] = $4; bases[NR] = $5; longest[NR] = $8
                percent[NR] = 100 * $8 / size
                plasmids[NR] = draft[NR] ~ /^plassembler_/
                complete[NR] = !plasmids[NR] && $8 > 0 && percent[NR] >= min
                total += complete[NR]
            }}
            END {{
                print "draft", "contigs", "total_bp", "longest_contig_bp", "longest_contig_pct", "complete", "used"
                for (i = 2; i <= NR; i++) {{
                    used = contigs[i] > 0 && (complete[i] || plasmids[i] || !filter || total < 2)
                    print draft[i], contigs[i], bases[i], longest[i], sprintf("%.1f", percent[i]), \
                        (plasmids[i] ? "NA" : complete[i] ? "yes" : "no"), (used ? "yes" : "no")
                }}
            }}' {input.statistics:q} > {output.table:q} 2> {log:q}
        """


rule autocycler_compress:
    input:
        fastas=rules.calculate_draft_statistics.input.fastas,
        drafts=rules.select_draft_assemblies.output.table,
        joblog=rules.autocycler_collect_assembly_status.output,
    output:
        graph=autocycler_input_graph,
        metrics=str(autocycler_work / "input_assemblies.yaml"),
    log:
        str(autocycler_logs / "compress.log"),
    conda:
        "../envs/autocycler.yaml"
    threads: autocycler_threads
    params:
        work=sample_work_dir,
        kmer=int(compress_settings.get("kmer", 51)),
        max_contigs=int(compress_settings.get("max_contigs", 25)),
    shell:
        r"""
        {{
            work=$(mktemp -d -- {params.work:q}/compress.XXXXXX)
            mkdir -- "$work/assemblies"
            awk -F '\t' '$NF == "yes" {{print $1 ".fasta"}}' {input.drafts:q} > "$work/selected.txt"
            count=0
            for fasta in {input.fastas:q}; do
                if grep -Fxq -- "$(basename -- "$fasta")" "$work/selected.txt"; then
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
        }} >{log:q} 2>&1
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
    conda:
        "../envs/autocycler.yaml"
    params:
        work=sample_work_dir,
        cutoff=float(cluster_settings.get("cutoff", 0.2)),
        max_contigs=int(cluster_settings.get("max_contigs", 25)),
        min_assemblies=optional_argument(
            "--min_assemblies", cluster_settings.get("min_assemblies")
        ),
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
        }} >{log:q} 2>&1
        """


rule autocycler_trim:
    input:
        graph=autocycler_untrimmed_graph,
    output:
        graph=autocycler_trimmed,
        metrics=str(autocycler_cluster_dir / "2_trimmed.yaml"),
    log:
        str(autocycler_logs / "trim_{cluster}.log"),
    conda:
        "../envs/autocycler.yaml"
    threads: autocycler_threads
    params:
        cluster_dir=cluster_work_dir,
        min_identity=float(trim_settings.get("min_identity", 0.75)),
        max_unitigs=int(trim_settings.get("max_unitigs", 5000)),
        mad=float(trim_settings.get("mad", 5.0)),
    shell:
        """
        cp -- {input.graph:q} {params.cluster_dir:q}/1_untrimmed.gfa
        autocycler trim --cluster_dir {params.cluster_dir:q} --threads {threads} \
            --min_identity {params.min_identity} --max_unitigs {params.max_unitigs} \
            --mad {params.mad} >{log:q} 2>&1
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
    conda:
        "../envs/autocycler.yaml"
    params:
        cluster_dir=cluster_work_dir,
    shell:
        "autocycler resolve --cluster_dir {params.cluster_dir:q} > {log:q} 2>&1"


rule autocycler_combine:
    input:
        graphs=autocycler_final_graphs,
        reads=get_autocycler_reads,
    output:
        fasta=ensure(
            str(autocycler_sample_dir / "autocycler_assembly.fasta"), non_empty=True
        ),
        gfa=str(autocycler_sample_dir / "autocycler_assembly.gfa"),
        metrics=str(autocycler_sample_dir / "autocycler_assembly.yaml"),
    log:
        str(autocycler_logs / "combine.log"),
    conda:
        "../envs/autocycler.yaml"
    threads: autocycler_threads
    params:
        work=sample_work_dir,
        depth_kmer=int(combine_settings.get("depth_kmer", 19)),
    shell:
        """
        work=$(mktemp -d -- {params.work:q}/combine.XXXXXX)
        autocycler combine --autocycler_dir "$work" --in_gfas {input.graphs:q} \
            --reads {input.reads:q} --threads {threads} --depth_kmer {params.depth_kmer} >{log:q} 2>&1
        cp -- "$work/consensus_assembly.fasta" {output.fasta:q}
        cp -- "$work/consensus_assembly.gfa" {output.gfa:q}
        cp -- "$work/consensus_assembly.yaml" {output.metrics:q}
        """
