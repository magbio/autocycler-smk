import shlex

from assembly_selection import select_tool
from sample_sheet import parse_genome_size

read_qc = config.get("read_qc", {})
filtlong = read_qc.get("filtlong", {})
trimming_tool = select_tool(read_qc.get("trimming", "porechop_abi"), "porechop_abi")
filtering_tool = select_tool(read_qc.get("filtering", "filtlong"), "filtlong")
max_read_depth = read_qc.get("max_depth", 300)
read_cap_seed = int(config.get("autocycler", {}).get("subsample", {}).get("seed", 0))
read_qc_work = temp_dir / "{sample}" / "read_qc"
read_qc_results = results_per_sample_dir / "{sample}" / "1_quality_ont_reads"


def read_cap_bp(wildcards):
    """Bases to keep before trimming, or 0 to keep all reads."""
    if max_read_depth is None:
        return 0
    genome_size = (samples[wildcards.sample].genome_size
                   or parse_genome_size(config.get("autocycler", {}).get("genome_size", {}).get("bp"))
                   or parse_genome_size(read_qc.get("assumed_genome_size", 5000000)))
    return round(float(max_read_depth) * genome_size)


rule run_seqkit_sample:
    input:
        reads=get_nanopore_fastq,
    output:
        reads=ensure(str(read_qc_work / "downsampled.fastq"), non_empty=True),
    log:
        str(read_qc_results / "seqkit_sample.log"),
    threads:
        4
    params:
        cap_bp=read_cap_bp,
        seed=read_cap_seed,
    shell:
        r"""
        seqkit stats --quiet -T {input.reads:q} > {log:q}
        fraction=$(awk -F '\t' -v cap={params.cap_bp} \
            'NR > 1 {{total += $5}} END {{print (cap > 0 && total > cap ? cap / total : 1)}}' {log:q})
        echo "Fraction of reads kept: $fraction (cap {params.cap_bp} bp, 0 means no cap)" >> {log:q}

        seqkit seq --quiet {input.reads:q} \
            | seqkit sample --quiet -p "$fraction" -s {params.seed} -o {output.reads:q}
        """


rule run_porechop:
    input:
        reads=rules.run_seqkit_sample.output.reads,
    output:
        trimmed=ensure(str(read_qc_work / "porechop.fastq"), non_empty=True),
    log:
        str(read_qc_results / "porechop.log"),
    threads:
        int(read_qc.get("porechop_threads", 16))
    params:
        manifest=str(workflow_dir.parent / "pixi.toml"),
        extra_args=shlex.split(read_qc.get("porechop_args", "")),
    shell:
        """
        pixi run --manifest-path {params.manifest:q} --locked -e porechop \
            porechop_abi -t {threads} -i {input.reads:q} -o {output.trimmed:q} {params.extra_args:q} > {log:q} 2>&1
        """


# Porechop gives both parts of a split read the same ID when the FASTQ header is tab-separated,
# as in Dorado output. Filtlong requires unique IDs.
rule run_seqkit_rename:
    input:
        reads=(rules.run_porechop.output.trimmed if trimming_tool == "porechop_abi"
               else rules.run_seqkit_sample.output.reads),
    output:
        reads=ensure(str(read_qc_work / "trimmed.fastq"), non_empty=True),
    log:
        str(read_qc_results / "seqkit_rename.log"),
    threads:
        4
    shell:
        "seqkit rename -j {threads} --id-regexp '^([^[:space:]]+)' -o {output.reads:q} {input.reads:q} 2> {log:q}"


rule run_filtlong:
    input:
        trimmed=rules.run_seqkit_rename.output.reads,
    output:
        filtered=ensure(str(read_qc_results / "filtered.fastq.gz"), non_empty=True),
    log:
        str(read_qc_results / "filtlong.log"),
    threads:
        int(filtlong.get("threads", 4))
    params:
        tool=filtering_tool,
        min_mean_q=float(filtlong.get("min_mean_q", 10)),
        min_length=int(filtlong.get("min_length", 500)),
        length_weight=float(filtlong.get("length_weight", 0)),
        keep_percent=float(filtlong.get("keep_percent", 95)),
        compression_threads=lambda wildcards, threads: max(1, threads - 1),
    shell:
        r"""
        {{
            if [[ {params.tool:q} == filtlong ]]; then
                filtlong --min_mean_q {params.min_mean_q} --min_length {params.min_length} \
                    --keep_percent {params.keep_percent} --length_weight {params.length_weight} \
                    {input.trimmed:q} | pigz -p {params.compression_threads} > {output.filtered:q}
            else
                printf 'Read filtering disabled\n'
                pigz -p {threads} -c {input.trimmed:q} > {output.filtered:q}
            fi
            python -c 'import gzip, sys; sys.exit(0 if gzip.open(sys.argv[1], "rb").readline().startswith(b"@") else "No reads available after read QC")' \
                {output.filtered:q}
        }} > {log:q} 2>&1
        """
