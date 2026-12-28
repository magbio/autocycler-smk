import shlex

read_qc = config.get("read_qc", {})
filtlong = read_qc.get("filtlong", {})
downsampling_tool = select_tool(read_qc.get("downsampling", "rasusa"), "rasusa")
trimming_tool = select_tool(read_qc.get("trimming", "porechop_abi"), "porechop_abi")
filtering_tool = select_tool(read_qc.get("filtering", "filtlong"), "filtlong")
max_read_depth = float(read_qc.get("max_depth", 300))
downsampling_seed = int(
    config.get("autocycler", {}).get("subsample", {}).get("seed", 0)
)
read_qc_work = temp_dir / "{sample}" / "read_qc"
read_qc_results = results_per_sample_dir / "{sample}" / "1_quality_ont_reads"


# Runs only for samples with more than one FASTQ.
rule pool_reads:
    input:
        reads=get_nanopore_fastq,
    output:
        reads=ensure(str(read_qc_work / "pooled.fastq"), non_empty=True),
    log:
        str(read_qc_results / "pool_reads.log"),
    conda:
        "../envs/read_qc.yaml"
    threads: 4
    shell:
        "seqkit seq -j {threads} -o {output.reads:q} {input.reads:q} 2> {log:q}"


# Keeps all reads of samples below the depth cap.
rule run_rasusa:
    input:
        reads=get_raw_reads,
    output:
        reads=ensure(str(read_qc_work / "downsampled.fastq"), non_empty=True),
    log:
        str(read_qc_results / "rasusa.log"),
    conda:
        "../envs/read_qc.yaml"
    params:
        bases=read_cap_bp,
        seed=downsampling_seed,
    shell:
        "rasusa reads --bases {params.bases} --seed {params.seed} -o {output.reads:q} {input.reads:q} 2> {log:q}"


rule run_porechop:
    input:
        reads=get_downsampled_reads,
    output:
        trimmed=ensure(str(read_qc_work / "porechop.fastq"), non_empty=True),
    log:
        str(read_qc_results / "porechop.log"),
    conda:
        "../envs/porechop.yaml"
    threads: int(read_qc.get("porechop_threads", 16))
    params:
        launcher=pixi_environment("porechop"),
        extra_args=shlex.split(read_qc.get("porechop_args", "")),
    shell:
        """
        {params.launcher:q} porechop_abi -t {threads} -i {input.reads:q} -o {output.trimmed:q} {params.extra_args:q} >{log:q} 2>&1
        """


# Porechop gives both parts of a split read the same ID when the FASTQ header is tab-separated,
# as in Dorado output. Filtlong requires unique IDs.
rule run_seqkit_rename:
    input:
        reads=(
            rules.run_porechop.output.trimmed
            if trimming_tool == "porechop_abi"
            else get_downsampled_reads
        ),
    output:
        reads=ensure(str(read_qc_work / "trimmed.fastq"), non_empty=True),
    log:
        str(read_qc_results / "seqkit_rename.log"),
    conda:
        "../envs/read_qc.yaml"
    threads: 4
    shell:
        "seqkit rename -j {threads} --id-regexp '^([^[:space:]]+)' -o {output.reads:q} {input.reads:q} 2> {log:q}"


rule run_filtlong:
    input:
        trimmed=rules.run_seqkit_rename.output.reads,
    output:
        filtered=ensure(str(read_qc_results / "filtered.fastq.gz"), non_empty=True),
    log:
        str(read_qc_results / "filtlong.log"),
    conda:
        "../envs/read_qc.yaml"
    threads: int(filtlong.get("threads", 4))
    params:
        tool=filtering_tool,
        min_mean_q=float(filtlong.get("min_mean_q", 10)),
        min_length=int(filtlong.get("min_length", 1000)),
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
        }} >{log:q} 2>&1
        """
