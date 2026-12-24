import shlex

from assembly_selection import select_tool

read_qc = config.get("read_qc", {})
filtlong = read_qc.get("filtlong", {})
trimming_tool = select_tool(read_qc.get("trimming", "porechop_abi"), "porechop_abi")
filtering_tool = select_tool(read_qc.get("filtering", "filtlong"), "filtlong")
read_qc_work = temp_dir / "{sample}" / "read_qc"
read_qc_results = results_per_sample_dir / "{sample}" / "1_quality_ont_reads"


rule run_porechop:
    input:
        reads=get_nanopore_fastq,
    output:
        trimmed=ensure(str(read_qc_work / "trimmed.fastq"), non_empty=True),
    log:
        str(read_qc_results / "porechop.log"),
    threads:
        int(read_qc.get("porechop_threads", 16))
    params:
        work=str(read_qc_work),
        manifest=str(workflow_dir.parent / "pixi.toml"),
        tool=trimming_tool,
        extra_args=shlex.split(read_qc.get("porechop_args", "")),
    shell:
        r"""
        {{
            reads=({input.reads:q})
            if [[ {params.tool:q} == porechop_abi ]]; then
                work=$(mktemp -d -- "$(realpath -- {params.work:q})"/porechop.XXXXXX)
                if (( ${{#reads[@]}} > 1 )); then
                    seqkit seq --quiet -j {threads} -o "$work/combined.fastq.gz" -- "${{reads[@]}}"
                    reads=("$work/combined.fastq.gz")
                fi
                pixi run --manifest-path {params.manifest:q} --locked -e porechop \
                    porechop_abi -t {threads} -i "${{reads[0]}}" -o "$work/trimmed.fastq" {params.extra_args:q}
                reads=("$work/trimmed.fastq")
            else
                printf 'Adapter trimming disabled\n'
            fi
            seqkit rename --quiet -j {threads} --id-regexp '^([^[:space:]]+)' \
                -o {output.trimmed:q} -- "${{reads[@]}}"
        }} > {log:q} 2>&1
        """


rule run_filtlong:
    input:
        trimmed=rules.run_porechop.output.trimmed,
    output:
        filtered=ensure(str(read_qc_results / "filtered.fastq.gz"), non_empty=True),
    log:
        str(read_qc_results / "filtlong.log"),
    threads:
        int(filtlong.get("threads", 4))
    params:
        tool=filtering_tool,
        min_mean_q=float(filtlong.get("min_mean_q", 10)),
        min_length=int(filtlong.get("min_length", 1000)),
        keep_percent=float(filtlong.get("keep_percent", 95)),
        compression_threads=lambda wildcards, threads: max(1, threads - 1),
    shell:
        r"""
        {{
            if [[ {params.tool:q} == filtlong ]]; then
                filtlong --min_mean_q {params.min_mean_q} --min_length {params.min_length} \
                    --keep_percent {params.keep_percent} \
                    {input.trimmed:q} | pigz -p {params.compression_threads} > {output.filtered:q}
            else
                printf 'Read filtering disabled\n'
                pigz -p {threads} -c {input.trimmed:q} > {output.filtered:q}
            fi
            python -c 'import gzip, sys; sys.exit(0 if gzip.open(sys.argv[1], "rb").readline().startswith(b"@") else "No reads available after read QC")' \
                {output.filtered:q}
        }} > {log:q} 2>&1
        """
