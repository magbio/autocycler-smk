import shlex

read_qc = config.get("read_qc", {})
filtlong = read_qc.get("filtlong", {})
downsampling_tool = select_tool(read_qc.get("downsampling", "off"), "rasusa")
filtering_tool = select_tool(read_qc.get("filtering", "filtlong"), "filtlong")
trimming_tool = select_tool(read_qc.get("trimming", "porechop_abi"), "porechop_abi")
read_sampling_seed = int(
    config.get("autocycler", {}).get("subsample", {}).get("seed", 0)
)
read_qc_work = temp_dir / "{sample}" / "read_qc"
read_qc_results = results_per_sample_dir / "{sample}" / "1_quality_ont_reads"

# Rasusa, Filtlong and Porechop_ABI run in this order, and each one can be switched off.
# The last selected step writes the reads for the assembly.
read_qc_steps = [
    step
    for step, tool in (
        ("downsampled", downsampling_tool),
        ("filtered", filtering_tool),
        ("trimmed", trimming_tool),
    )
    if tool != "off"
]
assembly_reads = str(read_qc_results / "filtered.fastq.gz")


def read_qc_output(step):
    """Return the FASTQ of a step. The last step writes the final file, the others working files."""
    if read_qc_steps and step == read_qc_steps[-1]:
        return assembly_reads
    return str(read_qc_work / f"{step}.fastq.gz")


def reads_before(step):
    """Return an input function for the FASTQ of the preceding step, or for the raw reads."""
    position = read_qc_steps.index(step) if step in read_qc_steps else 0
    return read_qc_output(read_qc_steps[position - 1]) if position else get_raw_reads


def get_autocycler_reads(wildcards):
    if read_qc_steps:
        return assembly_reads.format(sample=wildcards.sample)
    return get_raw_reads(wildcards)


# Runs only for samples with more than one FASTQ. Filtlong requires unique read names.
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
        "seqkit rename -j {threads} --id-regexp '^([^[:space:]]+)' -o {output.reads:q} {input.reads:q} 2> {log:q}"


# Runs only for samples without a known genome size. The random selection keeps the estimate
# fast for deeply sequenced samples.
rule sample_reads_for_genome_size:
    input:
        reads=get_raw_reads,
    output:
        reads=ensure(str(read_qc_work / "genome_size_reads.fastq"), non_empty=True),
    log:
        str(read_qc_results / "sample_reads_for_genome_size.log"),
    conda:
        "../envs/read_qc.yaml"
    params:
        bases=int(
            config.get("autocycler", {})
            .get("genome_size", {})
            .get("sample_bases", 250000000)
        ),
        seed=read_sampling_seed,
    shell:
        "rasusa reads --bases {params.bases} --seed {params.seed} -o {output.reads:q} {input.reads:q} 2> {log:q}"


# Off by default. Keeps all reads of samples below the depth limit.
rule run_rasusa:
    input:
        reads=reads_before("downsampled"),
        genome_size=genome_size_file,
    output:
        reads=ensure(read_qc_output("downsampled"), non_empty=True),
    log:
        str(read_qc_results / "rasusa.log"),
    conda:
        "../envs/read_qc.yaml"
    params:
        depth=float(read_qc.get("max_depth", 300)),
        seed=read_sampling_seed,
    shell:
        """
        rasusa reads --coverage {params.depth} --genome-size "$(cat {input.genome_size:q})" \
            --seed {params.seed} -o {output.reads:q} {input.reads:q} 2> {log:q}
        """


# Keeps the best reads up to the target depth. Long reads are favoured, because only reads that
# are longer than a repeat, such as an rRNA operon, can connect the sequence on both sides of it.
rule run_filtlong:
    input:
        reads=reads_before("filtered"),
        genome_size=genome_size_file,
    output:
        reads=read_qc_output("filtered"),
    log:
        str(read_qc_results / "filtlong.log"),
    conda:
        "../envs/read_qc.yaml"
    threads: int(filtlong.get("threads", 4))
    params:
        min_mean_q=float(filtlong.get("min_mean_q", 10)),
        min_length=int(filtlong.get("min_length", 1000)),
        length_weight=float(filtlong.get("length_weight", 1)),
        target_depth=float(filtlong.get("target_depth", 100)),
        keep_percent=(
            []
            if filtlong.get("keep_percent") is None
            else ["--keep_percent", str(filtlong["keep_percent"])]
        ),
    shell:
        """
        target_bases=$(awk 'depth > 0 {{printf "%.0f", depth * $1}}' depth={params.target_depth} {input.genome_size:q})
        filtlong --min_mean_q {params.min_mean_q} --min_length {params.min_length} \
            --length_weight {params.length_weight} {params.keep_percent:q} \
            ${{target_bases:+--target_bases "$target_bases"}} \
            {input.reads:q} 2> {log:q} | pigz -p {threads} > {output.reads:q}
        if [[ -z $(pigz -dc {output.reads:q} | head -c 1) ]]; then
            echo 'No reads are left after read filtering' | tee -a {log:q} >&2
            exit 1
        fi
        """


# Porechop gives both parts of a split read the same name when the FASTQ header is tab-separated,
# as in Dorado output. SeqKit makes the names unique.
rule run_porechop:
    input:
        reads=reads_before("trimmed"),
    output:
        reads=ensure(read_qc_output("trimmed"), non_empty=True),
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
        {{
            {params.launcher:q} porechop_abi -t {threads} -i {input.reads:q} {params.extra_args:q} \
                | seqkit rename -j {threads} --id-regexp '^([^[:space:]]+)' -o {output.reads:q}
        }} 2> {log:q}
        """


# Read count, total length and N50 of the reads for the assembly.
rule calculate_read_statistics:
    input:
        reads=get_autocycler_reads,
    output:
        table=str(read_qc_results / "read_statistics.tsv"),
    log:
        str(read_qc_results / "read_statistics.log"),
    conda:
        "../envs/read_qc.yaml"
    threads: 2
    shell:
        "seqkit stats --all --tabular -j {threads} {input.reads:q} > {output.table:q} 2> {log:q}"
