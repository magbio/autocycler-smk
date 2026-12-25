import shlex

polishing_tool = select_tool(
    config.get("polishing", {}).get("tool", "medaka"), "medaka"
)
medaka_settings = config.get("polishing", {}).get("medaka", {})
medaka_results = results_per_sample_dir / "{sample}" / "3_medaka_polishing"


rule medaka_polish:
    input:
        draft=rules.autocycler_combine.output.fasta,
        reads=get_autocycler_reads,
    output:
        fasta=ensure(str(medaka_results / "medaka_assembly.fasta"), non_empty=True),
    log:
        str(medaka_results / "medaka.log"),
    conda:
        "../envs/medaka.yaml"
    threads: int(medaka_settings.get("threads", 4))
    params:
        work=sample_work_dir,
        launcher=pixi_environment("medaka"),
        model=medaka_settings.get("model", "r1041_e82_400bps_bacterial_methylation"),
        extra_args=shlex.split(medaka_settings.get("args", "")),
    shell:
        """
        work=$(mktemp -d -- {params.work:q}/medaka.XXXXXX)
        {params.launcher:q} medaka_consensus -i {input.reads:q} -d {input.draft:q} -o "$work/polish" \
            -t {threads} -m {params.model:q} {params.extra_args:q} >{log:q} 2>&1
        cp -- "$work/polish/consensus.fasta" {output.fasta:q}
        """
