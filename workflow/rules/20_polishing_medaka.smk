import shlex

polishing_tool = select_tool(
    config.get("polishing", {}).get("tool", "medaka"), "medaka"
)
medaka_settings = config.get("polishing", {}).get("medaka", {})
medaka_results = results_per_sample_dir / "{sample}" / "3_medaka_polishing"
medaka_work = temp_dir / "{sample}" / "medaka"


rule medaka_polish:
    input:
        draft=rules.autocycler_combine.output.fasta,
        reads=get_autocycler_reads,
    output:
        fasta=ensure(str(medaka_work / "consensus.fasta"), non_empty=True),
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


# Medaka keeps only the contig names. This adds the depth and circularity that Autocycler wrote
# into the FASTA headers, together with the new contig lengths.
rule restore_contig_headers:
    input:
        draft=rules.autocycler_combine.output.fasta,
        polished=rules.medaka_polish.output.fasta,
    output:
        fasta=ensure(str(medaka_results / "medaka_assembly.fasta"), non_empty=True),
    log:
        str(medaka_results / "restore_contig_headers.log"),
    conda:
        "../envs/read_qc.yaml"
    shell:
        r"""
        seqkit fx2tab {input.polished:q} 2> {log:q} \
            | awk -F '\t' '
                NR == FNR {{
                    if (/^>/) {{
                        name = details = substr($0, 2)
                        sub(/ .*/, "", name)
                        sub(/^[^ ]+ */, "", details); sub(/length=[0-9]+ */, "", details)
                        header[name] = details
                    }}
                    next
                }}
                {{print ">" $1 " length=" length($2) (header[$1] ? " " header[$1] : ""); print $2}}
            ' {input.draft:q} - > {output.fasta:q} 2>> {log:q}
        """


# Contigs can share repeats. Secondary alignments make sure that each contig is also aligned to
# its own unpolished version.
rule map_polished_to_consensus:
    input:
        draft=rules.autocycler_combine.output.fasta,
        polished=rules.restore_contig_headers.output.fasta,
    output:
        paf=str(medaka_work / "polished_to_consensus.paf"),
    log:
        str(medaka_results / "map_polished_to_consensus.log"),
    conda:
        "../envs/autocycler.yaml"
    threads: 2
    shell:
        "minimap2 -c -x asm5 --cs -N 50 -p 0.5 -t {threads} {input.draft:q} {input.polished:q} "
        "> {output.paf:q} 2> {log:q}"


# Large or clustered changes are a sign that Medaka replaced sequence instead of correcting
# single errors. They are listed and reported as a warning. The polished assembly is still used.
rule check_medaka_changes:
    input:
        draft=rules.autocycler_combine.output.fasta,
        polished=rules.restore_contig_headers.output.fasta,
        paf=rules.map_polished_to_consensus.output.paf,
        script=workflow.source_path("../scripts/medaka_changes.py"),
    output:
        table=str(medaka_results / "medaka_changes.tsv"),
    log:
        str(medaka_results / "check_medaka_changes.log"),
    conda:
        "../envs/read_qc.yaml"
    params:
        min_indel=int(quality_check.get("medaka_indel_bp", 50)),
        min_changes=int(quality_check.get("medaka_clustered_changes", 10)),
    shell:
        "python {input.script:q} --draft {input.draft:q} --polished {input.polished:q} --paf {input.paf:q} "
        "--min-indel {params.min_indel} --min-changes {params.min_changes} > {output.table:q} 2> {log:q}"
