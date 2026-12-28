rule final_autocycler_assembly:
    input:
        fasta=rules.filter_low_coverage_contigs.output.fasta,
        medaka_changes=(
            rules.check_medaka_changes.output.table
            if polishing_tool == "medaka"
            else []
        ),
    output:
        ensure(str(assembly_dir_all / "{sample}.fasta"), non_empty=True),
    log:
        str(autocycler_logs / "final_assembly.log"),
    conda:
        "../envs/autocycler.yaml"
    shell:
        "cp -- {input.fasta:q} {output:q} 2> {log:q}"


# The command-line wrapper sets run_id and reads this file to report the sample status.
if run_id:

    rule record_sample_completion:
        input:
            fasta=rules.final_autocycler_assembly.output,
            consensus=rules.autocycler_combine.output.fasta,
        output:
            ensure(str(completion_file), non_empty=True),
        log:
            str(autocycler_logs / "completion.log"),
        conda:
            "../envs/autocycler.yaml"
        params:
            run_id=run_id,
        shell:
            "test -s {input.fasta:q} && test -s {input.consensus:q} && "
            "printf '%s\\n' {params.run_id:q} > {output:q} 2> {log:q}"
