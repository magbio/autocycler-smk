# Remove the DNA control strand (DCS) of Oxford Nanopore from the assembly.
# DCS is a 3.6 kb fragment of phage lambda that some library kits add as a positive control.
# Adapted from https://gitlab.com/FLI_Bioinfo/nanobacta (BSD-3-Clause).
dcs_settings = config.get("dcs_removal", {})
dcs_tool = select_tool(dcs_settings.get("tool", "minimap2"), "minimap2")
dcs_results = results_per_sample_dir / "{sample}" / "4_dcs_removal"
polished_fasta = (
    rules.medaka_polish.output.fasta
    if polishing_tool == "medaka"
    else rules.autocycler_combine.output.fasta
)


rule map_contigs_to_dcs:
    input:
        fasta=polished_fasta,
        dcs=workflow.source_path("../resources/DCS.fasta"),
    output:
        paf=str(dcs_results / "dcs_alignments.paf"),
    log:
        str(dcs_results / "minimap2.log"),
    conda:
        "../envs/autocycler.yaml"
    shell:
        "minimap2 -x asm5 --secondary=no -t {threads} {input.dcs:q} {input.fasta:q} "
        "> {output.paf:q} 2> {log:q}"


# The share of DCS in the whole contig decides, not the contig length. This also finds contigs
# with several DCS copies, and keeps chromosomes or plasmids that contain a lambda-like region.
rule remove_dcs_contigs:
    input:
        fasta=polished_fasta,
        paf=rules.map_contigs_to_dcs.output.paf,
    output:
        names=str(dcs_results / "dcs_contigs.txt"),
        dcs=str(dcs_results / "dcs_contigs.fasta"),
        fasta=ensure(str(dcs_results / "assembly_without_dcs.fasta"), non_empty=True),
    log:
        str(dcs_results / "seqkit.log"),
    conda:
        "../envs/read_qc.yaml"
    params:
        min_percent=float(dcs_settings.get("min_dcs_percent", 50)),
    shell:
        """
        awk -F '\t' -v min={params.min_percent} \
            '{{size[$1] = $2; dcs[$1] += $4 - $3}}
            END {{for (contig in dcs) if (100 * dcs[contig] >= min * size[contig]) print contig}}' \
            {input.paf:q} > {output.names:q}
        seqkit grep -w 0 -f {output.names:q} {input.fasta:q} -o {output.dcs:q} 2> {log:q}
        seqkit grep -w 0 -v -f {output.names:q} {input.fasta:q} -o {output.fasta:q} 2>> {log:q}
        """
