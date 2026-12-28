# Remove contigs from the polished assembly in three steps: ONT control strand, length and coverage.
# The control strand and coverage steps are adapted from https://gitlab.com/FLI_Bioinfo/nanobacta
# (BSD-3-Clause).
dcs_settings = config.get("dcs_removal", {})
dcs_tool = select_tool(dcs_settings.get("tool", "minimap2"), "minimap2")
contig_filter = config.get("contig_filter", {})
min_contig_length = int(contig_filter.get("min_length", 1000))
contig_filter_results = results_per_sample_dir / "{sample}" / "4_contig_filter"
contig_filter_logs = contig_filter_results / "logs"
polished_fasta = (
    rules.restore_contig_headers.output.fasta
    if polishing_tool == "medaka"
    else rules.autocycler_combine.output.fasta
)


# The DNA control strand (DCS) is a 3.6 kb fragment of phage lambda that some library kits add
# as a positive control.
rule map_contigs_to_dcs:
    input:
        fasta=polished_fasta,
        dcs=workflow.source_path("../resources/DCS.fasta"),
    output:
        paf=str(contig_filter_results / "dcs_alignments.paf"),
    log:
        str(contig_filter_logs / "map_contigs_to_dcs.log"),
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
        names=str(contig_filter_results / "dcs_contigs.txt"),
        dcs=str(contig_filter_results / "dcs_contigs.fasta"),
        fasta=temp(
            ensure(
                str(contig_filter_results / "assembly_without_dcs.fasta"),
                non_empty=True,
            )
        ),
    log:
        str(contig_filter_logs / "remove_dcs_contigs.log"),
    conda:
        "../envs/read_qc.yaml"
    params:
        min_percent=float(dcs_settings.get("min_dcs_percent", 50)),
    shell:
        r"""
        awk -F '\t' -v min={params.min_percent} \
            '{{size[$1] = $2; dcs[$1] += $4 - $3}}
            END {{for (contig in dcs) if (100 * dcs[contig] >= min * size[contig]) print contig}}' \
            {input.paf:q} > {output.names:q}
        seqkit grep -w 0 -f {output.names:q} {input.fasta:q} -o {output.dcs:q} 2> {log:q}
        seqkit grep -w 0 -v -f {output.names:q} {input.fasta:q} -o {output.fasta:q} 2>> {log:q}
        """


dcs_free_fasta = (
    rules.remove_dcs_contigs.output.fasta if dcs_tool == "minimap2" else polished_fasta
)


rule filter_short_contigs:
    input:
        fasta=dcs_free_fasta,
    output:
        short=str(contig_filter_results / "short_contigs.fasta"),
        fasta=temp(
            ensure(
                str(contig_filter_results / "assembly_without_short.fasta"),
                non_empty=True,
            )
        ),
    log:
        str(contig_filter_logs / "filter_short_contigs.log"),
    conda:
        "../envs/read_qc.yaml"
    params:
        min_length=min_contig_length,
        max_short=min_contig_length - 1,
    shell:
        """
        seqkit seq -w 0 -M {params.max_short} {input.fasta:q} -o {output.short:q} 2> {log:q}
        seqkit seq -w 0 -m {params.min_length} {input.fasta:q} -o {output.fasta:q} 2>> {log:q}
        """


long_contigs_fasta = (
    rules.filter_short_contigs.output.fasta if min_contig_length > 0 else dcs_free_fasta
)


# Uses the prepared reads from which Autocycler draws the subsets for the assemblers.
rule map_reads_to_contigs:
    input:
        fasta=long_contigs_fasta,
        reads=get_autocycler_reads,
    output:
        bam=temp(str(temp_dir / "{sample}" / "reads_to_contigs.bam")),
    log:
        str(contig_filter_logs / "map_reads_to_contigs.log"),
    conda:
        "../envs/autocycler.yaml"
    threads: autocycler_threads
    shell:
        "minimap2 -a -x map-ont --secondary=no -t {threads} {input.fasta:q} {input.reads:q} 2> {log:q} "
        "| samtools sort -@ {threads} -o {output.bam:q} - 2>> {log:q}"


# The sample mean is weighted by contig length.
rule calculate_coverage:
    input:
        bam=rules.map_reads_to_contigs.output.bam,
    output:
        contigs=str(contig_filter_results / "coverage_per_contig.tsv"),
        sample=str(contig_filter_results / "coverage_sample.tsv"),
    log:
        str(contig_filter_logs / "calculate_coverage.log"),
    conda:
        "../envs/autocycler.yaml"
    shell:
        r"""
        samtools coverage {input.bam:q} 2> {log:q} \
            | awk -F '\t' -v OFS='\t' -v sample={wildcards.sample:q} \
                'NR == 1 {{print "sample", "contig", "length", "reads", "covered_pct", "mean_coverage"}}
                NR > 1 {{print sample, $1, $3, $4, $6, $7}}' > {output.contigs:q}
        awk -F '\t' -v OFS='\t' \
            'NR > 1 {{sample = $1; bases += $3 * $6; size += $3}}
            END {{print "sample", "mean_coverage"; print sample, sprintf("%.2f", bases / size)}}' \
            {output.contigs:q} > {output.sample:q}
        """


rule filter_low_coverage_contigs:
    input:
        fasta=long_contigs_fasta,
        coverage=rules.calculate_coverage.output.contigs,
    output:
        names=str(contig_filter_results / "low_coverage_contigs.txt"),
        low=str(contig_filter_results / "low_coverage_contigs.fasta"),
        fasta=temp(
            ensure(
                str(contig_filter_results / "assembly_filtered.fasta"), non_empty=True
            )
        ),
    log:
        str(contig_filter_logs / "filter_low_coverage_contigs.log"),
    conda:
        "../envs/read_qc.yaml"
    params:
        min_coverage=float(contig_filter.get("min_coverage", 10)),
    shell:
        r"""
        awk -F '\t' -v min={params.min_coverage} 'NR > 1 && $6 < min {{print $2}}' \
            {input.coverage:q} > {output.names:q}
        seqkit grep -w 0 -f {output.names:q} {input.fasta:q} -o {output.low:q} 2> {log:q}
        seqkit grep -w 0 -v -f {output.names:q} {input.fasta:q} -o {output.fasta:q} 2>> {log:q}
        """
