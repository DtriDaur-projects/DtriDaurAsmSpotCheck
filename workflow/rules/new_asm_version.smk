localrules: combine_erroneously_purged_and_scaffolded
rule combine_erroneously_purged_and_scaffolded:
    input:
        scaffolded = lambda wc: collect(rules.combine_and_index_multipart_asms.output.fa,species=wc.species,assembly="scaffolded"),
        purged = rules.combine_erroneously_purged_per_species.output.fa,
    output:
        fa = "results/addback/{species}_genome.addback.fasta",
        fai = "results/addback/{species}_genome.addback.fasta.fai",
    shell:
        """
        cat {input} > {output.fa}
        samtools faidx {output.fa}
        """