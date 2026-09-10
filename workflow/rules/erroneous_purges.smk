rule get_potential_erroneous_purges:
    input:
        scaffolded = "results/miniprot/{species}.scaffolded.clustered-hits.representative.gff3",
        comparison = "results/miniprot/{species}.{assembly}.clustered-hits.representative.gff3",
    output:
        png = "results/erroneous_purges/{species}.{assembly}.png",
        tsv = "results/erroneous_purges/{species}.{assembly}.tsv",
        patterns = "results/erroneous_purges/{species}.{assembly}.erroneously-purged.patterns.txt",
    resources:
        mem_mb=8000,
        cpus_per_task=1,
        runtime=10,
    script:
        "../scripts/get_potential_erroneous_purges.R"


rule extract_erroneously_purged:
    input:
        patterns = rules.get_potential_erroneous_purges.output.patterns,
        fa = rules.combine_and_index_multipart_asms.output.fa,
    output:
        fa = "results/erroneous_purges/{species}.{assembly}.erroneously-purged.fasta",
    shell:
        """
        seqkit grep -f {input.patterns} {input.fa} > {output.fa}
        """

rule combine_erroneously_purged_per_species:
    input:
        y = lambda wc: collect(rules.extract_erroneously_purged.output.fa,species=wc.species,assembly=["purged_y_1","purged_y_f"]),
        non_y = lambda wc: collect(rules.extract_erroneously_purged.output.fa,species=wc.species,assembly=["purged_non_y_1","purged_non_y_f"]),
    output:
        fa = "results/erroneous_purges/{species}.all.erroneously-purged.fasta",
    shell:
        """
        seqkit replace -p "^" -r "Y_" {input.y} > {output.fa}
        cat {input.non_y} >> {output.fa}
        """

# rule minigraph_erroneously_purged_vs_scaffolded:
#     input:
#         scaffolded = lambda wc: collect(rules.combine_and_index_multipart_asms.output.fa,species=wc.species,assembly="scaffolded"),
#         purged = rules.combine_erroneously_purged_per_species.output.fa,
#     resources:
#         mem_mb=64000,
#         cpus_per_task=12,
#         runtime=10,
#     threads:
#         12
#     output:
#         gfa = "results/erroneous_purges/{species}.all.erroneously-purged.vs_scaffolded.gfa",
#     shell:
#         """
#         minigraph -cxggs -N1 -t{threads} {input.scaffolded} {input.purged} > {output.gfa}
#         """

rule minimap2_erroneously_purged_vs_scaffolded:
    input:
        scaffolded = lambda wc: collect(rules.combine_and_index_multipart_asms.output.fa,species=wc.species,assembly="scaffolded"),
        purged = rules.combine_erroneously_purged_per_species.output.fa,
    resources:
        mem_mb=64000,
        cpus_per_task=12,
        runtime=10,
    threads:
        12
    output:
        paf = "results/erroneous_purges/{species}.all.erroneously-purged.vs_scaffolded.paf",
    shell:
        """
        minimap2 -cxasm20 -N 1 -t{threads} {input.scaffolded} {input.purged} > {output.paf}
        """
