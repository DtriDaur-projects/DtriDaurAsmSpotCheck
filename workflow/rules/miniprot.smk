localrules: get_dmel
rule get_dmel:
    output:
        faa = "results/miniprot/dmel_peptides.faa.gz",
    shell:
        """
        wget -O {output} https://s3ftp.flybase.org/genomes/Drosophila_melanogaster/dmel_r6.67_FB2026_01/fasta/dmel-all-translation-r6.67.fasta.gz
        """

rule rename_dmel:
    """
    rename by peptide symbol for easy parsing later & deduplicate identical transcript products
    """
    input:
        faa = rules.get_dmel.output.faa,
    output:
        faa = "results/miniprot/dmel_peptides.rename-dedup.faa",
    resources:
        runtime=6,
        mem_mb=6000,
        cpus_per_task=1
    shell:
        """
        seqkit fx2tab -i -l --id-regexp "name=([^,;]+)" {input.faa} | seqkit tab2fx | tr ':' '-' | seqkit rmdup -s -P  > {output.faa}
        """

rule miniprot:
    input:
        fa = rules.combine_and_index_multipart_asms.output.fa,
        peps = rules.rename_dmel.output.faa,
    output:
        gff3 = "results/miniprot/{species}.{assembly}.miniprot.gff3",
    resources:
        runtime=120,
        mem_mb=128000,
        cpus_per_task=4
    threads:
        4
    log:
        "results/logs/miniprot/{species}-{assembly}.log"
    shell:
        """
        miniprot --gff -G 500000 -t {threads} {input.fa} {input.peps} > {output.gff3} 2> {log}
        """

rule gffread_cluster:
    """
    This is used to deduplicate redundant hits with compatible exon structures (ie same gene/pseudogene, from different/similar queries)
    The results of the locus-based clustering are used in next script to get the single best alignment per cluster
    """
    input:
        gffs = rules.miniprot.output.gff3
    output:
        gff3 = "results/miniprot/{species}.{assembly}.clustered-hits.gff3",
        dupinfo = "results/miniprot/{species}.{assembly}.clustered-hits.dupinfo.tsv",
    resources:
        mem_mb=10000,
        cpus_per_task=1,
        runtime=10,
    shell:
        """
        gffread <(cat {input.gffs} | grep -v "##PAF") -d {output.dupinfo} --cluster-only -o {output.gff3}
        """

rule get_representative_miniprot_hit:
    input:
        cl = rules.gffread_cluster.output.gff3,
        mp = rules.miniprot.output.gff3
    output:
        clustering = "results/miniprot/{species}.{assembly}.clustered-hits.lookup.tsv",
        representative = "results/miniprot/{species}.{assembly}.clustered-hits.representative.tsv",
        gff3 = "results/miniprot/{species}.{assembly}.clustered-hits.representative.gff3",
    resources:
        mem_mb=24000,
        cpus_per_task=1,
        runtime=20,
    script:
        "../scripts/get_representative_miniprot_hit.R"
