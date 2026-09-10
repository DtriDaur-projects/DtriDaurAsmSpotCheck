rule combine_and_index_multipart_asms:
    input:
        fas = lambda wc: config.get("assemblies").get(wc.species).get(wc.assembly)
    output:
        fa = "results/input_assemblies/{species}.{assembly}.fasta",
        fai = "results/input_assemblies/{species}.{assembly}.fasta.fai",
    resources:
        runtime=10,
        mem_mb=12000,
        cpus_per_task=1
    shell:
        """
        cat {input.fas} > {output.fa}
        samtools faidx {output.fa}
        """


