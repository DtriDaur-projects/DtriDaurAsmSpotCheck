rule quast_lg:
    input:
        final = rules.combine_erroneously_purged_and_scaffolded.output.fa,
        final_fai = rules.combine_erroneously_purged_and_scaffolded.output.fai,
        primary_old = lambda wc: config.get("PRIOR_ASSEMBLIES_FOR_QUAST").get(wc.species).get("primary"),
        hap1_old = lambda wc: config.get("PRIOR_ASSEMBLIES_FOR_QUAST").get(wc.species).get("hap1"),
        hap2_old = lambda wc: config.get("PRIOR_ASSEMBLIES_FOR_QUAST").get(wc.species).get("hap2"),
        pacbio = lambda wc: config.get("hifi").get(wc.species),
        ref = lambda wc: config.get("PRIOR_ASSEMBLIES_FOR_QUAST").get(wc.species).get("ref"),
    output:
        odir = directory("results/quast-lg/{species}"),
    threads: 48
    resources:
        runtime=840,
        mem_mb=128000,
        cpus_per_task=48
    shell:
        """
        quast-lg.py \
            --labels final,ref,primary_old,hap1_old,hap2_old \
            -r {input.ref} \
            --k-mer-stats \
            --pacbio {input.pacbio} \
            -o {output.odir} \
            -t {threads}  $(realpath {input.final}) \
            $(realpath {input.ref}) \
            $(realpath {input.primary_old}) $(realpath {input.hap1_old}) $(realpath {input.hap2_old})
        """