rule get_non_muller_seqs:
    input:
        rules.combine_erroneously_purged_and_scaffolded.output.fa
    output:
        non_muller = "results/whokaryote/split_genome/{species}.non_muller.fa",
        muller = "results/whokaryote/split_genome/{species}.muller.fa"
    shell:
        """
        seqkit grep -v -r -n -p Muller {input} > {output.non_muller}
        seqkit grep -r -n -p Muller {input} > {output.muller}
        """

rule whokaryote:
    input:
        non_muller = rules.get_non_muller_seqs.output.non_muller,
        muller = rules.get_non_muller_seqs.output.muller,
    output:
        odir = "results/whokaryote/out/{species}"
        fa = "results/whokaryote/{species}_genome.addback.euk.fa"
    resources:
        mem_mb=32000,
        runtime=120,
        cpus_per_task=24,
    shell:
        """
        whokaryote.py --contigs {input} --outdir {output.odir} --f
        cp {input.muller} {output.fa}
        cat {output.odir}/eukaryotes.fasta >> {output.fa}
        samtools faidx {output.fa}
        """