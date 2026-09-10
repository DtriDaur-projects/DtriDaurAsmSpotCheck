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
        odir = directory("results/whokaryote/out/{species}"),
        fa = "results/whokaryote/{species}_genome.addback.euk.fa"
    resources:
        mem_mb=12000,
        runtime=20,
        cpus_per_task=2,
    shell:
        """
        pixi run -e whokaryote whokaryote.py --contigs {input.non_muller} --outdir {output.odir} --f
        cp {input.muller} {output.fa}
        cat {output.odir}/eukaryotes.fasta >> {output.fa}
        """

rule faidx_whokaryote:
    input:
        rules.whokaryote.output.fa,
    output:
        rules.whokaryote.output.fa + ".fai",
    shell:
        "samtools faidx {input}"

rule get_non_prok:
    input:
        fa = rules.combine_erroneously_purged_and_scaffolded.output.fa,
        whok = rules.whokaryote.output.odir,
    output:
        fa = "results/final/{species}_genome.fa",
        fai = "results/final/{species}_genome.fa.fai",
    shell:
        """
        seqkit grep -v -n -f {input.whok}/prokaryote_contig_headers.txt {input.fa} > {output.fa}
        samtools faidx {output.fa}
        """
    