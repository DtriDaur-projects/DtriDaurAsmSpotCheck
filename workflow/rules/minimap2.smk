rule minimap2:
    input:
        fqs = lambda wc: config.get(wc.library).get(wc.species),
        ref = rules.combine_erroneously_purged_and_scaffolded.output.fa,
    output:
        sam = temp("results/minimap2/{species}.{library}.addback.sam"),
        bam = temp("results/minimap2/{species}.{library}.addback.bam"),
        bai = temp("results/minimap2/{species}.{library}.addback.bam.bai")
    resources:
        mem_mb=32000,
        runtime=120,
        cpus_per_task=24,
    threads: 24
    params:
        args = lambda wc: config.get("mm2_args").get(wc.library)
    shell:
        """
        minimap2 -t {threads} -a {params.args} {input.ref} {input.fqs} > {output.sam}
        samtools sort -@ {threads} -o {output.bam} {output.sam}
        samtools index {output.bam}
        """

rule mosdepth_for_mf_coverage:
    input:
        bam = rules.minimap2.output.bam,
        bai = rules.minimap2.output.bam + ".bai",
    output:
        global_dist = "results/mosdepth-mf/{species}.{library}.mosdepth.global.dist.txt",
        summary = "results/mosdepth-mf/{species}.{library}.mosdepth.summary.txt",
        bed = "results/mosdepth-mf/{species}.{library}.regions.bed.gz",
        csi = "results/mosdepth-mf/{species}.{library}.regions.bed.gz.csi",
        #pbbed = "results/mosdepth-mf/{species}.{library}.per-base.bed.gz",
        #pbcsi = "results/mosdepth-mf/{species}.{library}.per-base.bed.gz.csi",
    params:
        pfx = "results/mosdepth-mf/{species}.{library}",# $(dirname {output.bed})/$(basename {output.bed} .quantized.bed)
        q = 60
    log:
        "results/logs/mosdepth-mf/{species}.{library}.log"
    resources:
        runtime=30,
        mem_mb=24000,
        cpus_per_task=16
    shell:
        """
        mosdepth -Q {params.q} -n --by 1000 -t {threads} {params.pfx} {input.bam} 2> {log}
        """