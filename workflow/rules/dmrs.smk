# Identify and annotate DMRs using methylKit
# -----------------------------------------------------
rule identify_dmrs:
    input:
        cpgot=expand(
            "results/bismark/{sample}/CpG_OT_{sample}.deduplicated.txt.gz",
            sample=SAMPLES,
        ),
        cpgob=expand(
            "results/bismark/{sample}/CpG_OB_{sample}.deduplicated.txt.gz",
            sample=SAMPLES,
        ),
    output:
        hypo="results/dmrs/hypomethylated_DMRs.bed",
        hyper="results/dmrs/hypermethylated_DMRs.bed",
        meth_tiles="results/dmrs/all_methylation_tiles.rds",
        diff_tiles="results/dmrs/differential_methylation_tiles.rds",
        sign_diff_tiles="results/dmrs/significant_differential_methylation_tiles.rds",
    params:
        samples=SAMPLES,
        tile_size=config["DMR"]["tile_size"],
        step_size=config["DMR"]["step_size"],
        min_per_group=config["DMR"]["min_per_group"],
        ref_cond=config["DMR"]["reference_condition"],
        difference_threshold=config["DMR"]["difference_threshold"],
        qvalue_threshold=config["DMR"]["qvalue_threshold"],
    log:
        "logs/dmrs/identify_dmrs.log",
    threads: 32
    resources:
        runtime=120,
        mem_mb=96000,
    conda:
        "../envs/R.yaml"
    script:
        "../scripts/dmr.R"


# Merge contiguous/overlapping DMR tiles into single regions (no stats)
# -----------------------------------------------------
rule merge_dmrs:
    input:
        hypo="results/dmrs/hypomethylated_DMRs.bed",
        hyper="results/dmrs/hypermethylated_DMRs.bed",
    output:
        hypo="results/dmrs/hypomethylated_DMRs_merged.bed",
        hyper="results/dmrs/hypermethylated_DMRs_merged.bed",
    log:
        "logs/dmrs/merge_dmrs.log",
    threads: 1
    resources:
        runtime=15,
        mem_mb=4000,
    conda:
        "../envs/deeptools.yaml"
    shell:
        # bedtools merge joins overlapping and bookended intervals by default;
        # hyper and hypo are merged separately so they are never joined
        "(sort -k1,1 -k2,2n {input.hypo} | bedtools merge -i - > {output.hypo} && "
        "sort -k1,1 -k2,2n {input.hyper} | bedtools merge -i - > {output.hyper}) "
        "2> {log}"


# Annotate DMRs using ChIPseeker
# -----------------------------------------------------
rule annotate_dmrs:
    input:
        hypo="results/dmrs/hypomethylated_DMRs.bed",
        hyper="results/dmrs/hypermethylated_DMRs.bed",
        diff_tiles="results/dmrs/differential_methylation_tiles.rds",
    output:
        hypo="results/dmrs/hypomethylated_DMRs_annotated.tab",
        hyper="results/dmrs/hypermethylated_DMRs_annotated.tab",
        distance="results/plots/dmrs/DMR_distance_to_TSS.pdf",
        distribution="results/plots/dmrs/DMR_genomic_distribution.pdf",
        volcano="results/plots/dmrs/DMR_volcano.pdf",
    params:
        difference_threshold=config["DMR"]["difference_threshold"],
        qvalue_threshold=config["DMR"]["qvalue_threshold"],
    log:
        "logs/dmrs/annotate_dmrs.log",
    threads: 4
    resources:
        runtime=60,
        mem_mb=12000,
    conda:
        "../envs/R.yaml"
    script:
        "../scripts/annotate_dmrs.R"
