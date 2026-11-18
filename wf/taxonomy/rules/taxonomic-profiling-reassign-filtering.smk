rule taxonomic_profiling_reassign_filtering:
    wildcard_constraints:
        indata="prefilter|standard|raw",
    input:
        bowtie2_bam_dedup=config["rdir"]
        + "/taxonomic-profiling-mapping/"
        + "{indata}"
        + "/k{tp_bowtie2_k}"
        + "/{smp}.dedup.bam",
    output:
        bowtie2_bam_dedup_reassigned=(
            config["rdir"]
            + "/taxonomic-profiling-reassign-filtering/"
            + "{indata}"
            + "/k{tp_bowtie2_k}"
            + "/{read_ani}"
            + "/{smp}.dedup.reassigned.bam"
        ),
        bowtie2_bam_dedup_filt=(
            config["rdir"]
            + "/taxonomic-profiling-reassign-filtering/"
            + "{indata}"
            + "/k{tp_bowtie2_k}"
            + "/{read_ani}"
            + "/{smp}.dedup.filtered.bam"
        ),
        bowtie2_bam_dedup_filt_name=(
            config["rdir"]
            + "/taxonomic-profiling-reassign-filtering/"
            + "{indata}"
            + "/k{tp_bowtie2_k}"
            + "/{read_ani}"
            + "/{smp}.dedup.filtered.n.bam"
        ),
        tp_stats=config["rdir"]
        + "/taxonomic-profiling-reassign-filtering/"
        + "{indata}"
        + "/k{tp_bowtie2_k}"
        + "/{read_ani}"
        + "/{smp}.dedup_stats.tsv.gz",
        tp_stats_filt=(
            config["rdir"]
            + "/taxonomic-profiling-reassign-filtering/"
            + "{indata}"
            + "/k{tp_bowtie2_k}"
            + "/{read_ani}"
            + "/{smp}.dedup_stats-filtered.tsv.gz"
        ),
        tp_stats_lca_summary=(
            config["rdir"]
            + "/taxonomic-profiling-reassign-filtering/"
            + "{indata}"
            + "/k{tp_bowtie2_k}"
            + "/{read_ani}"
            + "/{smp}.dedup_lca-summary.tsv.gz"
        ),
    threads: config.get("tp_reassign_threads", 12)
    params:
        filter_bam_bin=config.get("filter_bam_bin", "filterBAM"),
        bowtie2_bam_dedup=config.get("rdir")
        + "/taxonomic-profiling-reassign-filtering/{indata}/k{tp_bowtie2_k}/{read_ani}/{smp}.dedup.bam",
        tp_filter_sort_mem=config.get("tp_filter_sort_mem", "8G"),
        tp_filter_nreads=config.get("tp_filter_reassign_nreads", 3),
        tp_filter_read_ani="{read_ani}",
        tp_reassign_read_ani=config.get("tp_reassign_read_ani", 92),
        tp_n_iters=config.get("tp_reassign_n_iters", 0),
        tp_filter_entropy=config.get("tp_reassign_filter_entropy", 0.6),
        tp_sizes=config["tp_sizes"],
        tp_norm_scale=config.get("tp_norm_scale", 1000000),
        tp_extra=config["tp_extra"],
        tp_names=config.get("tp_names"),
        tp_nodes=config.get("tp_nodes"),
        tp_acc2taxid=config.get("tp_acc2tax"),
        tp_lca_rank=config.get("tp_lca_rank", "genus"),
        label="{smp}",
        samtools_bin=config.get("samtools_bin", "samtools"),
        profiling_data_input="{indata}",
        rdir=config.get("rdir")
        + "/taxonomic-profiling-reassign-filtering/{indata}/k{tp_bowtie2_k}/{read_ani}",
        wdir=config.get("wdir"),
    log:
        config["rdir"]
        + "/logs/taxonomic-profiling-reassign-filtering/{indata}/k{tp_bowtie2_k}/{read_ani}/{smp}.taxonomic-profiling.log",
    benchmark:
        (
            config["rdir"]
            + "/benchmarks/taxonomic-profiling-reassign-filtering/{indata}/k{tp_bowtie2_k}/{read_ani}/{smp}.taxonomic-profiling.bmk"
        )
    conda:
        "../envs/bam-filter-reassign.yaml"
    message:
        """--- High-res taxonomic profiling."""
    shell:
        """
        set -x
        set +e
        cd {params.rdir} || {{ echo "Cannot change dir"; exit 1; }}

        if [[ -f  {params.bowtie2_bam_dedup}.bai ]]; then
            rm -rf  {params.bowtie2_bam_dedup}.bai
        fi

        # Filter mapping file
        ln -sf {input.bowtie2_bam_dedup} {params.bowtie2_bam_dedup}
        # Reassign step
        {params.filter_bam_bin} reassign \
            -r {params.tp_sizes} \
            --bam {params.bowtie2_bam_dedup} \
            -t {threads} \
            -i {params.tp_n_iters} \
            -A {params.tp_reassign_read_ani} \
            -m {params.tp_filter_sort_mem} \
            -o {output.bowtie2_bam_dedup_reassigned} \
            -n {params.tp_filter_nreads}
        # Filter step
        {params.filter_bam_bin} filter \
            -r {params.tp_sizes} \
            -e {params.tp_filter_entropy} \
            -m {params.tp_filter_sort_mem} \
            -t {threads} \
            -n {params.tp_filter_nreads} \
            -A {params.tp_reassign_read_ani} \
            -a {params.tp_filter_read_ani} \
            --bam {output.bowtie2_bam_dedup_reassigned} \
            --stats {output.tp_stats} \
            --stats-filtered {output.tp_stats_filt} \
            --bam-filtered {output.bowtie2_bam_dedup_filt}
        errorcode=$?
        if [[ ! -s {output.bowtie2_bam_dedup_filt} ]] || [[ $errorcode -eq 1 ]]; then
            echo "No references passed the filters"
            touch {output.bowtie2_bam_dedup_filt}
            touch {output.tp_stats}
            touch {output.tp_stats_filt}
            touch {output.tp_stats_lca_summary}
            exit 0
        fi
        # LCA step
        {params.filter_bam_bin} lca \
            -r {params.tp_sizes} \
            -m {params.tp_filter_sort_mem} \
            -t {threads} \
            --names {params.tp_names} \
            --nodes {params.tp_nodes} \
            --acc2taxid {params.tp_acc2taxid} \
            --bam {output.bowtie2_bam_dedup_filt} \
            --lca-summary {output.tp_stats_lca_summary} \
            --lca-rank genus \
            --stats {output.tp_stats_filt}

        {params.samtools_bin} sort -n -@ {threads} -m {params.tp_filter_sort_mem} -o {output.bowtie2_bam_dedup_filt_name} {output.bowtie2_bam_dedup_filt}

        cd {params.wdir} || {{ echo "Cannot change dir"; exit 1; }}
        """
