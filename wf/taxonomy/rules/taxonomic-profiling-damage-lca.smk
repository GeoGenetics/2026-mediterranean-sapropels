rule taxonomic_profiling_damage_lca:
    input:
        bam=config["rdir"]
        + "/taxonomic-profiling-reassign-filtering/"
        + "{indata}"
        + "/k{tp_bowtie2_k}"
        + "/{read_ani}"
        + "/{smp}.dedup.filtered.n.bam",
    output:
        ngsdmg_lca_rlens=(
            config["rdir"]
            + "/taxonomic-profiling-reassign-damage-lca/"
            + "{indata}"
            + "/k{tp_bowtie2_k}"
            + "/{read_ani}"
            + "/{smp}.rlens.gz"
        ),
        ngsdmg_lca_bdamage=(
            config["rdir"]
            + "/taxonomic-profiling-reassign-damage-lca/"
            + "{indata}"
            + "/k{tp_bowtie2_k}"
            + "/{read_ani}"
            + "/{smp}.bdamage.gz"
        ),
        ngsdmg_lca_stat=(
            config["rdir"]
            + "/taxonomic-profiling-reassign-damage-lca/"
            + "{indata}"
            + "/k{tp_bowtie2_k}"
            + "/{read_ani}"
            + "/{smp}.lca.stat.gz"
        ),
        ngsdmg_lca_boot=(
            config["rdir"]
            + "/taxonomic-profiling-reassign-damage-lca/"
            + "{indata}"
            + "/k{tp_bowtie2_k}"
            + "/{read_ani}"
            + "/{smp}.boot.stat.gz"
        ),
        ngsdmg_lca_dfit=(
            config["rdir"]
            + "/taxonomic-profiling-reassign-damage-lca/"
            + "{indata}"
            + "/k{tp_bowtie2_k}"
            + "/{read_ani}"
            + "/{smp}.dfit.gz"
        ),
        ngsdmg_lca_aggregate=(
            config["rdir"]
            + "/taxonomic-profiling-reassign-damage-lca/"
            + "{indata}"
            + "/k{tp_bowtie2_k}"
            + "/{read_ani}"
            + "/{smp}.stat.gz"
        ),
        ngsdmg_lca_lca=(
            config["rdir"]
            + "/taxonomic-profiling-reassign-damage-lca/"
            + "{indata}"
            + "/k{tp_bowtie2_k}"
            + "/{read_ani}"
            + "/{smp}.lca.gz"
        ),
    threads: config.get("ngsdmg_threads", 2)
    params:
        ngsdmg_bin=config["ngsdmg_bin"],
        ngsdmg_positions=config.get("ngsdmg_positions", 25),
        ngsdmg_minlen=config.get("ngsdmg_minlen", 30),
        ngsdmg_showfits=config.get("ngsdmg_showfits", 2),
        ngsdmg_nopt=config.get("ngsdmg_nopt", 5),
        ngsdmg_seed=config.get("ngsdmg_seed", 1234),
        ngsdmg_nbootstrap=config.get("ngsdmg_nbootstrap", 20),
        ngsdmg_doboot=config.get("ngsdmg_doboot", 1),
        ngsdmg_lib=config.get("ngsdmg_lib", "ds"),
        names=config["ngsdmg_names"],
        nodes=config["ngsdmg_nodes"],
        acc2tax=config["ngsdmg_acc2tax"],
        fix_ncbi=config.get("ngsdmg_fix_ncbi", 0),
        sim_score_low=config.get("ngsdmg_sim_score_low", 0),
        sim_score_high=config.get("ngsdmg_sim_score_high", 1.0),
        weight_type=config.get("ngsdmg_weight_type", 1),
        edit_dist_max=config.get("ngsdmg_edit_dist_max", 10000),
        edit_dist_min=config.get("ngsdmg_edit_dist_min", 0),
        lca_rank=config.get("ngsdmg_lca_rank", "genus"),
        rdir=config["rdir"]
        + "/taxonomic-profiling-reassign-damage-lca/"
        + "{indata}"
        + "/k{tp_bowtie2_k}"
        + "/{read_ani}",
        ngsdmg_lca_stat=(
            config["rdir"]
            + "/taxonomic-profiling-reassign-damage-lca/"
            + "{indata}"
            + "/k{tp_bowtie2_k}"
            + "/{read_ani}"
            + "/{smp}.stat.gz"
        ),
        wdir=config["wdir"],
        label="{smp}",
    log:
        config["rdir"]
        + "/logs/taxonomic-profiling-reassign-damage-lca/"
        + "{indata}"
        + "/k{tp_bowtie2_k}"
        + "/{read_ani}"
        + "/{smp}.tp-dmg.log",
    benchmark:
        (
            config["rdir"]
            + "/benchmarks/taxonomic-profiling-reassign-damage-lca/"
            + "{indata}"
            + "/k{tp_bowtie2_k}"
            + "/{read_ani}"
            + "/{smp}.tp-dmg.bmk"
        )
    conda:
        "../envs/ngsDMG.yaml"
    message:
        """--- Damage estimation with metaDMG."""
    shell:
        """
        set -x

        cd {params.rdir} || {{ echo "Cannot change dir"; exit 1; }}

        # check if BAM file has size > 0
        if [ ! -s {input.bam} ]; then
            echo "BAM file is empty"
            touch {output.ngsdmg_lca_lca}
            touch {output.ngsdmg_lca_rlens}
            touch {output.ngsdmg_lca_bdamage}
            touch {output.ngsdmg_lca_stat}
            touch {output.ngsdmg_lca_boot}
            touch {output.ngsdmg_lca_dfit}
            touch {output.ngsdmg_lca_aggregate}
            cd {params.wdir} || {{ echo "Cannot change dir"; exit 1; }}
            exit 0
        fi

        {params.ngsdmg_bin} lca \
            --bam {input.bam} \
            --threads {threads} \
            --names {params.names} \
            --nodes {params.nodes} \
            --acc2tax {params.acc2tax} \
            --fix_ncbi {params.fix_ncbi} \
            --how_many {params.ngsdmg_positions} \
            --sim_score_low {params.sim_score_low} \
            --sim_score_high {params.sim_score_high} \
            --weight_type {params.weight_type} \
            --out_prefix {params.label} \
            --edit_dist_min 0 \
            --edit_dist_max {params.edit_dist_max} \
            --lca_rank {params.lca_rank}

        mv {params.ngsdmg_lca_stat} {output.ngsdmg_lca_stat}

        {params.ngsdmg_bin} dfit {output.ngsdmg_lca_bdamage} \
            --names {params.names} \
            --nodes {params.nodes} \
            --showfits {params.ngsdmg_showfits} \
            --nopt {params.ngsdmg_nopt} \
            --seed {params.ngsdmg_seed} \
            --nbootstrap {params.ngsdmg_nbootstrap} \
            --doboot {params.ngsdmg_doboot} \
            --lib {params.ngsdmg_lib} \
            --out_prefix {params.label} \
            --threads {threads}

        {params.ngsdmg_bin} aggregate \
            {output.ngsdmg_lca_bdamage} \
            --lcastat {output.ngsdmg_lca_stat} \
            --names {params.names} \
            --nodes {params.nodes} \
            -o {params.label}

        cd {params.wdir} || {{ echo "Cannot change dir"; exit 1; }}
        """
