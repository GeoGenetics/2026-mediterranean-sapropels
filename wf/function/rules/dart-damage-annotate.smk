rule dart_damage_annotate_kegg:
    """Annotate damage on KEGG protein alignments"""
    input:
        hits=config["rdir"] + "/dart-kegg/{smp}.hits.tsv.gz",
        agd=config["rdir"] + "/dart-predict/{smp}.agd",
    output:
        read_damage=config["rdir"] + "/dart-kegg-damage/{smp}.read_damage.tsv",
        protein_damage=config["rdir"] + "/dart-kegg-damage/{smp}.protein_damage.tsv",
        sites=config["rdir"] + "/dart-kegg-damage/{smp}.sites.tsv",
        anvio_ko=config["rdir"] + "/dart-kegg-damage/{smp}.anvio_ko.tsv.gz",
    threads: config.get("damage_threads", 8)
    resources:
        mem_mb=config.get("damage_mem_mb", 131072),
    params:
        dart_bin=config["dart_bin"],
        hits_emi=config["rdir"] + "/dart-kegg-damage/{smp}.hits.emi",
        anvio_ko_tmp=config["rdir"] + "/dart-kegg-damage/{smp}.anvio_ko.tsv",
        prior_ancient=config.get("prior_ancient", 0.10),
        min_reads=config.get("damage_min_reads", 3),
        min_breadth=config.get("damage_min_breadth", 0.10),
        min_depth=config.get("damage_min_depth", 0),
        preset=config.get("damage_preset", ""),
        auto_calibrate="--auto-calibrate-spurious" if config.get("damage_auto_calibrate", True) else "",
        min_positional_score=config.get("damage_min_positional_score", 0.5),
        kegg_gene_list=config["kegg_gene_list"],
        annotation_source=config.get("annotation_source", "KEGGgenes"),
    log:
        config["rdir"] + "/logs/dart-kegg-damage/{smp}.damage-annotate.log",
    benchmark:
        config["rdir"] + "/benchmarks/dart-kegg-damage/{smp}.damage-annotate.bmk"
    message:
        """--- DART damage-annotate KEGG: {wildcards.smp}"""
    shell:
        """
        {params.dart_bin} hits2emi \
            -i {input.hits} \
            -o {params.hits_emi} \
            --damage-index {input.agd} \
            -t {threads} \
            -v 2>&1 | tee {log}

        {params.dart_bin} damage-annotate \
            --emi {params.hits_emi} \
            -o {output.read_damage} \
            --protein-summary {output.protein_damage} \
            --sites {output.sites} \
            --anvio-ko {params.anvio_ko_tmp} \
            --map {params.kegg_gene_list} \
            --annotation-source {params.annotation_source} \
            --prior-ancient {params.prior_ancient} \
            --min-reads {params.min_reads} \
            --min-breadth {params.min_breadth} \
            --min-depth {params.min_depth} \
            $([ -n "{params.preset}" ] && echo "--preset {params.preset}") \
            {params.auto_calibrate} \
            --min-positional-score {params.min_positional_score} \
            -t {threads} \
            -v 2>&1 | tee -a {log}

        pigz -p {threads} -c {params.anvio_ko_tmp} > {output.anvio_ko}
        rm -f {params.hits_emi} {params.anvio_ko_tmp}
        """


rule dart_damage_annotate_dbcan:
    """Annotate damage on dbCAN protein alignments"""
    input:
        hits=config["rdir"] + "/dart-dbcan/{smp}.hits.tsv.gz",
        agd=config["rdir"] + "/dart-predict/{smp}.agd",
    output:
        read_damage=config["rdir"] + "/dart-dbcan-damage/{smp}.read_damage.tsv",
        protein_damage=config["rdir"] + "/dart-dbcan-damage/{smp}.protein_damage.tsv",
        sites=config["rdir"] + "/dart-dbcan-damage/{smp}.sites.tsv",
    threads: config.get("damage_threads", 8)
    params:
        dart_bin=config["dart_bin"],
        hits_emi=config["rdir"] + "/dart-dbcan-damage/{smp}.hits.emi",
        prior_ancient=config.get("prior_ancient", 0.10),
        min_reads=config.get("damage_min_reads", 3),
        min_breadth=config.get("damage_min_breadth", 0.10),
        min_depth=config.get("damage_min_depth", 0),
        preset=config.get("damage_preset", ""),
        auto_calibrate="--auto-calibrate-spurious" if config.get("damage_auto_calibrate", True) else "",
        min_positional_score=config.get("damage_min_positional_score", 0.5),
    log:
        config["rdir"] + "/logs/dart-dbcan-damage/{smp}.damage-annotate.log",
    benchmark:
        config["rdir"] + "/benchmarks/dart-dbcan-damage/{smp}.damage-annotate.bmk"
    message:
        """--- DART damage-annotate dbCAN: {wildcards.smp}"""
    shell:
        """
        {params.dart_bin} hits2emi \
            -i {input.hits} \
            -o {params.hits_emi} \
            --damage-index {input.agd} \
            -t {threads} \
            -v 2>&1 | tee {log}

        {params.dart_bin} damage-annotate \
            --emi {params.hits_emi} \
            -o {output.read_damage} \
            --protein-summary {output.protein_damage} \
            --sites {output.sites} \
            --prior-ancient {params.prior_ancient} \
            --min-reads {params.min_reads} \
            --min-breadth {params.min_breadth} \
            --min-depth {params.min_depth} \
            $([ -n "{params.preset}" ] && echo "--preset {params.preset}") \
            {params.auto_calibrate} \
            --min-positional-score {params.min_positional_score} \
            -t {threads} \
            -v 2>&1 | tee -a {log}

        rm -f {params.hits_emi}
        """


rule dart_damage_annotate_viral:
    """Annotate damage on viral protein alignments"""
    input:
        hits=config["rdir"] + "/dart-viral/{smp}.hits.tsv.gz",
        agd=config["rdir"] + "/dart-predict/{smp}.agd",
    output:
        read_damage=config["rdir"] + "/dart-viral-damage/{smp}.read_damage.tsv",
        protein_damage=config["rdir"] + "/dart-viral-damage/{smp}.protein_damage.tsv",
        sites=config["rdir"] + "/dart-viral-damage/{smp}.sites.tsv",
    threads: config.get("damage_threads", 8)
    params:
        dart_bin=config["dart_bin"],
        hits_emi=config["rdir"] + "/dart-viral-damage/{smp}.hits.emi",
        prior_ancient=config.get("prior_ancient", 0.10),
        min_reads=config.get("damage_min_reads", 3),
        min_breadth=config.get("damage_min_breadth", 0.10),
        min_depth=config.get("damage_min_depth", 0),
        preset=config.get("damage_preset", ""),
        auto_calibrate="--auto-calibrate-spurious" if config.get("damage_auto_calibrate", True) else "",
        min_positional_score=config.get("damage_min_positional_score", 0.5),
    log:
        config["rdir"] + "/logs/dart-viral-damage/{smp}.damage-annotate.log",
    benchmark:
        config["rdir"] + "/benchmarks/dart-viral-damage/{smp}.damage-annotate.bmk"
    message:
        """--- DART damage-annotate viral: {wildcards.smp}"""
    shell:
        """
        {params.dart_bin} hits2emi \
            -i {input.hits} \
            -o {params.hits_emi} \
            --damage-index {input.agd} \
            -t {threads} \
            -v 2>&1 | tee {log}

        {params.dart_bin} damage-annotate \
            --emi {params.hits_emi} \
            -o {output.read_damage} \
            --protein-summary {output.protein_damage} \
            --sites {output.sites} \
            --prior-ancient {params.prior_ancient} \
            --min-reads {params.min_reads} \
            --min-breadth {params.min_breadth} \
            --min-depth {params.min_depth} \
            $([ -n "{params.preset}" ] && echo "--preset {params.preset}") \
            {params.auto_calibrate} \
            --min-positional-score {params.min_positional_score} \
            -t {threads} \
            -v 2>&1 | tee -a {log}

        rm -f {params.hits_emi}
        """


rule dart_filter_damaged_kegg:
    """Filter KEGG results to only damaged proteins for anvi'o"""
    input:
        protein_damage=config["rdir"] + "/dart-kegg-damage/{smp}.protein_damage.tsv",
        anvio=config["rdir"] + "/dart-kegg-damage/{smp}.anvio_ko.tsv.gz",
    output:
        damaged_anvio=config["rdir"] + "/dart-kegg-damaged/{smp}.damaged_group-abundances-anvio.tsv.gz",
        damaged_list=config["rdir"] + "/dart-kegg-damaged/{smp}.damaged_proteins.txt",
    threads: 1
    params:
        damage_threshold=config.get("damage_threshold", 0.5),
    log:
        config["rdir"] + "/logs/dart-kegg-damaged/{smp}.filter-damaged.log",
    message:
        """--- Filter damaged KEGG: {wildcards.smp}"""
    run:
        import pandas as pd

        damage = pd.read_csv(input.protein_damage, sep='\t')
        damaged_ids = damage[damage['p_protein_damaged'] >= params.damage_threshold]['protein_id'].tolist()

        with open(output.damaged_list, 'w') as f:
            for pid in damaged_ids:
                f.write(f"{pid}\n")

        anvio = pd.read_csv(input.anvio, sep='\t')
        damaged_anvio = anvio[anvio['gene_callers_id'].isin(damaged_ids)]
        damaged_anvio.to_csv(output.damaged_anvio, sep='\t', index=False, compression='gzip')

        print(f"Damaged proteins: {len(damaged_ids)} / {len(damage)} ({100*len(damaged_ids)/len(damage):.1f}%)")

rule dart_gene_summary_viral:
    """Per-reference gene summary for viral hits (needed for viral-auth)"""
    input:
        hits=config["rdir"] + "/dart-viral/{smp}.hits.tsv.gz",
        agd=config["rdir"] + "/dart-predict/{smp}.agd",
    output:
        gene_summary=config["rdir"] + "/dart-viral-damage/{smp}.gene_summary.tsv",
    threads: config.get("damage_threads", 8)
    resources:
        mem_mb=config.get("damage_mem_mb", 131072),
    params:
        dart_bin=config["dart_bin"],
        hits_emi=config["rdir"] + "/dart-viral-damage/{smp}.gene.hits.emi",
        prior_ancient=config.get("prior_ancient", 0.10),
        min_reads=config.get("damage_min_reads", 3),
        min_breadth=config.get("damage_min_breadth", 0.10),
        min_depth=config.get("damage_min_depth", 0),
        auto_calibrate="--auto-calibrate-spurious" if config.get("damage_auto_calibrate", True) else "",
        min_positional_score=config.get("damage_min_positional_score", 0.5),
    log:
        config["rdir"] + "/logs/dart-viral-damage/{smp}.gene-summary.log",
    message:
        """--- DART gene-summary viral: {wildcards.smp}"""
    shell:
        """
        {params.dart_bin} hits2emi \
            -i {input.hits} \
            -o {params.hits_emi} \
            --damage-index {input.agd} \
            -t {threads} \
            -v 2>&1 | tee {log}

        {params.dart_bin} damage-annotate \
            --emi {params.hits_emi} \
            --gene-summary {output.gene_summary} \
            --prior-ancient {params.prior_ancient} \
            --min-reads {params.min_reads} \
            --min-breadth {params.min_breadth} \
            --min-depth {params.min_depth} \
            {params.auto_calibrate} \
            --min-positional-score {params.min_positional_score} \
            -t {threads} \
            -v 2>&1 | tee -a {log}

        rm -f {params.hits_emi}
        """


rule dart_gene_summary_dbcan:
    """Per-reference gene summary for dbCAN hits"""
    input:
        hits=config["rdir"] + "/dart-dbcan/{smp}.hits.tsv.gz",
        agd=config["rdir"] + "/dart-predict/{smp}.agd",
    output:
        gene_summary=config["rdir"] + "/dart-dbcan-damage/{smp}.gene_summary.tsv",
    threads: config.get("damage_threads", 8)
    resources:
        mem_mb=config.get("damage_mem_mb", 131072),
    params:
        dart_bin=config["dart_bin"],
        hits_emi=config["rdir"] + "/dart-dbcan-damage/{smp}.gene.hits.emi",
        prior_ancient=config.get("prior_ancient", 0.10),
        min_reads=config.get("damage_min_reads", 3),
        min_breadth=config.get("damage_min_breadth", 0.10),
        min_depth=config.get("damage_min_depth", 0),
        auto_calibrate="--auto-calibrate-spurious" if config.get("damage_auto_calibrate", True) else "",
        min_positional_score=config.get("damage_min_positional_score", 0.5),
    log:
        config["rdir"] + "/logs/dart-dbcan-damage/{smp}.gene-summary.log",
    message:
        """--- DART gene-summary dbCAN: {wildcards.smp}"""
    shell:
        """
        {params.dart_bin} hits2emi \
            -i {input.hits} \
            -o {params.hits_emi} \
            --damage-index {input.agd} \
            -t {threads} \
            -v 2>&1 | tee {log}

        {params.dart_bin} damage-annotate \
            --emi {params.hits_emi} \
            --gene-summary {output.gene_summary} \
            --prior-ancient {params.prior_ancient} \
            --min-reads {params.min_reads} \
            --min-breadth {params.min_breadth} \
            --min-depth {params.min_depth} \
            {params.auto_calibrate} \
            --min-positional-score {params.min_positional_score} \
            -t {threads} \
            -v 2>&1 | tee -a {log}

        rm -f {params.hits_emi}
        """


rule dart_functional_summary_viral:
    """Per-genome functional summary for viral hits (required by viral-auth)"""
    input:
        hits=config["rdir"] + "/dart-viral/{smp}.hits.tsv.gz",
        agd=config["rdir"] + "/dart-predict/{smp}.agd",
    output:
        functional=config["rdir"] + "/dart-viral-damage/{smp}/viral_emi.functional.tsv",
        gene_summary=config["rdir"] + "/dart-viral-damage/{smp}/viral_genes.tsv",
    threads: config.get("damage_threads", 8)
    resources:
        mem_mb=config.get("damage_mem_mb", 131072),
    params:
        dart_bin=config["dart_bin"],
        hits_emi=config["rdir"] + "/dart-viral-damage/{smp}.func.hits.emi",
        gene_map=config["rdir"] + "/dart-viral-damage/{smp}.protein_genome_map.tsv",
        prior_ancient=config.get("prior_ancient", 0.10),
        min_reads=config.get("damage_min_reads", 3),
        min_breadth=config.get("damage_min_breadth", 0.10),
        min_depth=config.get("damage_min_depth", 0),
        auto_calibrate="--auto-calibrate-spurious" if config.get("damage_auto_calibrate", True) else "",
        min_positional_score=config.get("damage_min_positional_score", 0.5),
    log:
        config["rdir"] + "/logs/dart-viral-damage/{smp}.functional-summary.log",
    message:
        """--- DART functional-summary viral: {wildcards.smp}"""
    shell:
        """
        mkdir -p $(dirname {output.functional})

        zcat {input.hits} | python3 -c "
import sys
seen = set()
for i, line in enumerate(sys.stdin):
    if i == 0: continue
    parts = line.split('\t')
    if len(parts) < 2: continue
    target = parts[1].strip()
    genome = target.split('|')[0]
    key = target + '\t' + genome
    if key not in seen:
        print(key)
        seen.add(key)
" > {params.gene_map} 2>>{log}

        {params.dart_bin} hits2emi \
            -i {input.hits} \
            -o {params.hits_emi} \
            --damage-index {input.agd} \
            -t {threads} \
            -v 2>&1 | tee -a {log}

        {params.dart_bin} damage-annotate \
            --emi {params.hits_emi} \
            --map {params.gene_map} \
            --functional-summary {output.functional} \
            --gene-summary {output.gene_summary} \
            --prior-ancient {params.prior_ancient} \
            --min-reads {params.min_reads} \
            --min-breadth {params.min_breadth} \
            --min-depth {params.min_depth} \
            {params.auto_calibrate} \
            --min-positional-score {params.min_positional_score} \
            -t {threads} \
            -v 2>&1 | tee -a {log}

        rm -f {params.hits_emi} {params.gene_map}
        """
