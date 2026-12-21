rule all:
    input:
        f"Processed/{config['species']}_genome_{config['assembly_version']}.fasta.gz",
        f"Processed/{config['species']}_genome_{config['assembly_version']}.fasta.gz.fai",
        f"Processed/{config['species']}_genome_{config['assembly_version']}.fasta.gz.gzi",
        f"Processed/{config['species']}_genome_{config['assembly_version']}.assembly.stats",
        f"Processed/{config['species']}_genome_{config['assembly_version']}.compleasm",
        f"Processed/{config['species']}_genome_{config['assembly_version']}.busco",


ruleorder: link_assembly_compleasm > link_assembly_busco > assembly_compleasm > assembly_busco


use rule assembly_compleasm as link_assembly_compleasm with:
    input:
        assembly_fasta=config["assembly_fasta"],
        compleasm_library="Downloads/compleasm/",


rule copy_assembly_compleasm_summary:
    input:
        "Assembly/compleasm/summary.txt",
    output:
        f"Processed/{config['species']}_genome_{config['assembly_version']}.compleasm",
    localrule: True
    run:
        import shutil

        shutil.copy(input[0], output[0])


use rule assembly_busco as link_assembly_busco with:
    input:
        assembly_fasta=config["assembly_fasta"],
        download_dir=f"Downloads/BUSCO/lineages/{config['busco_database']}",


rule copy_assembly_busco_summary:
    input:
        "Assembly/BUSCO/summary.txt",
    output:
        f"Processed/{config['species']}_genome_{config['assembly_version']}.busco",
    localrule: True
    run:
        import shutil

        shutil.copy(input[0], output[0])


rule assembly_stats_bbmap:
    input:
        config["assembly_fasta"],
    output:
        f"Processed/{config['species']}_genome_{config['assembly_version']}.assembly.stats",
    log:
        f"logs/bbmap/{config['species']}_genome_{config['assembly_version']}.assembly.stats.log",
    singularity:
        "docker://bryce911/bbtools:40.05"
    resources:
        mem_mb=16000,
    params:
        xmx=lambda wildcards, resources: int(resources.mem_mb * 0.85),
    threads: 1
    shell:
        "stats.sh -Xmx{params.xmx}m in={input} > {output} 2> {log}"


rule gzip_assembly:
    input:
        config["assembly_fasta"],
    output:
        f"Processed/{config['species']}_genome_{config['assembly_version']}.fasta.gz",
    log:
        f"logs/bgzip/{config['species']}_genome_{config['assembly_version']}.fasta.gz.log",
    singularity:
        "docker://aewebb/tabix:v1.11"
    resources:
        mem_mb=4000,
    threads: 1
    shell:
        "bgzip -c {input} > {output} 2> {log}"


rule index_assembly:
    input:
        f"Processed/{config['species']}_genome_{config['assembly_version']}.fasta.gz",
    output:
        f"Processed/{config['species']}_genome_{config['assembly_version']}.fasta.gz.fai",
        f"Processed/{config['species']}_genome_{config['assembly_version']}.fasta.gz.gzi",
    log:
        f"logs/samtools/{config['species']}_genome_{config['assembly_version']}.fasta.gz.fai.log",
    singularity:
        "docker://aewebb/samtools:v1.20"
    resources:
        mem_mb=4000,
    threads: 1
    shell:
        "samtools faidx {input} 2> {log}"
