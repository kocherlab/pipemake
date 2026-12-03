rule all:
    input:
        f"Downloads/BUSCO/lineages/{config['busco_database']}",


rule download_busco_library:
    output:
        temp(directory(f"Downloads/BUSCO/lineages/{config['busco_database']}")),
    log:
        f"logs/BUSCO/{config['busco_database']}.download.log",
    params:
        busco_db=config["busco_database"],
        downloads_dir=subpath(output[0], ancestor=2),
    singularity:
        "docker://ezlabgva/busco:v6.1.0_cv3"
    resources:
        mem_mb=2000,
    threads: 1
    shell:
        "busco --download {params.busco_db} --download_path {params.downloads_dir} &> {log}"
