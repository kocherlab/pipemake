rule all:
    input:
        f"Downloads/compleasm/{config['busco_database']}.done",


rule download_compleasm_library:
    output:
        temp(directory(f"Downloads/compleasm/")),
    log:
        f"logs/compleasm/{config['busco_database']}.download.log",
    params:
        busco_db=config["busco_database"],
    singularity:
        "docker://aewebb/compleasm:v0.2.10"
    resources:
        mem_mb=2000,
    threads: 1
    shell:
        "compleasm download {params.busco_db} --library_path {output} &> {log}"
