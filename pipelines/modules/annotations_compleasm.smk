rule all:
    input:
        "Annotations/compleasm/summary.txt",


rule annotations_compleasm:
    input:
        protein_fasta=f"Annotations/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}_trans.fa",
        compleasm_library=f"Downloads/compleasm/",
    output:
        "Annotations/compleasm/summary.txt",
    log:
        "logs/compleasm/annotations_compleasm.log",
    params:
        output_dir=subpath(output[0], parent=True),
        busco_db=config["busco_database"],
    singularity:
        "docker://aewebb/compleasm:v0.2.10"
    resources:
        mem_mb=12000,
    threads: 12
    shell:
        "compleasm run -t{threads} -L {input.compleasm_library} -l {params.busco_db} -a {input.protein_fasta} -o {params.output_dir} &> {log}"
