rule all:
    input:
        "Assembly/BUSCO/summary.txt",


rule assembly_busco:
    input:
        assembly_fasta=f"Assembly/{config['species']}_{config['assembly_version']}.fa",
        download_dir=f"Downloads/BUSCO/lineages/{config['busco_database']}",
    output:
        "Assembly/BUSCO/summary.txt",
    log:
        "logs/BUSCO/assembly_busco.log",
    params:
        download_dir=subpath(input.download_dir, ancestor=2),
        output_dir=subpath(output[0], parent=True),
        busco_db=config["busco_database"],
    singularity:
        "docker://ezlabgva/busco:v6.1.0_cv3"
    resources:
        mem_mb=12000,
    threads: 12
    shell:
        """
        busco -i {input.assembly_fasta} -o {params.output_dir} -l {params.busco_db} -m genome -c {threads} --download_path {params.download_dir} -f &> {log}
        summary_prefix=$(ls {params.output_dir} | grep -o 'short_summary.*BUSCO' | uniq)
        cp {params.output_dir}/${{summary_prefix}}.txt {params.output_dir}/summary.txt
        """
