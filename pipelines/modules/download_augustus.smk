rule all:
    input:
        f"Downloads/augustus/",


rule download_augustus_config:
    output:
        temp(directory("Downloads/augustus/")),
    log:
        "logs/augustus.config.download.log",
    params:
        tmp_dir=lambda wildcards, output: os.path.abspath(
            os.path.join(subpath(output[0], parent=True), "tmp_augustus")
        ),
    singularity:
        "docker://aewebb/pipemake_utils:v1.5.0"
    resources:
        mem_mb=2000,
    threads: 1
    shell:
        """
        mkdir -p {params.tmp_dir}
        wget https://github.com/Gaius-Augustus/Augustus/archive/refs/heads/master.zip -O {params.tmp_dir}/master.zip &> {log}
        unzip {params.tmp_dir}/master.zip -d {params.tmp_dir} 1> /dev/null
        mv {params.tmp_dir}/Augustus-master/config/ {output}
        rm -rf {params.tmp_dir}
        """
