rule all:
    input:
        f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}.gff",
        f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}.gtf",
        f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}_trans.fa",
        f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}_pep.fa",
        f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}_trans.longest.fa",
        f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}_pep.longest.fa",
        f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}.compleasm",
        f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}.longest.compleasm",
        f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}.busco",
        f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}.longest.busco",

ruleorder: link_annotations_compleasm > link_annotations_busco > annotations_compleasm > annotations_busco
ruleorder: link_annotations_compleasm_longest > link_annotations_busco_longest > annotations_compleasm > annotations_busco
ruleorder: add_prefix_ids_gtf > convert_prefix_ids_gff_to_gtf

rule add_prefix_ids_gff:
    input:
        config["gff_input"],
    output:
        f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}.gff",
    log:
        f"logs/add-kocherlab-ids-gff/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}.log",
    params:
        attr_name=config["id_attribute"],
        prefix=config["id_prefix"],
    singularity:
        "docker://aewebb/pipemake_utils:v1.6.3"
    resources:
        mem_mb=2000,
    threads: 1
    shell:
        "add-prefixed-id --in-file {input} --out-file {output} --format gff  --attr-name {params.attr_name} --prefix {params.prefix} &> {log}"

rule add_prefix_ids_gtf:
    input:
        config["gtf_input"] if "gtf_input" in config else "",
    output:
        f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}.gtf",
    log:
        f"logs/add-kocherlab-ids-gtf/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}.log",
    params:
        attr_name=config["id_attribute"],
        prefix=config["id_prefix"],
    singularity:
        "docker://aewebb/pipemake_utils:v1.6.3"
    resources:
        mem_mb=2000,
    threads: 1
    shell:
        "add-prefixed-id --in-file {input} --out-file {output} --format gtf  --attr-name {params.attr_name} --prefix {params.prefix} &> {log}"

rule convert_prefix_ids_gff_to_gtf:
    input:
        f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}.gff",
    output:
        f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}.gtf",
    log:
        f"logs/gff-to-gtf/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}.log",
    singularity:
        "docker://aewebb/gffread:v0.12.7"
    resources:
        mem_mb=2000,
    threads: 1
    shell:
        "gffread {input} -T -o {output} &> {log}"


rule gff_to_sequences:
    input:
        gff_file=f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}.gff",
        assembly_fasta=config["assembly_fasta"],
    output:
        transcripts=temp(
            f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}_trans.fa.tmp"
        ),
        proteins=temp(
            f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}_pep.fa.tmp"
        ),
    log:
        f"logs/gffread/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}.log",
    singularity:
        "docker://aewebb/gffread:v0.12.7"
    resources:
        mem_mb=8000,
    threads: 1
    shell:
        "gffread -x {output.transcripts} -y {output.proteins} -g {input.assembly_fasta} {input.gff_file} &> {log}"


rule update_headers:
    input:
        gff_file=f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}.gff",
        fasta_file=f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}_{{seq_type}}.fa.tmp",
    output:
        f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}_{{seq_type}}.fa",
    wildcard_constraints:
        seq_type="trans|pep",
    log:
        f"logs/update-header/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}.{{seq_type}}.log",
    singularity:
        "docker://aewebb/pipemake_utils:v1.6.3"
    resources:
        mem_mb=2000,
    threads: 1
    shell:
        "update-header --gff-file {input.gff_file} --fasta-file {input.fasta_file} --out-file {output} --id-attr kocherlab_id &> {log}"

rule longest_transcript:
    input:
        f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}_{{seq_type}}.fa",
    output:
        f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}_{{seq_type}}.longest.fa",
    wildcard_constraints:
        seq_type="trans|pep",
    log:
        f"logs/longest-transcript/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}.{{seq_type}}.log",
    params:
        output_prefix=subpath(output[0], strip_suffix=".fa"),
        molecule=lambda wildcards: "CDS" if wildcards.seq_type == "trans" else "AA",
    singularity:
        "docker://aewebb/pipemake_utils:v1.6.3"
    resources:
        mem_mb=2000,
    threads: 1
    shell:
        "longest-transcript --database pipemake --input-filename {input} --output-prefix {params.output_prefix} --input-type {params.molecule} --output-type {params.molecule} &> {log}"


use rule annotations_compleasm as link_annotations_compleasm with:
    input:
        protein_fasta=f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}_pep.fa",
        compleasm_library="Downloads/compleasm/",

rule copy_compleasm_annotation_summary:
    input:
        "Annotations/compleasm/summary.txt",
    output:
        f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}.compleasm",
    localrule: True
    run:
        import shutil

        shutil.copy(input[0], output[0])

use rule annotations_busco as link_annotations_busco with:
    input:
        protein_fasta=f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}_pep.fa",
        download_dir=f"Downloads/BUSCO/lineages/{config['busco_database']}",

rule copy_busco_annotation_summary:
    input:
        "Annotations/BUSCO/summary.txt",
    output:
        f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}.busco",
    localrule: True
    run:
        import shutil

        shutil.copy(input[0], output[0])


use rule annotations_compleasm as link_annotations_compleasm_longest with:
    input:
        protein_fasta=f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}_pep.longest.fa",
        compleasm_library="Downloads/compleasm/",
    output:
        "Annotations/compleasm_longest/summary.txt",
    log:
        "logs/compleasm/annotations_compleasm_longest.log",


rule copy_compleasm_longest_annotation_summary:
    input:
        "Annotations/compleasm_longest/summary.txt",
    output:
        f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}.longest.compleasm",
    localrule: True
    run:
        import shutil

        shutil.copy(input[0], output[0])


use rule annotations_busco as link_annotations_busco_longest with:
    input:
        protein_fasta=f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}_pep.longest.fa",
        download_dir=f"Downloads/BUSCO/lineages/{config['busco_database']}",
    output:
        "Annotations/BUSCO_longest/summary.txt",
    log:
        "logs/BUSCO/annotations_busco_longest.log",


rule copy_busco_longest_annotation_summary:
    input:
        "Annotations/BUSCO_longest/summary.txt",
    output:
        f"Processed/{config['species']}_OGS_{config['assembly_version']}.{config['annotation_version']}.longest.busco",
    localrule: True
    run:
        import shutil

        shutil.copy(input[0], output[0])
