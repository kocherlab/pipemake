import pytest
import os
import tempfile
import yaml
import filecmp

from pipemake.snakemakeIO import (
    ResourceScaler,
    SnakePipelineIO,
    SnakeFileIO,
    SnakeRuleIO,
)


@pytest.mark.parametrize(
    "job_prefix, pipeline_storage_dir, resource_yml, scale_threads, scale_mem, indent_style, overwrite",
    [
        ("test", "tests/files/snakemakeIO2", None, 0, 0, "\t", True),
        ("test", "tests/files/snakemakeIO", "None", 0, 0, "\t", True),
        ("test", "tests/files/snakemakeIO", None, "0", 0, "\t", True),
        ("test", "tests/files/snakemakeIO", None, 0, "0", "\t", True),
        ("test", "tests/files/snakemakeIO", None, 0, "0", "\t", True),
        ("test", "tests/files/snakemakeIO", None, 0, 0, ",", True),
        ("test", "tests/files/snakemakeIO", None, 0, 0, "\t", None),
    ],
)
def test_SnakePipelineIO_w_error(
    job_prefix,
    pipeline_storage_dir,
    resource_yml,
    scale_threads,
    scale_mem,
    indent_style,
    overwrite,
):
    test_dir = tempfile.mkdtemp()
    singularity_dir = tempfile.mkdtemp()

    snakemake_job_prefix = os.path.join(test_dir, job_prefix)

    # Test if the function raises an error
    with pytest.raises(Exception):
        SnakePipelineIO.open(
            snakemake_job_prefix=snakemake_job_prefix,
            pipeline_storage_dir=pipeline_storage_dir,
            pipeline_job_dir=test_dir,
            resource_yml=resource_yml,
            scale_threads=scale_threads,
            scale_mem=scale_mem,
            singularity_dir=singularity_dir,
            indent_style=indent_style,
            overwrite=overwrite,
        )


@pytest.mark.parametrize(
    "job_prefix, pipeline_storage_dir, resource_yml, scale_threads, scale_mem, indent_style, overwrite",
    [("test", "tests/files/snakemakeIO", None, 1.0, 1.0, "\t", True)],
)
def test_SnakePipelineIO_wo_error(
    job_prefix,
    pipeline_storage_dir,
    resource_yml,
    scale_threads,
    scale_mem,
    indent_style,
    overwrite,
):
    test_dir = tempfile.mkdtemp()
    singularity_dir = tempfile.mkdtemp()

    snakemake_job_prefix = os.path.join(test_dir, job_prefix)

    os.makedirs(snakemake_job_prefix)

    # Create a test pipeline
    test_pipeline = SnakePipelineIO.open(
        workflow_dir=snakemake_job_prefix,
        pipeline_storage_dir=pipeline_storage_dir,
        scale_threads=scale_threads,
        scale_mem=scale_mem,
        singularity_dir=singularity_dir,
        indent_style=indent_style,
        overwrite=overwrite,
    )

    # Add a module to the pipeline
    test_pipeline.addModule("fastq_filter_fastp.smk")
    test_pipeline.addModule("test_script.smk")
    test_pipeline.addModule("test_shell_exec.smk")

    # Create the output directories
    unfiltered_fastq_dir = os.path.join(test_dir, "fastq")
    filtered_fastq_dir = os.path.join(test_dir, "fastq_filtered")

    # Write the pipeline config
    test_pipeline.writeConfig(
        {
            "min_length": 100,
            "samples": ["sample1", "sample2"],
            "unfiltered_fastq_dir": unfiltered_fastq_dir,
            "filtered_fastq_dir": filtered_fastq_dir,
            "workflow_dir": snakemake_job_prefix,
        }
    )

    # Write the pipeline
    test_pipeline.writePipeline()

    # Build the singularity containers
    test_pipeline.buildSingularityContainers()

    test_pipeline.close()

    # Check if the pipeline was written
    assert os.path.exists(os.path.join(test_dir, job_prefix, "Snakefile"))
    assert os.path.exists(os.path.join(test_dir, job_prefix, "config.yml"))

    # Check if the module was written
    assert os.path.exists(
        os.path.join(test_dir, job_prefix, "modules", "fastq_filter_fastp.smk")
    )

    # Check if the script was written
    assert os.path.exists(os.path.join(test_dir, job_prefix, "scripts", "test.py"))

    # Check the contents of the script file
    with open(os.path.join(test_dir, job_prefix, "scripts", "test.py"), "r") as f:
        test_script_content = f.read()
        assert 'print("Script Found")' in test_script_content

    test_module_path = os.path.join("modules", "fastq_filter_fastp.smk")

    # Check if a string is within the file
    with open(os.path.join(test_dir, job_prefix, "Snakefile"), "r") as f:
        test_pipeline_content = f.read()
        assert (
            'rule all:\n\tinput:\n\t\texpand(\n\t\t\tos.path.join(\n\t\t\t\tconfig["paths"]["filtered_fastq_dir"],\n\t\t\t\t"{sample}.json",\n\t\t\t),\n\t\t\tsample=config["samples"],\n\t\t),'
            in test_pipeline_content
        )
        assert f'include: "{test_module_path}"' in test_pipeline_content

    # Check if the config file was written
    assert os.path.exists(os.path.join(test_dir, job_prefix, "config.yml"))

    # Check if the singularity containers were built
    assert os.path.isfile(os.path.join(singularity_dir, "sambamba.v1.0.1.sif"))

    # Read the config yaml
    with open(os.path.join(test_dir, job_prefix, "config.yml"), "r") as yaml_file:
        config_dict = yaml.safe_load(yaml_file)
        assert "samples" in config_dict
        assert ["sample1", "sample2"] == config_dict["samples"]
        assert "min_length" in config_dict
        assert 100 == config_dict["min_length"]
        assert "fastp_single_end" in config_dict["resources"]
        assert "mem_mb" in config_dict["resources"]["fastp_single_end"]
        assert 16000 == config_dict["resources"]["fastp_single_end"]["mem_mb"]
        assert "shell_call" in config_dict["resources"]
        assert "shell_exec" in config_dict["resources"]["shell_call"]
        assert "sh" == config_dict["resources"]["shell_call"]["shell_exec"]
        assert "threads" in config_dict["resources"]["fastp_single_end"]
        assert 4 == config_dict["resources"]["fastp_single_end"]["threads"]
        assert "fastp_pair_end" in config_dict["resources"]
        assert "mem_mb" in config_dict["resources"]["fastp_pair_end"]
        assert 16000 == config_dict["resources"]["fastp_pair_end"]["mem_mb"]
        assert "threads" in config_dict["resources"]["fastp_pair_end"]
        assert 4 == config_dict["resources"]["fastp_pair_end"]["threads"]
        assert "unfiltered_fastq_dir" in config_dict["paths"]
        assert unfiltered_fastq_dir == config_dict["paths"]["unfiltered_fastq_dir"]
        assert "filtered_fastq_dir" in config_dict["paths"]
        assert filtered_fastq_dir == config_dict["paths"]["filtered_fastq_dir"]


@pytest.mark.parametrize(
    "smk_filename", [("tests/files/snakemakeIO/modules/fastq_filter_fastp2.smk")]
)
def test_SnakeFileIO_w_error(smk_filename):
    # Test if the function raises an error
    with pytest.raises(Exception):
        SnakeFileIO.open(smk_filename=smk_filename)


@pytest.mark.parametrize(
    "smk_filename", [("tests/files/snakemakeIO/modules/fastq_filter_fastp.smk")]
)
def test_SnakeFileIO_wo_error(smk_filename):
    # Create a test directory
    test_dir = tempfile.mkdtemp()

    # Create a test module
    test_module = SnakeFileIO.open(smk_filename=smk_filename, singularity_dir=test_dir)

    # Create a out filename
    out_filename = os.path.join(test_dir, "test_fastq_filter_fastp.smk")
    cmp_filename = os.path.join(test_dir, "cmp_fastq_filter_fastp.smk")

    # Generate the module file and confirm it exists
    test_module.write(out_filename)

    assert os.path.exists(out_filename)

    with open(cmp_filename, "w") as cmp_file:
        with open(
            "tests/files/snakemakeIO/test_fastq_filter_fastp.smk", "r"
        ) as test_file:
            for test_line in test_file:
                if "PATH" in test_line:
                    cmp_file.write(test_line.format(PATH=os.path.abspath(test_dir)))
                else:
                    cmp_file.write(test_line)

    # Check if the module was created correctly
    assert filecmp.cmp(out_filename, cmp_filename)


@pytest.mark.parametrize(
    "rule_filename", [("tests/files/snakemakeIO/rules/fastp_pair_end.smk")]
)
def test_SnakeRuleIO_wo_error(rule_filename):
    # Read the rule and store it as a string
    with open(rule_filename, "r") as test_file:
        test_str = test_file.read()

    # Test if the function raises an error
    test_rule = SnakeRuleIO.read(rule_str=test_str, indent_style="    ")

    # Read the rule and store it as a string
    with open("tests/files/snakemakeIO/test_fastp_pair_end.smk", "r") as cmp_file:
        cmp_str = cmp_file.read()

    # Check if the rule was created correctly
    assert test_rule._rule_text == cmp_str
    assert test_rule.rule_name == "fastp_pair_end"
    assert test_rule._rule_resource_params == {"threads": 4, "mem_mb": 16000}
    assert test_rule._rule_config_params == {
        (("paths", "unfiltered_fastq_dir"), "required"),
        (("paths", "filtered_fastq_dir"), "required"),
        (("min_length",), "required"),
    }


@pytest.mark.parametrize(
    "rule_filename", [("tests/files/snakemakeIO/rules/test_script.smk")]
)
def test_SnakeRuleIO_w_script(rule_filename):
    # Read the rule and store it as a string
    with open(rule_filename, "r") as test_file:
        test_str = test_file.read()

    # Test if the function raises an error
    test_rule = SnakeRuleIO.read(rule_str=test_str, indent_style="    ")

    assert test_rule._rule_script_files == ["test.py"]


@pytest.mark.parametrize(
    "rule_filename", [("tests/files/snakemakeIO/rules/test_config.smk")]
)
def test_SnakeRuleIO_w_config(rule_filename):
    # Read the rule and store it as a string
    with open(rule_filename, "r") as test_file:
        test_str = test_file.read()

    # Test if the function raises an error
    config_test = SnakeRuleIO.read(rule_str=test_str, indent_style="    ")

    assert (("test1",), "required") in config_test._rule_config_params
    assert (("params", "test2"), "required") in config_test._rule_config_params
    assert (("test3",), "optional") in config_test._rule_config_params
    assert (("test4",), "required") in config_test._rule_config_params
    assert (("params", "test5"), "required") in config_test._rule_config_params
    assert (("params", "test6"), "optional") in config_test._rule_config_params
    assert (("test7",), "required") in config_test._rule_config_params
    assert (("params", "test8"), "required") in config_test._rule_config_params


@pytest.mark.parametrize(
    "rule_filename", [("tests/files/snakemakeIO/rules/test_shell_exec.smk")]
)
def test_SnakeRuleIO_w_shell_exec(rule_filename):
    # Read the rule and store it as a string
    with open(rule_filename, "r") as test_file:
        test_str = test_file.read()

    # Test if the function raises an error
    shell_exec_test = SnakeRuleIO.read(rule_str=test_str, indent_style="    ")

    assert shell_exec_test._rule_resource_params == {
        "threads": 4,
        "mem_mb": 16000,
        "shell_exec": "sh",
    }


@pytest.mark.parametrize(
    "job_prefix, pipeline_storage_dir, scale_threads, scale_mem, indent_style, overwrite",
    [("test", "tests/files/snakemakeIO_links", 1.0, 1.0, "\t", True)],
)
def test_SnakeLinks_wo_error(
    job_prefix,
    pipeline_storage_dir,
    scale_threads,
    scale_mem,
    indent_style,
    overwrite,
):
    test_dir = tempfile.mkdtemp()
    singularity_dir = tempfile.mkdtemp()

    snakemake_job_prefix = os.path.join(test_dir, job_prefix)

    os.makedirs(snakemake_job_prefix)

    # Create a test pipeline
    test_pipeline = SnakePipelineIO.open(
        workflow_dir=snakemake_job_prefix,
        pipeline_storage_dir=pipeline_storage_dir,
        scale_threads=scale_threads,
        scale_mem=scale_mem,
        singularity_dir=singularity_dir,
        indent_style=indent_style,
        overwrite=overwrite,
    )

    # Add a module to the pipeline
    test_pipeline.addModule("fastq_process_wildcards.smk")
    test_pipeline.addModule("fastq_trim_fastp.smk")

    test_pipeline.addSnakeLink(
        {"input": "fastq_process_single_end", "output": "fastp_single_end"}
    )
    test_pipeline.addSnakeLink(
        {
            "input": "fastq_process_paired_end",
            "output": "fastp_pair_end",
            "file_mappings": [
                {"input": "r1_reads", "output": "r1_reads"},
                {"input": "r2_reads", "output": "r2_reads"},
            ],
        }
    )

    # Create the output directories
    unfiltered_fastq_dir = os.path.join(test_dir, "fastq")
    filtered_fastq_dir = os.path.join(test_dir, "fastq_filtered")

    # Write the pipeline config
    test_pipeline.writeConfig(
        {
            "min_length": 100,
            "samples": ["sample1", "sample2"],
            "unfiltered_fastq_dir": unfiltered_fastq_dir,
            "filtered_fastq_dir": filtered_fastq_dir,
            "workflow_dir": snakemake_job_prefix,
            "fastq_file_input": "FASTQ/Input/{samples}_{reads}.fq.gz",
            "cut_front": None,
            "cut_tail": None,
            "cut_right": None,
        }
    )

    # Write the pipeline
    test_pipeline.writePipeline()

    # Build the singularity containers
    test_pipeline.buildSingularityContainers()

    test_pipeline.close()

    # Check if the pipeline was written
    assert os.path.exists(os.path.join(test_dir, job_prefix, "Snakefile"))
    assert os.path.exists(os.path.join(test_dir, job_prefix, "config.yml"))

    # Check if the module was written
    assert os.path.exists(
        os.path.join(test_dir, job_prefix, "modules", "fastq_process_wildcards.smk")
    )
    assert os.path.exists(
        os.path.join(test_dir, job_prefix, "modules", "fastq_trim_fastp.smk")
    )

    assert os.path.exists("tests/files/snakemakeIO_links/output/test_snakefile")
    assert os.path.exists(os.path.join(test_dir, job_prefix, "Snakefile"))

    assert filecmp.cmp(
        os.path.join(test_dir, job_prefix, "Snakefile"),
        "tests/files/snakemakeIO_links/output/test_snakefile",
    )

    # Check if the config file was written
    assert os.path.exists(os.path.join(test_dir, job_prefix, "config.yml"))

    # Check if the singularity containers were built
    assert os.path.isfile(os.path.join(singularity_dir, "fastp.v0.23.4.sif"))

    # Read the config yaml
    with open(os.path.join(test_dir, job_prefix, "config.yml"), "r") as yaml_file:
        config_dict = yaml.safe_load(yaml_file)
        assert "fastq_file_input" in config_dict
        assert "FASTQ/Input/{samples}_{reads}.fq.gz" == config_dict["fastq_file_input"]
        assert "samples" in config_dict
        assert ["sample1", "sample2"] == config_dict["samples"]
        assert "min_length" in config_dict
        assert 100 == config_dict["min_length"]
        assert "fastp_single_end" in config_dict["resources"]
        assert "mem_mb" in config_dict["resources"]["fastp_single_end"]
        assert 16000 == config_dict["resources"]["fastp_single_end"]["mem_mb"]
        assert 4 == config_dict["resources"]["fastp_single_end"]["threads"]
        assert "fastp_pair_end" in config_dict["resources"]
        assert "mem_mb" in config_dict["resources"]["fastp_pair_end"]
        assert 16000 == config_dict["resources"]["fastp_pair_end"]["mem_mb"]
        assert "threads" in config_dict["resources"]["fastp_pair_end"]
        assert 4 == config_dict["resources"]["fastp_pair_end"]["threads"]


@pytest.mark.parametrize(
    "threads, mem",
    [(None, None), (1.0, 1.0), (0.5, 2.0), (2, 3), (0.001, None), (None, 4.5)],
)
def test_ResourceScaler_wo_error(threads, mem):
    ResourceScaler(threads=threads, mem=mem)


@pytest.mark.parametrize(
    "scale", [0, 0.0, -1, -0.5, float("nan"), float("inf"), "1.0", True]
)
def test_ResourceScaler_invalid_scale(scale):
    with pytest.raises(ValueError):
        ResourceScaler(threads=scale)
    with pytest.raises(ValueError):
        ResourceScaler(mem=scale)


@pytest.mark.parametrize(
    "threads, scale, expected",
    [
        (1, 4.0, 1),  # single-threaded rules are fixed
        (1, 0.5, 1),
        ("1", 2.0, 1),
        (4, 2.0, 8),
        (16, 0.5, 8),
        ("12", 0.5, 6),  # values from the module files may be strings
        (4, 1.0, 4),
        (4, 0.1, 1),  # the minimum number of threads is 1
        (2, 0.4, 1),
        (4, 0.25, 1),
        (5, 0.5, 2),  # scaled values are truncated to an integer
    ],
)
def test_ResourceScaler_threads(threads, scale, expected):
    scaled_threads = ResourceScaler(threads=scale).scale("threads", threads)
    assert scaled_threads == expected
    assert isinstance(scaled_threads, int)
    assert scaled_threads >= 1


@pytest.mark.parametrize(
    "resource_type",
    ["mem_b", "mem_mb", "mem_gb", "mem_gib", "mem_pib", "MEM_MB", "Mem_Gb"],
)
def test_ResourceScaler_mem_types(resource_type):
    scaled_mem = ResourceScaler(mem=0.5).scale(resource_type, 4000)
    assert scaled_mem == 2000
    assert isinstance(scaled_mem, int)


@pytest.mark.parametrize(
    "mem, scale, expected",
    [
        (4000, 1.0, 4000),
        (4000, 0.5, 2000),
        ("16000", 2.0, 32000),  # values from the module files may be strings
        (2000, 0.0005, 1),  # the smallest scaled value that is not zero
        (5, 0.5, 2),  # scaled values are truncated to an integer
    ],
)
def test_ResourceScaler_mem(mem, scale, expected):
    assert ResourceScaler(mem=scale).scale("mem_mb", mem) == expected


@pytest.mark.parametrize("mem, scale", [(2000, 0.0001), (1, 0.5), ("100", 0.001)])
def test_ResourceScaler_mem_zero_w_error(mem, scale):
    with pytest.raises(Exception, match="--scale-mem"):
        ResourceScaler(mem=scale).scale("mem_mb", mem, rule_name="test_rule")


def test_ResourceScaler_mem_error_names_rule():
    with pytest.raises(Exception, match="test_rule"):
        ResourceScaler(mem=0.5).scale("mem_mb", 1, rule_name="test_rule")


def test_ResourceScaler_unscaled_resources_unchanged():
    scaler = ResourceScaler(threads=2.0, mem=2.0)

    # Other resource types are never scaled
    assert scaler.scale("runtime", "10m") == "10m"
    assert scaler.scale("disk_mb", 500) == 500

    # Memory without a scale is returned unchanged
    assert ResourceScaler().scale("mem_mb", "4000") == "4000"
    assert ResourceScaler(threads=2.0).scale("mem_mb", "4000") == "4000"


@pytest.mark.parametrize("threads", [4, "4", 4.0])
def test_ResourceScaler_threads_always_int(threads):
    # Threads are returned as an integer, even if they are not scaled
    for scaler in [ResourceScaler(), ResourceScaler(mem=2.0), ResourceScaler(threads=1.0)]:
        scaled_threads = scaler.scale("threads", threads)
        assert scaled_threads == 4
        assert isinstance(scaled_threads, int)


def test_ResourceScaler_threads_and_mem_are_independent():
    scaler = ResourceScaler(threads=0.5, mem=2.0)
    assert scaler.scale("threads", 8) == 4
    assert scaler.scale("mem_mb", 8000) == 16000


@pytest.mark.parametrize("resource_type", ["threads", "mem_mb"])
def test_ResourceScaler_non_numeric_value_w_error(resource_type):
    with pytest.raises(ValueError):
        ResourceScaler(threads=2.0, mem=2.0).scale(resource_type, "not_a_number")


@pytest.mark.parametrize(
    "rule_orders, rules_to_link, expected",
    [
        (
            ["rule_a > rule_b"],
            ["rule_a", "rule_b"],
            ["ruleorder: link_rule_a > link_rule_b > rule_a > rule_b\n"],
        ),
        (
            ["rule_a < rule_b"],
            ["rule_b", "rule_a"],
            ["ruleorder: link_rule_a < link_rule_b < rule_a < rule_b\n"],
        ),
        # Only one linked rule is in the rule order
        (["rule_a > rule_b"], ["rule_a"], []),
        # Only the rule order with two linked rules is used
        (
            ["rule_a > rule_b", "rule_c > rule_d"],
            ["rule_a", "rule_b"],
            ["ruleorder: link_rule_a > link_rule_b > rule_a > rule_b\n"],
        ),
        # A linked rule name that is part of another rule name is not a match
        (["bwa_index > map"], ["index", "map"], []),
        (
            ["bwa_index > index"],
            ["bwa_index", "index"],
            ["ruleorder: link_bwa_index > link_index > bwa_index > index\n"],
        ),
    ],
)
def test_SnakePipelineIO_orderLinkedRules(rule_orders, rules_to_link, expected):
    assert SnakePipelineIO._orderLinkedRules(rule_orders, rules_to_link) == expected


@pytest.mark.parametrize(
    "rule_orders, rules_to_link, error_match",
    [
        (["rule_a > rule_b < rule_c"], ["rule_a", "rule_b"], "ambiguous"),
    ],
)
def test_SnakePipelineIO_orderLinkedRules_w_error(
    rule_orders, rules_to_link, error_match
):
    with pytest.raises(ValueError, match=error_match):
        SnakePipelineIO._orderLinkedRules(rule_orders, rules_to_link)


@pytest.mark.parametrize(
    "module_filename, error_match",
    [
        ("missing_module.smk", "Unable to open"),
        ("missing_module", "Unable to open"),
    ],
)
def test_SnakePipelineIO_exit_w_error_in_block(module_filename, error_match):
    test_dir = tempfile.mkdtemp()
    singularity_dir = tempfile.mkdtemp()

    snakemake_job_prefix = os.path.join(test_dir, "test")

    os.makedirs(snakemake_job_prefix)

    # The error in the block should not be replaced by an error from closing the pipeline
    with pytest.raises(IOError, match=error_match):
        with SnakePipelineIO.open(
            workflow_dir=snakemake_job_prefix,
            pipeline_storage_dir="tests/files/snakemakeIO",
            scale_threads=1.0,
            scale_mem=1.0,
            singularity_dir=singularity_dir,
            indent_style="\t",
            overwrite=True,
        ) as test_pipeline:
            test_pipeline.addModule(module_filename)

    # Confirm the pipeline file was closed
    assert test_pipeline._pipe_file.closed


@pytest.mark.parametrize("scale_arg", ["scale_threads", "scale_mem"])
@pytest.mark.parametrize("scale_value", [0, 0.0])
def test_SnakePipelineIO_w_zero_scale(scale_arg, scale_value):
    test_dir = tempfile.mkdtemp()
    singularity_dir = tempfile.mkdtemp()

    snakemake_job_prefix = os.path.join(test_dir, "test")

    os.makedirs(snakemake_job_prefix)

    # A scale of zero should be rejected
    with pytest.raises(Exception):
        SnakePipelineIO.open(
            workflow_dir=snakemake_job_prefix,
            pipeline_storage_dir="tests/files/snakemakeIO",
            singularity_dir=singularity_dir,
            **{scale_arg: scale_value},
        )


@pytest.mark.parametrize("missing_dir", ["modules", "scripts"])
def test_SnakePipelineIO_w_missing_storage_dir_keeps_snakefile(missing_dir):
    test_dir = tempfile.mkdtemp()
    singularity_dir = tempfile.mkdtemp()

    snakemake_job_prefix = os.path.join(test_dir, "test")
    pipeline_storage_dir = os.path.join(test_dir, "storage")

    os.makedirs(snakemake_job_prefix)

    # Create the storage directories, except the missing one
    for storage_dir in ["modules", "scripts"]:
        if storage_dir != missing_dir:
            os.makedirs(os.path.join(pipeline_storage_dir, storage_dir))

    # Create an existing snakefile
    snakefile_path = os.path.join(snakemake_job_prefix, "Snakefile")
    with open(snakefile_path, "w") as snakefile:
        snakefile.write("# existing snakefile\n")

    # Test if the function raises an error
    with pytest.raises(IOError, match="Unable to open"):
        SnakePipelineIO.open(
            workflow_dir=snakemake_job_prefix,
            pipeline_storage_dir=pipeline_storage_dir,
            singularity_dir=singularity_dir,
            overwrite=True,
        )

    # Confirm the existing snakefile was not truncated
    with open(snakefile_path) as snakefile:
        assert snakefile.read() == "# existing snakefile\n"


@pytest.mark.parametrize("quote", ['"', "'"])
def test_SnakeFileIO_container_and_script_quotes(tmp_path, quote):
    module_path = tmp_path / "test_module.smk"
    module_path.write_text(
        f"""rule all:
    input:
        "b.txt",


rule test:
    output:
        "b.txt",
    singularity:
        {quote}docker://ubuntu:22.04{quote}
    script:
        {quote}../scripts/run.py{quote}
"""
    )

    test_file = SnakeFileIO.open(str(module_path), singularity_dir=str(tmp_path))
    rule_text = [_r for _r in test_file._file_rules if _r.rule_name == "test"][
        0
    ]._rule_text

    # Confirm the container url and script path were updated once
    assert "docker://ubuntu:22.04" not in rule_text
    assert rule_text.count("ubuntu.22.04.sif") == 1
    assert rule_text.count('"../scripts/run.py"') == 1
    assert test_file._file_script_files == ["run.py"]


def test_SnakeFileIO_unquoted_script_w_error(tmp_path):
    module_path = tmp_path / "test_module.smk"
    module_path.write_text(
        """rule all:
    input:
        "b.txt",


rule test:
    output:
        "b.txt",
    script:
        run_script
"""
    )

    with pytest.raises(Exception, match="Unable to find a quoted path"):
        SnakeFileIO.open(str(module_path), singularity_dir=str(tmp_path))


def buildLinkPipeline():
    # Create a pipeline with only the attributes needed to link rules
    test_pipeline = SnakePipelineIO.__new__(SnakePipelineIO)
    test_pipeline._indent_style = "\t"
    test_pipeline._linked_rules = {}
    test_pipeline._pipeline_IO_attributes = {
        "rule_a": {"input": {}, "output": {"x": ['"x.txt"']}},
        "rule_b": {"input": {"x": ['"b_x.txt"']}, "output": {}},
        "rule_c": {"input": {"x": ['"c_x.txt"'], "y": ['"c_y.txt"']}, "output": {}},
        "rule_d": {"input": {"z": ['"d_z.txt"']}, "output": {}},
    }
    return test_pipeline


@pytest.mark.parametrize(
    "output_rules",
    [
        ["rule_d"],
        ["rule_b", "rule_d"],
        ["rule_d", "rule_b"],
    ],
)
def test_SnakePipelineIO_addSnakeLink_w_error(output_rules):
    test_pipeline = buildLinkPipeline()

    # The error should not depend on the position of the rule
    with pytest.raises(Exception, match="different attribute names: rule_a, rule_d"):
        test_pipeline.addSnakeLink({"input": "rule_a", "output": output_rules})


@pytest.mark.parametrize(
    "output_rules",
    [
        ["rule_b"],
        ["rule_b", "rule_c"],
        ["rule_c", "rule_b"],
    ],
)
def test_SnakePipelineIO_addSnakeLink_multiple_output_rules(output_rules):
    test_pipeline = buildLinkPipeline()
    test_pipeline.addSnakeLink({"input": "rule_a", "output": output_rules})

    # Confirm each output rule was linked to the input rule
    assert set(test_pipeline._linked_rules) == set(output_rules)
    for output_rule in output_rules:
        assert '"x.txt"' in test_pipeline._linked_rules[output_rule]


@pytest.mark.parametrize(
    "expand_str, wildcard",
    [
        ('expand("out/{sample}.txt", config["samples"])', "sample"),
        ('expand("out/{sample}_{read}.txt", sample=config["samples"])', "read"),
        ('expand("out/{sample}.txt", **config)', "sample"),
        ('expand("out/{id}.txt", sample_id=config["ids"])', "id"),
    ],
)
def test_SnakePipelineIO_addSnakeLink_unnamed_expand_wildcard(expand_str, wildcard):
    test_pipeline = buildLinkPipeline()
    test_pipeline._pipeline_IO_attributes["rule_b"]["input"]["x"] = [expand_str]

    with pytest.raises(Exception, match=f"No value found for wildcard {wildcard}"):
        test_pipeline.addSnakeLink({"input": "rule_a", "output": "rule_b"})


def test_SnakePipelineIO_addSnakeLink_named_expand_wildcard():
    test_pipeline = buildLinkPipeline()
    test_pipeline._pipeline_IO_attributes["rule_b"]["input"]["x"] = [
        'expand("out/{sample}.txt", sample=config["samples"])'
    ]
    test_pipeline.addSnakeLink({"input": "rule_a", "output": "rule_b"})

    assert "expand(" in test_pipeline._linked_rules["rule_b"]
