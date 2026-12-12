import pytest

from pipemake.pipelineIO import ConfigPipelinesIO, ConfigPipelineIO


@pytest.mark.parametrize(
    "config_yaml",
    [
        "tests/files/snakemakeIO_error/pipeline_version_error.yml",
        "tests/files/snakemakeIO_error/pipeline_parser_error.yml",
        "tests/files/snakemakeIO_error/pipeline_snakemake_error.yml",
        "tests/files/snakemakeIO_error/pipeline_smk_modules_error.yml",
    ],
)
def test_ConfigPipelineIO_w_error(config_yaml):
    with pytest.raises(Exception):
        ConfigPipelineIO.fromYAML(config_yaml)


@pytest.mark.parametrize(
    "config_path",
    ["tests/files/snakemakeIO/"],
)
def test_ConfigPipelinesIO_fromDirectory_wo_error(config_path):
    # Read in the pipeline configs
    configs = ConfigPipelinesIO.fromDirectory(config_path)

    # Check the pipeline configs
    assert isinstance(configs, ConfigPipelinesIO)
    assert len(configs) == 1
    assert "fastq-filter" in configs
    assert isinstance(configs["fastq-filter"], ConfigPipelineIO)


@pytest.mark.parametrize(
    "config_path",
    ["tests/files/snakemakeIO/configs"],
)
def test_ConfigPipelinesIO_fromDirectory_w_error(config_path):
    with pytest.raises(Exception):
        ConfigPipelinesIO.fromDirectory(config_path)


@pytest.mark.parametrize(
    "config_yaml",
    ["tests/files/snakemakeIO/configs/fastq_filter.yml"],
)
def test_ConfigPipelineIO_fromYAML_wo_error(config_yaml):
    # Read in the pipeline configs
    config = ConfigPipelineIO.fromYAML(config_yaml)

    # Check the pipeline configs
    assert isinstance(config, ConfigPipelineIO)
    assert config.name == "fastq-filter"
    assert config.version == 1.0


@pytest.mark.parametrize(
    "config_yaml",
    ["tests/files/snakemakeIO/configs/fastq_filter.yaml"],
)
def test_ConfigPipelineIO_fromYAML_w_error(config_yaml):
    with pytest.raises(Exception):
        ConfigPipelineIO.fromYAML(config_yaml)


@pytest.mark.parametrize(
    "config_yaml",
    ["tests/files/snakemakeIO/configs/fastq_filter.yml"],
)
def test_ConfigPipelineIO_fromYAML_parser_dict(config_yaml):
    # Read in the pipeline configs
    config = ConfigPipelineIO.fromYAML(config_yaml)

    assert "help" in config.parser_dict
    assert "arg-groups" in config.parser_dict
    assert "basic" in config.parser_dict["arg-groups"]
    assert "paths" in config.parser_dict["arg-groups"]
    assert "args" in config.parser_dict["arg-groups"]["basic"]
    assert "args" in config.parser_dict["arg-groups"]["paths"]
    assert "mutually-exclusive-args" in config.parser_dict["arg-groups"]["basic"]
    assert (
        "input-parser"
        in config.parser_dict["arg-groups"]["basic"]["mutually-exclusive-args"]
    )
    assert "fastq-wildcard" in config.parser_dict["arg-groups"]["basic"]["args"]
    assert "type" in config.parser_dict["arg-groups"]["basic"]["args"]["fastq-wildcard"]
    assert "help" in config.parser_dict["arg-groups"]["basic"]["args"]["fastq-wildcard"]
    assert (
        "mutually-exclusive"
        in config.parser_dict["arg-groups"]["basic"]["args"]["fastq-wildcard"]
    )
    assert "int-range-test" in config.parser_dict["arg-groups"]["basic"]["args"]
    assert "float-range-test" in config.parser_dict["arg-groups"]["basic"]["args"]


@pytest.mark.parametrize(
    "config_yaml",
    ["tests/files/snakemakeIO/configs/fastq_filter.yml"],
)
def test_ConfigPipelineIO_fromYAML_setup_dict(config_yaml):
    # Read in the pipeline configs
    config = ConfigPipelineIO.fromYAML(config_yaml)

    assert "fastq_input" in config._setup_dict
    assert "methods" in config._setup_dict["fastq_input"]
    assert "wildcard_str" in config._setup_dict["fastq_input"]["methods"]
    assert "table_file" in config._setup_dict["fastq_input"]["methods"]
    assert "args" in config._setup_dict["fastq_input"]
    assert set(
        [
            "standardized_filename",
            "copy_method",
            "sample_keywords",
            "gzipped",
        ]
    ) == set(config._setup_dict["fastq_input"]["args"].keys())


@pytest.mark.parametrize(
    "config_yaml",
    ["tests/files/snakemakeIO/configs/fastq_filter.yml"],
)
def test_ConfigPipelineIO_fromYAML_snakefiles(config_yaml):
    # Read in the pipeline configs
    config = ConfigPipelineIO.fromYAML(config_yaml)

    assert "fastq_filter_fastp" in config._snakefiles


@pytest.mark.parametrize(
    "standardized_filename, standardized_value",
    [
        ("in/my-file.txt", "in/my-file.txt"),
        ("in/{sample-name}-reads.txt", "in/s1-reads.txt"),
    ],
)
def test_ConfigPipelineIO_setupPipeline_keeps_hyphens(
    tmp_path, standardized_filename, standardized_value
):
    # Create the input file
    input_file = tmp_path / "input.txt"
    input_file.write_text("")

    config = ConfigPipelineIO(
        {
            "pipeline": "test",
            "version": 1.0,
            "parser": {"arg-groups": {"basic": {"args": {}}}},
            "setup": {
                "test_input": {
                    "methods": {"file-str": "{input-file}"},
                    "args": {
                        "standardized_filename": standardized_filename,
                        "copy_method": "copy",
                    },
                }
            },
            "snakemake": {"modules": ["test"]},
        }
    )
    config.setupPipeline(
        {
            "workflow_dir": str(tmp_path / "workflow"),
            "input_file": str(input_file),
            "sample_name": "s1",
        }
    )

    # Hyphens outside of the argument names must be kept
    assert config.setup_pipeline_args["test_input"] == standardized_value
    assert (tmp_path / "workflow" / standardized_value).is_file()
