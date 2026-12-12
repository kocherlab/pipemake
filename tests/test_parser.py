import argparse
import logging
import pytest

from pipemake.pipelineIO import ConfigPipelinesIO
from pipemake.parser import (
    PipelineParser,
    ValueRange,
    PositiveFloat,
    confirmDir,
    confirmFile,
    externalPath,
)


def buildArgParser(range_dict, num_type=int):
    """Build an argparse parser from a config-style range definition"""
    arg_args = PipelineParser._processArgRange(
        {"type": num_type, "help": "test arg", "range": range_dict}
    )
    parser = argparse.ArgumentParser()
    parser.add_argument("--value", **arg_args)
    return parser, arg_args


@pytest.mark.parametrize(
    "num_type, min_value, max_value, value, expected",
    [
        (int, 1, 10, "5", 5),
        (int, 1, 10, "1", 1),
        (int, 1, 10, "10", 10),
        (float, 0.0, 1.0, "0.5", 0.5),
        (float, 0.0, 1.0, "1", 1.0),
        (int, 1, None, "1000000", 1000000),
        (int, None, 10, "-100", -100),
        (float, 0.0, None, "0", 0.0),
    ],
)
def test_ValueRange_valid(num_type, min_value, max_value, value, expected):
    result = ValueRange(num_type, min_value, max_value)(value)
    assert result == expected
    assert isinstance(result, num_type)


@pytest.mark.parametrize(
    "num_type, min_value, max_value, value",
    [
        (int, 1, 10, "0"),
        (int, 1, 10, "11"),
        (int, 1, None, "0"),
        (int, None, 10, "11"),
        (float, 0.0, 1.0, "1.5"),
        (float, 0.0, 1.0, "-0.1"),
        (float, 0.0, 1.0, "nan"),
        (float, 0.0, None, "nan"),
        (float, None, 1.0, "nan"),
    ],
)
def test_ValueRange_out_of_range(num_type, min_value, max_value, value):
    with pytest.raises(argparse.ArgumentTypeError):
        ValueRange(num_type, min_value, max_value)(value)


@pytest.mark.parametrize(
    "num_type, value", [(int, "2.5"), (int, "abc"), (float, "abc")]
)
def test_ValueRange_invalid_number(num_type, value):
    with pytest.raises(argparse.ArgumentTypeError, match="not a valid"):
        ValueRange(num_type, 0, 10)(value)


def test_ValueRange_invalid_definition():
    with pytest.raises(TypeError):
        ValueRange(str, 0, 10)
    with pytest.raises(ValueError):
        ValueRange(int)


@pytest.mark.parametrize(
    "range_dict, num_type, valid, invalid, help_text",
    [
        ({"min": 1, "max": 10}, int, "5", "11", "supported range: 1 to 10"),
        ({"min": 1}, int, "1000", "0", "supported range: at least 1"),
        ({"max": 100}, int, "-5", "101", "supported range: at most 100"),
        ({"min": 0.0, "max": 0.5}, float, "0.25", "0.75", "supported range: 0.0 to 0.5"),
        ({"min": 0.0}, float, "3.5", "-0.5", "supported range: at least 0.0"),
    ],
)
def test_processArgRange(range_dict, num_type, valid, invalid, help_text):
    parser, arg_args = buildArgParser(range_dict, num_type)

    assert help_text in arg_args["help"]
    assert "range" not in arg_args
    assert parser.parse_args(["--value", valid]).value == num_type(valid)
    with pytest.raises(SystemExit):
        parser.parse_args(["--value", invalid])


@pytest.mark.parametrize(
    "range_dict",
    [
        {},
        {"min": None},
        {"min": None, "max": None},
        {"min": "one"},
        {"max": "ten"},
        {"min": True},
        {"min": 10, "max": 1},
        {"minimum": 1},
        {"min": 1, "maximum": 10},
    ],
)
def test_processArgRange_invalid_range(range_dict):
    with pytest.raises(Exception):
        buildArgParser(range_dict)


def test_processArgRange_non_dict_range_skipped():
    arg_args = {"type": int, "help": "test arg", "range": "1-10"}
    assert PipelineParser._processArgRange(arg_args) is arg_args


@pytest.mark.parametrize(
    "value, expected",
    [("1", 1.0), ("0.5", 0.5), ("0.001", 0.001), ("2.5", 2.5), ("10", 10.0)],
)
def test_PositiveFloat_valid(value, expected):
    assert PositiveFloat(value) == expected


@pytest.mark.parametrize(
    "value", ["0", "0.0", "-1", "-0.5", "nan", "inf", "-inf", "abc", ""]
)
def test_PositiveFloat_invalid(value):
    with pytest.raises(argparse.ArgumentTypeError):
        PositiveFloat(value)


@pytest.mark.parametrize(
    "type_name, expected", [("str", str), ("int", int), ("float", float)]
)
def test_processArgType(type_name, expected):
    arg_args = PipelineParser._processArgType({"type": type_name})
    assert arg_args["type"] is expected


@pytest.mark.parametrize("type_name", ["strr", "Int", ""])
def test_processArgType_unknown_type(type_name):
    with pytest.raises(ValueError, match="Unable to locate type"):
        PipelineParser._processArgType({"type": type_name})


@pytest.mark.parametrize("type_name", [5, None, ["str"]])
def test_processArgType_non_string_type(type_name):
    with pytest.raises(AttributeError):
        PipelineParser._processArgType({"type": type_name})


def test_processArgType_bool():
    with pytest.raises(ValueError, match="store_true"):
        PipelineParser._processArgType({"type": "bool"})


@pytest.mark.parametrize(
    "action, missing_path, error_text",
    [
        (confirmDir, "missing_dir", "Unable to find directory"),
        (confirmFile, "missing_file.txt", "Unable to find file"),
        (externalPath, "missing_dir/missing_file.txt", "parent directory"),
    ],
)
def test_path_actions_missing_path(
    tmp_path, capsys, action, missing_path, error_text
):
    parser = argparse.ArgumentParser()
    parser.add_argument("--path", action=action())

    with pytest.raises(SystemExit) as exit_info:
        parser.parse_args(["--path", str(tmp_path / missing_path)])

    assert exit_info.value.code == 2
    assert error_text in capsys.readouterr().err


@pytest.mark.parametrize(
    "action, filename",
    [
        (confirmDir, ""),
        (confirmFile, "test.txt"),
        (externalPath, "new_file.txt"),
    ],
)
def test_path_actions_valid_path(tmp_path, action, filename):
    parser = argparse.ArgumentParser()
    parser.add_argument("--path", action=action())

    # Create the file, if needed
    test_path = tmp_path / filename
    if action is confirmFile:
        test_path.touch()

    assert parser.parse_args(["--path", str(test_path)]).path == str(test_path)


@pytest.mark.parametrize(
    "arg_name, expected_section",
    [
        ("--required-flag", "required"),
        ("--required-a", "required"),
        ("--required-b", "required"),
        ("--optional-flag", "optional"),
        ("--plain-flag", "optional"),
        ("--optional-a", "optional"),
        ("--optional-b", "optional"),
    ],
)
def test_PipelineParser_required_status_help_section(
    tmp_path, capsys, arg_name, expected_section
):
    config_dir = tmp_path / "configs"
    config_dir.mkdir()
    (config_dir / "test_pipeline.yml").write_text(
        """
pipeline: test-pipeline
version: 1.0
parser:
  help: Test required status
  arg-groups:
    basic:
      mutually-exclusive-args:
        required-group:
          required: True
        optional-group:
          required: False
      args:
        required-flag:
          help: "Required flag"
          type: str
          required: True
        optional-flag:
          help: "Optional flag"
          type: str
          required: False
        plain-flag:
          help: "Plain flag"
          type: str
        required-a:
          help: "Required group a"
          type: str
          mutually-exclusive: "required-group"
        required-b:
          help: "Required group b"
          type: str
          mutually-exclusive: "required-group"
        optional-a:
          help: "Optional group a"
          type: str
          mutually-exclusive: "optional-group"
        optional-b:
          help: "Optional group b"
          type: str
          mutually-exclusive: "optional-group"
snakemake:
  modules:
    - fastq_filter_fastp
"""
    )

    # Create the pipeline parser and print the help text
    pipeline_parser = PipelineParser.create(
        ConfigPipelinesIO.fromDirectory(str(tmp_path))
    )
    with pytest.raises(SystemExit):
        pipeline_parser._pipeline_parser.parse_args(["test-pipeline", "--help"])

    # Split the help text into the required and optional sections
    help_text = capsys.readouterr().out
    required_text, optional_text = help_text.split("test-pipeline optional arguments:")

    # Confirm the argument is listed in the expected section
    if expected_section == "required":
        assert f"{arg_name} " in required_text
        assert f"\n  {arg_name} " not in optional_text
    else:
        assert f"\n  {arg_name} " in optional_text
        assert f"\n  {arg_name} " not in required_text


@pytest.mark.parametrize("function_key", ["function", "Function", "FUNCTION"])
def test_processArgDefaults_suffix_function_key(function_key):
    arg_args = PipelineParser._processArgDefaults(
        {"default": {"str": "x", "suffix": [{function_key: "jobRandomString"}]}}
    )
    assert arg_args["default"].startswith("x_")
    assert len(arg_args["default"]) > len("x_")


@pytest.mark.parametrize("function_name", ["jobTimeStamp", "jobRandomString"])
def test_processArgDefaults_suffix_function(function_name):
    arg_args = PipelineParser._processArgDefaults(
        {"default": {"str": "x", "suffix": [{"function": function_name}]}}
    )
    assert arg_args["default"].startswith("x_")
    assert len(arg_args["default"]) > len("x_")


@pytest.mark.parametrize(
    "suffix, error_message",
    [
        ({"function": "notAFunction"}, "Function not supported: notAFunction"),
        ({"str": "notAFunction"}, "Suffix dict not supported"),
    ],
)
def test_processArgDefaults_suffix_dict_w_error(suffix, error_message):
    with pytest.raises(Exception, match=error_message):
        PipelineParser._processArgDefaults(
            {"default": {"str": "x", "suffix": [suffix]}}
        )


@pytest.mark.parametrize(
    "arg_options, warned",
    [
        ("", False),
        ("required: True", False),
        ("required: False", True),
        ('default: "ref"', True),
        ('required: False\n          default: "ref"', True),
    ],
)
def test_PipelineParser_externalPath_overridden_options_warning(
    tmp_path, caplog, arg_options, warned
):
    config_dir = tmp_path / "configs"
    config_dir.mkdir()
    (config_dir / "test_pipeline.yml").write_text(
        f"""
pipeline: test-pipeline
version: 1.0
parser:
  help: Test externalPath options
  arg-groups:
    basic:
      args:
        external-path:
          help: "External path"
          type: str
          action: externalPath
          {arg_options}
snakemake:
  modules:
    - fastq_filter_fastp
"""
    )

    with caplog.at_level(logging.WARNING):
        PipelineParser.create(ConfigPipelinesIO.fromDirectory(str(tmp_path)))

    # Confirm the warning is only logged when options will be overridden
    warnings = [
        _r.getMessage() for _r in caplog.records if "externalPath" in _r.getMessage()
    ]
    assert len(warnings) == (1 if warned else 0)
