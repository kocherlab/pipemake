import pytest
import os
import tempfile
import itertools
import logging

from pipemake.wildcardIO import WildcardIO


@pytest.mark.parametrize(
    "wildcard_str",
    [
        "tests/files/wildcardIO/{sample}_{read}.fq",
    ],
)
def test_WildcardIO_fromStr_w_error(wildcard_str):
    with pytest.raises(Exception):
        WildcardIO.fromStr(wildcard_str)


@pytest.mark.parametrize(
    "wildcard_str",
    ["tests/files/wildcardIO/{sample}_{read}.fq.gz"],
)
def test_WildcardIO_fromStr(wildcard_str):
    test_wildcard = WildcardIO.fromStr(wildcard_str)

    assert test_wildcard.wildcard_str == wildcard_str
    assert "sample" in test_wildcard.wildcard_dict
    assert "read" in test_wildcard.wildcard_dict

    sample_set = set(test_wildcard.wildcard_dict["sample"])
    assert sample_set == set(["test1", "test2"]) and len(sample_set) == 2

    read_set = set(test_wildcard.wildcard_dict["read"])
    assert read_set == set(["R1", "R2"]) and len(read_set) == 2


@pytest.mark.parametrize(
    "wildcard_str",
    ["tests/files/wildcardIO/{sample}_{read}.fq.gz"],
)
def test_WildcardIO_samples_w_error(wildcard_str):
    with pytest.raises(Exception):
        test_wildcard = WildcardIO.fromStr(wildcard_str)
        assert test_wildcard.samples == ["test1", "test2"]


@pytest.mark.parametrize(
    "wildcard_str, sample_wildcards",
    [("tests/files/wildcardIO/{sample}_{read}.fq.gz", ["sample", "read"])],
)
def test_WildcardIO_samples_wo_error(wildcard_str, sample_wildcards):
    test_wildcard = WildcardIO.fromStr(wildcard_str, sample_keywords=sample_wildcards)
    samples_dict = test_wildcard.samples
    assert "sample" in samples_dict
    assert set(samples_dict["sample"]) == set(["test1", "test2"])
    assert "read" in samples_dict
    assert set(samples_dict["read"]) == set(["R1", "R2"])


@pytest.mark.parametrize(
    "wildcard_str, sample_wildcard, copy_method",
    [
        ("tests/files/wildcardIO/{sample}_{read}.fq.gz", "sample", "symbolic_link"),
        ("tests/files/wildcardIO/{sample}_{read}.fq.gz", "sample", "copy"),
    ],
)
def test_WildcardIO_standardizedFiles(wildcard_str, sample_wildcard, copy_method):
    test_dir = tempfile.mkdtemp()
    test_wildcard = WildcardIO.fromStr(wildcard_str, sample_wildcard=sample_wildcard)
    test_wildcard.standardizedFiles(
        "{sample}_{read}.test.fq.gz", workflow_dir=test_dir, copy_method=copy_method
    )

    for sample, read in list(itertools.product(["test1", "test2"], ["R1", "R2"])):
        standardized_filename = f"{sample}_{read}.test.fq.gz"
        if copy_method == "symbolic_link":
            assert os.path.islink(os.path.join(test_dir, standardized_filename))
        elif copy_method == "copy":
            assert os.path.isfile(os.path.join(test_dir, standardized_filename))
        else:
            raise Exception(f"Unsupported copy method: {copy_method}")


@pytest.mark.parametrize(
    "wildcard_str, sample_wildcard, copy_method",
    [
        ("tests/files/wildcardIO/{sample}_{read}.fq.gz", "sample", "symbolic_link"),
        ("tests/files/wildcardIO/{sample}_{read}.fq.gz", "sample", "copy"),
    ],
)
def test_WildcardIO_returnPaths(wildcard_str, sample_wildcard, copy_method):
    test_wildcard = WildcardIO.fromStr(wildcard_str, sample_wildcard=sample_wildcard)
    if copy_method == "copy":
        assert test_wildcard.returnPaths(copy_method) == []
    else:
        assert test_wildcard.returnPaths(copy_method) == [
            os.path.abspath(os.path.dirname(wildcard_str))
        ]


@pytest.mark.parametrize(
    "wildcard_str",
    ["tests/files/{sample}/test_R1.fq.gz", "tests/{dir}/{sample}_{read}.fq.gz"],
)
def test_WildcardIO_fromStr_wildcard_in_directory(wildcard_str):
    with pytest.raises(Exception, match="only supported in the filename"):
        WildcardIO.fromStr(wildcard_str)


@pytest.mark.parametrize(
    "wildcard_str",
    [
        "tests/files/wildcardIO/{sample,[^_]+}_{read}.fq.gz",
        "tests/files/wildcardIO/{sample}_{read,R[12]}.fq.gz",
        "tests/files/wildcardIO/{sample,\\d{3}}_{read}.fq.gz",
    ],
)
def test_WildcardIO_fromStr_wildcard_constraint(wildcard_str):
    with pytest.raises(Exception, match="Wildcard constraints are not supported"):
        WildcardIO.fromStr(wildcard_str)


def test_WildcardIO_standardizedFiles_missing_combinations(tmp_path, caplog):
    # Create files where the wildcards are not always combined
    for filename in ["s0_L1.fq.gz", "s1_L2.fq.gz"]:
        (tmp_path / filename).touch()

    test_wildcard = WildcardIO.fromStr(str(tmp_path / "{sample}_{lane}.fq.gz"))

    with caplog.at_level(logging.WARNING):
        test_wildcard.standardizedFiles(
            "{sample}_{lane}.test.fq.gz",
            workflow_dir=str(tmp_path / "workflow"),
            copy_method="copy",
        )

    # Confirm one summary warning was logged, with the missing count and an example
    warnings = [_r.getMessage() for _r in caplog.records if "Unable to find" in _r.message]
    assert len(warnings) == 1
    assert "Unable to find 2 of 4 files" in warnings[0]


def test_WildcardIO_standardizedFiles_skips_subdirectory_values(tmp_path, caplog):
    # Create a file in a subdirectory that also matches the wildcard
    (tmp_path / "s0_L1.fq.gz").touch()
    (tmp_path / "sub").mkdir()
    (tmp_path / "sub" / "s0_L1.fq.gz").touch()

    with caplog.at_level(logging.WARNING):
        test_wildcard = WildcardIO.fromStr(str(tmp_path / "{sample}_{lane}.fq.gz"))

    # Confirm fromStr skipped the subdirectory value
    assert test_wildcard.wildcard_dict["sample"] == ["s0"]

    test_wildcard.standardizedFiles(
        "{sample}_{lane}.test.fq.gz",
        workflow_dir=str(tmp_path / "workflow"),
        copy_method="copy",
    )

    # Confirm only the file in the wildcard directory was standardized
    standardized_files = [_f.name for _f in (tmp_path / "workflow").rglob("*.test.fq.gz")]
    assert standardized_files == ["s0_L1.test.fq.gz"]
