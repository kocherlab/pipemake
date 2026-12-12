import gzip
import pytest
import os
import tempfile
import itertools

from pipemake.fileIO import checkIfGzipped, FileIO, TableIO


@pytest.mark.parametrize(
    "filename, expected",
    [
        ("tests/files/fileIO/bgzip.gz", True),
        ("tests/files/fileIO/gzip.gz", True),
        ("tests/files/fileIO/text.txt", False),
    ],
)
def test_checkIfGzipped(filename, expected):
    assert checkIfGzipped(filename) == expected


@pytest.mark.parametrize(
    "filename",
    ["tests/files/fileIO/test1_R1.fq", "tests/files/fileIO/test1_R2.fq"],
)
def test_FileIO_exists_wo_error(filename):
    try:
        FileIO.create(filename)
    except IOError:
        pytest.fail("FileIO.create() raised an error when opening a valid file.")


@pytest.mark.parametrize(
    "filename",
    ["tests/files/fileIO/test2_R1.fq", "tests/files/fileIO/test2_R2.fq"],
)
def test_FileIO_exists_w_error(filename):
    with pytest.raises(IOError):
        FileIO.create(filename)


@pytest.mark.parametrize(
    "filename, is_gzipped, standardized_filename, gzipped, copy_method",
    [
        ("tests/files/fileIO/test1_R1.fq", False, "test1_R1.fq", True, "symbolic_link"),
        (
            "tests/files/fileIO/test1_R1.fq.gz",
            True,
            "test1_R1.fq",
            True,
            "symbolic_link",
        ),
        (
            "tests/files/fileIO/test1_R1.fq",
            False,
            "test1_R1.fq",
            False,
            "symbolic_link",
        ),
        (
            "tests/files/fileIO/test1_R1.fq.gz",
            True,
            "test1_R1.fq",
            False,
            "symbolic_link",
        ),
        ("tests/files/fileIO/test1_R1.fq", False, "test1_R1.fq", None, "symbolic_link"),
        (
            "tests/files/fileIO/test1_R1.fq.gz",
            True,
            "test1_R1.fq",
            None,
            "symbolic_link",
        ),
        ("tests/files/fileIO/test1_R1.fq.gz", True, "test1_R1.fq", True, "copy"),
        ("tests/files/fileIO/test1_R1.fq", False, "test1_R1.fq", True, "copy"),
        ("tests/files/fileIO/test1_R1.fq", False, "test1_R1.fq", False, "copy"),
    ],
)
def test_FileIO_standardize(
    filename, is_gzipped, standardized_filename, gzipped, copy_method
):
    test_dir = tempfile.mkdtemp()
    test_File = FileIO.create(filename)
    test_File.standardize(
        standardized_filename,
        workflow_dir=test_dir,
        gzipped=gzipped,
        copy_method=copy_method,
    )

    # Test the copy method
    if copy_method == "copy":
        assert os.path.isfile(os.path.join(test_dir, standardized_filename))
        return

    # Test the symbolic link methods
    if is_gzipped is True and gzipped is True:
        assert os.path.islink(os.path.join(test_dir, standardized_filename))

    elif is_gzipped is False and gzipped is True:
        assert not os.path.islink(os.path.join(test_dir, standardized_filename))
        assert os.path.isfile(os.path.join(test_dir, standardized_filename))

    elif is_gzipped is False and gzipped is False:
        assert os.path.islink(os.path.join(test_dir, standardized_filename))

    elif is_gzipped is True and gzipped is False:
        assert not os.path.islink(os.path.join(test_dir, standardized_filename))
        assert os.path.isfile(os.path.join(test_dir, standardized_filename))

    elif is_gzipped is True and gzipped is None:
        assert os.path.islink(os.path.join(test_dir, standardized_filename))

    elif is_gzipped is False and gzipped is None:
        assert os.path.islink(os.path.join(test_dir, standardized_filename))


@pytest.mark.parametrize(
    "filename, copy_method",
    [
        ("tests/files/fileIO/test1_R1.fq", "symbolic_link"),
        ("tests/files/fileIO/test1_R1.fq", "copy"),
    ],
)
def test_FileIO_returnPaths(filename, copy_method):
    test_File = FileIO.create(filename)
    if copy_method == "copy":
        assert test_File.returnPaths(copy_method) == []
    else:
        assert test_File.returnPaths(copy_method) == [
            os.path.dirname(test_File.filename)
        ]


@pytest.mark.parametrize(
    "filename",
    ["tests/files/fileIO/test_table2.tsv"],
)
def test_TableIO_no_table_error(filename):
    with pytest.raises(IOError):
        TableIO.fromFilenameStr(filename)

@pytest.mark.parametrize(
    "filename",
    ["tests/files/fileIO/test_table_dup_files.tsv"]
)
def test_TableIO_table_dup_file_error(filename):
    test_dir = tempfile.mkdtemp()
    with pytest.raises(Exception):
        test_seqtable = TableIO.fromFilenameStr(filename, sample_keywords=["samples"])
        test_seqtable.standardizedFiles("{samples}_{reads}.test.fq.gz", workflow_dir=test_dir, copy_method="symbolic_link")

@pytest.mark.parametrize(
    "filename",
    ["tests/files/fileIO/test_table.tsv"],
)
def test_TableIO_fromFilenameStr(filename):
    test_seqtable = TableIO.fromFilenameStr(filename, sample_keywords=["samples"])
    assert "samples" in test_seqtable.samples
    assert set(test_seqtable.samples["samples"]) == set(["test1", "test2"])
    assert "reads" in test_seqtable.samples
    assert set(test_seqtable.samples["reads"]) == set(["R1", "R2"])
    assert test_seqtable._sample_keywords == ["samples"]
    assert test_seqtable._file_columns == {"reads"}
    assert test_seqtable._table_columns == {"samples", "reads"}


@pytest.mark.parametrize(
    "filename",
    ["tests/files/fileIO/fasta_table.tsv"],
)
def test_TableIO_unique_column(filename):
    test_dir = tempfile.mkdtemp()
    test_seqtable = TableIO.fromFilenameStr(filename, sample_keywords=["genomes"])
    assert "genomes" in test_seqtable.samples
    assert set(test_seqtable.samples["genomes"]) == set(["genome1", "genome2"])
    assert test_seqtable._sample_keywords == ["genomes"]
    assert test_seqtable._file_columns == {"filename"}
    assert test_seqtable._table_columns == {"genomes"}

    test_seqtable.standardizedFiles(
        "{genomes}.fa", workflow_dir=test_dir, copy_method="symbolic_link"
    )
    assert os.path.islink(os.path.join(test_dir, "genome1.fa"))
    assert os.path.islink(os.path.join(test_dir, "genome2.fa"))

    for genome in ["genome1", "genome2"]:
        with open(os.path.join(test_dir, f"{genome}.fa")) as genome_file:
            assert (
                genome_file.read()
                == f">{genome.capitalize()}.1\nATCG\n>{genome.capitalize()}.2\nATCG"
            )


@pytest.mark.parametrize(
    "filename",
    ["tests/files/fileIO/id_table.tsv"],
)
def test_TableIO_no_file_column(filename):
    test_seqtable = TableIO.fromFilenameStr(filename, sample_keywords=["samples"])
    assert "samples" in test_seqtable.samples
    assert set(test_seqtable.samples["samples"]) == set(
        ["SRR000001", "SRR000002", "SRR000003", "SRR000004"]
    )
    assert test_seqtable._sample_keywords == ["samples"]
    assert test_seqtable._file_columns == set()
    assert test_seqtable._table_columns == {"samples"}


@pytest.mark.parametrize(
    "filename, copy_method",
    [
        ("tests/files/fileIO/test_table.tsv", "symbolic_link"),
        ("tests/files/fileIO/test_table.tsv", "copy"),
    ],
)
def test_TableIO_standardizedFiles(filename, copy_method):
    test_dir = tempfile.mkdtemp()
    test_seqtable = TableIO.fromFilenameStr(filename, sample_keywords=["samples"])
    test_seqtable.standardizedFiles(
        "{samples}_{reads}.test.fq.gz", workflow_dir=test_dir, copy_method=copy_method
    )

    for samples, reads in list(itertools.product(["test1", "test2"], ["R1", "R2"])):
        standardized_filename = f"{samples}_{reads}.test.fq.gz"
        if copy_method == "symbolic_link":
            assert os.path.islink(os.path.join(test_dir, standardized_filename))
        elif copy_method == "copy":
            assert os.path.isfile(os.path.join(test_dir, standardized_filename))
        else:
            raise Exception(f"Unsupported copy method: {copy_method}")


@pytest.mark.parametrize(
    "filename, copy_method",
    [
        ("tests/files/fileIO/test_table.tsv", "symbolic_link"),
        ("tests/files/fileIO/test_table.tsv", "copy"),
    ],
)
def test_TableIO_returnPaths(filename, copy_method):
    test_seqtable = TableIO.fromFilenameStr(filename, sample_keywords=["samples"])
    if copy_method == "copy":
        assert test_seqtable.returnPaths(copy_method) == []
    else:
        assert test_seqtable.returnPaths(copy_method) == [
            os.path.abspath(os.path.dirname(filename))
        ]


@pytest.mark.parametrize(
    "filename, copy_method",
    [
        ("tests/files/fileIO/id_table.tsv", "symbolic_link"),
        ("tests/files/fileIO/id_table.tsv", "copy"),
    ],
)
def test_TableIO_returnPaths_no_file_column(filename, copy_method):
    test_seqtable = TableIO.fromFilenameStr(filename, sample_keywords=["samples"])
    assert test_seqtable.returnPaths(copy_method) == []


@pytest.mark.parametrize(
    "filename",
    ["tests/files/fileIO/test_table.tsv"],
)
def test_TableIO_returnSamples(filename):
    test_seqtable = TableIO.fromFilenameStr(filename, sample_keywords=["samples"])
    assert test_seqtable.returnSamples()["samples"] == ["test1", "test2"]


@pytest.mark.parametrize("column", ["libtype", "reads_type", "treads"])
def test_TableIO_standardizedFiles_column_name_contains_file_column(tmp_path, column):
    # Create the sequence files and a table with a column that is not a file column
    for filename in ["test1_R1.fq", "test1_R2.fq"]:
        (tmp_path / filename).write_text("")
    table_filename = tmp_path / "table.tsv"
    table_filename.write_text(
        f"samples\t{column}\treads:R1\treads:R2\n"
        f"test1\tpaired\t{tmp_path}/test1_R1.fq\t{tmp_path}/test1_R2.fq\n"
    )

    test_seqtable = TableIO.fromFilenameStr(
        str(table_filename), sample_keywords=["samples"]
    )
    test_seqtable.standardizedFiles(
        "{samples}_{" + column + "}_{reads}.fq", workflow_dir=str(tmp_path / "out")
    )

    # The column must be a wildcard value, and not mistaken for a file column
    assert test_seqtable._file_columns == {"reads"}
    assert test_seqtable.returnPaths() == [str(tmp_path)]
    for reads in ["R1", "R2"]:
        assert os.path.islink(tmp_path / "out" / f"test1_paired_{reads}.fq")


@pytest.mark.parametrize(
    "column", ["original_filename", "filename_note", "old_filename_v2"]
)
def test_TableIO_filename_column_name_contains_filename(tmp_path, column):
    # Create a table with a filename column and a column that only contains "filename"
    (tmp_path / "test1.fq").write_text("")
    table_filename = tmp_path / "table.tsv"
    table_filename.write_text(
        f"samples\tfilename\t{column}\n"
        f"test1\t{tmp_path}/test1.fq\tnote\n"
    )

    test_seqtable = TableIO.fromFilenameStr(
        str(table_filename), sample_keywords=["samples"]
    )

    # Only the filename column is a file column
    assert test_seqtable._file_columns == {"filename"}
    assert column in test_seqtable._table_columns


@pytest.mark.parametrize(
    "file_bytes",
    [
        b"@read1\nACGT\n+\nIIII\n",
        b"@read1\r\nACGT\r\n+\r\nIIII\r\n",
        b"@read1\nACGT\xff\xfe\n+\nIIII\n",
    ],
)
def test_FileIO_standardize_compress_keeps_bytes(tmp_path, file_bytes):
    test_file = tmp_path / "test.fq"
    test_file.write_bytes(file_bytes)

    # Compress the file
    FileIO.create(str(test_file)).standardize(
        "test.fq.gz",
        workflow_dir=str(tmp_path / "workflow"),
        gzipped=True,
        copy_method="copy",
    )

    # Confirm the bytes are unchanged
    with gzip.open(tmp_path / "workflow" / "test.fq.gz", "rb") as f_in:
        assert f_in.read() == file_bytes


@pytest.mark.parametrize(
    "sample_keywords",
    [["bogus"], ["samples", "bogus"], ["bogus", "samples"]],
)
def test_TableIO_missing_sample_keyword(sample_keywords):
    with pytest.raises(Exception, match="Unable to assign sample column"):
        TableIO.fromFilenameStr(
            "tests/files/fileIO/test_table.tsv", sample_keywords=sample_keywords
        )


@pytest.mark.parametrize(
    "columns",
    [["samples", "reads:R1:x"], ["samples", "reads:R1", "reads:R2:x"]],
)
def test_TableIO_column_w_multiple_colons(tmp_path, columns):
    table_path = tmp_path / "test_table.tsv"
    table_path.write_text(
        "\t".join(columns) + "\n" + "\t".join(["test1"] + ["file.fq"] * (len(columns) - 1)) + "\n"
    )

    with pytest.raises(Exception, match="one colon"):
        TableIO.fromFilenameStr(str(table_path), sample_keywords=["samples"])
