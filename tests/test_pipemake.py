import os
import pytest
import shutil
import tempfile
import unittest.mock


import pipemake
from pipemake.pipemake import main


@pytest.mark.parametrize(
    "wildcard_str",
    [
        "tests/files/wildcardIO/{samples}_{reads}.fq.gz",
    ],
)
def test_pipemake_main_wildcard_wo_error(wildcard_str):
    test_dir = tempfile.mkdtemp()
    os.environ["PM_SNAKEMAKE_DIR"] = "tests/files/snakemakeIO"

    # Assign the workflor prefix
    workflow_prefix = os.path.join(test_dir, "test_workflow")

    # Create the test path
    test_prefix = os.path.join(test_dir, "test_dir")
    os.makedirs(test_prefix, exist_ok=True)

    # Assign the command line arguments
    test_cmd = [
        "",
        "fastq-filter",
        "--fastq-wildcard",
        wildcard_str,
        "--workflow-dir",
        workflow_prefix,
        "--resource-yml",
        "--path-test",
        test_prefix,
    ]

    # Run pipemake with the test command
    with unittest.mock.patch("sys.argv", test_cmd):
        main()

    # Check if the workflow files were created
    assert os.path.isfile(f"{workflow_prefix}/Snakefile")
    assert os.path.isfile(f"{workflow_prefix}/config.yml")
    assert os.path.isdir(f"{workflow_prefix}")
    assert os.path.isfile(f"{workflow_prefix}/pipemake/pipeline.log")
    assert os.path.isdir(f"{workflow_prefix}/pipemake")
    assert os.path.isdir(f"{workflow_prefix}/pipemake/backups")
    assert os.path.isfile(f"{workflow_prefix}/pipemake/backups/Snakefile.bkp")
    assert os.path.isfile(f"{workflow_prefix}/pipemake/backups/config.yml.bkp")
    assert os.path.isfile(f"{workflow_prefix}/pipemake/backups/resources.yml.bkp")
    assert os.path.isdir(f"{workflow_prefix}/pipemake/modules")
    assert os.path.isfile(f"{workflow_prefix}/pipemake/modules/fastq_filter_fastp.smk")
    assert not os.path.isfile(f"{workflow_prefix}/pipemake/modules/test_script.smk")
    assert os.path.isdir(f"{workflow_prefix}/pipemake/modules")
    assert os.path.isdir(f"{workflow_prefix}/FASTQ/Unfiltered")


@pytest.mark.parametrize(
    "table_str",
    [
        "tests/files/fileIO/test_table.tsv",
    ],
)
def test_pipemake_main_table_wo_error(table_str):
    test_dir = tempfile.mkdtemp()
    os.environ["PM_SNAKEMAKE_DIR"] = "tests/files/snakemakeIO"

    # Assign the workflow prefix
    workflow_prefix = os.path.join(test_dir, "test_workflow")

    # Create the test path
    test_prefix = os.path.join(test_dir, "test_dir")
    os.makedirs(test_prefix, exist_ok=True)

    # Assign the command line arguments
    test_cmd = [
        "",
        "fastq-filter",
        "--fastq-table",
        table_str,
        "--workflow-dir",
        workflow_prefix,
        "--resource-yml",
        "--dir-test",
        "tests/files/fileIO",
        "--path-test",
        test_prefix,
    ]

    # Run pipemake with the test command
    with unittest.mock.patch("sys.argv", test_cmd):
        main()

    # Check if the workflow files were created
    assert os.path.isfile(f"{workflow_prefix}/Snakefile")
    assert os.path.isfile(f"{workflow_prefix}/config.yml")
    assert os.path.isfile(f"{workflow_prefix}/pipemake/pipeline.log")
    assert os.path.isdir(f"{workflow_prefix}/pipemake")
    assert os.path.isfile(f"{workflow_prefix}/pipemake/backups/Snakefile.bkp")
    assert os.path.isfile(f"{workflow_prefix}/pipemake/backups/config.yml.bkp")
    assert os.path.isfile(f"{workflow_prefix}/pipemake/backups/resources.yml.bkp")
    assert os.path.isdir(f"{workflow_prefix}/pipemake/backups")
    assert os.path.isfile(f"{workflow_prefix}/pipemake/modules/fastq_filter_fastp.smk")
    assert os.path.isfile(f"{workflow_prefix}/pipemake/modules/test_script.smk")
    assert os.path.isdir(f"{workflow_prefix}/pipemake/modules")
    assert os.path.isdir(f"{workflow_prefix}/FASTQ/Unfiltered")

    with open(f"{workflow_prefix}/config.yml") as f:
        for line in f:
            print(line)


@pytest.mark.parametrize(
    "table_str",
    [
        "tests/files/fileIO/test_table2.tsv",
    ],
)
def test_pipemake_main_table_w_error(table_str):
    test_dir = tempfile.mkdtemp()
    os.environ["PM_SNAKEMAKE_DIR"] = "tests/files/snakemakeIO"

    # Assign the workflor prefix
    workflow_prefix = os.path.join(test_dir, "test_workflow")

    # Assign the command line arguments
    test_cmd = [
        "",
        "fastq-filter",
        "--fastq-table",
        table_str,
        "--workflow-prefix",
        workflow_prefix,
        "--resource-yml",
    ]

    # Run pipemake with the test command
    with unittest.mock.patch("sys.argv", test_cmd):
        with pytest.raises(SystemExit):
            main()


@pytest.mark.parametrize(
    "table_str",
    [
        "tests/files/fileIO/test_table.tsv",
    ],
)
def test_pipemake_main_table_w_int_range_error(table_str):
    test_dir = tempfile.mkdtemp()
    os.environ["PM_SNAKEMAKE_DIR"] = "tests/files/snakemakeIO"

    # Assign the workflow prefix
    workflow_prefix = os.path.join(test_dir, "test_workflow")

    # Create the test path
    test_prefix = os.path.join(test_dir, "test_dir")
    os.makedirs(test_prefix, exist_ok=True)

    # Assign the command line arguments
    test_cmd = [
        "",
        "fastq-filter",
        "--fastq-table",
        table_str,
        "--workflow-dir",
        workflow_prefix,
        "--resource-yml",
        "--dir-test",
        "tests/files/fileIO",
        "--path-test",
        test_prefix,
        "--int-range-test",
        "20",
    ]

    # Run pipemake with the test command
    with unittest.mock.patch("sys.argv", test_cmd):
        with pytest.raises(SystemExit) as excinfo:
            main()
        
        assert excinfo.type == SystemExit    
        assert excinfo.value.code == 2

@pytest.mark.parametrize(
    "table_str",
    [
        "tests/files/fileIO/test_table.tsv",
    ],
)
def test_pipemake_main_table_w_float_range_error(table_str):
    test_dir = tempfile.mkdtemp()
    os.environ["PM_SNAKEMAKE_DIR"] = "tests/files/snakemakeIO"

    # Assign the workflow prefix
    workflow_prefix = os.path.join(test_dir, "test_workflow")

    # Create the test path
    test_prefix = os.path.join(test_dir, "test_dir")
    os.makedirs(test_prefix, exist_ok=True)

    # Assign the command line arguments
    test_cmd = [
        "",
        "fastq-filter",
        "--fastq-table",
        table_str,
        "--workflow-dir",
        workflow_prefix,
        "--resource-yml",
        "--dir-test",
        "tests/files/fileIO",
        "--path-test",
        test_prefix,
        "--float-range-test",
        "2.0",
    ]

    # Run pipemake with the test command
    with unittest.mock.patch("sys.argv", test_cmd):
        with pytest.raises(SystemExit) as excinfo:
            main()

        assert excinfo.type == SystemExit    
        assert excinfo.value.code == 2
    
def test_pipemake_main_help_wo_error():
    os.environ["PM_SNAKEMAKE_DIR"] = "tests/files/snakemakeIO"

    # Assign the command line arguments
    test_cmd1 = [""]
    test_cmd2 = ["", "fastq-filter"]

    # Run pipemake with the test command
    with unittest.mock.patch("sys.argv", test_cmd1):
        with pytest.raises(SystemExit) as excinfo:
            main()
            excinfo.value.code == 2

    # Run pipemake with the test command
    with unittest.mock.patch("sys.argv", test_cmd2):
        with pytest.raises(SystemExit) as excinfo:
            main()
            excinfo.value.code == 2


@pytest.mark.parametrize(
    "wildcard_str",
    [
        "tests/files/wildcardIO/{samples}_{reads}.fq.gz",
    ],
)
def test_pipemake_main_links_wo_error(wildcard_str):
    test_dir = tempfile.mkdtemp()
    os.environ["PM_SNAKEMAKE_DIR"] = "tests/files/snakemakeIO_links"

    # Assign the workflor prefix
    workflow_prefix = os.path.join(test_dir, "test_workflow")

    # Create the test path
    test_prefix = os.path.join(test_dir, "test_dir")
    os.makedirs(test_prefix, exist_ok=True)

    # Assign the command line arguments
    test_cmd = [
        "",
        "trim-fastqs",
        "--fastq-wildcard",
        wildcard_str,
        "--workflow-dir",
        workflow_prefix,
    ]

    # Run pipemake with the test command
    with unittest.mock.patch("sys.argv", test_cmd):
        main()

    # Check if the workflow files were created
    assert os.path.isfile(f"{workflow_prefix}/Snakefile")
    assert os.path.isfile(f"{workflow_prefix}/config.yml")
    assert os.path.isdir(f"{workflow_prefix}")
    assert os.path.isfile(f"{workflow_prefix}/pipemake/pipeline.log")
    assert os.path.isdir(f"{workflow_prefix}/pipemake")
    assert os.path.isdir(f"{workflow_prefix}/pipemake/backups")
    assert os.path.isfile(f"{workflow_prefix}/pipemake/backups/Snakefile.bkp")
    assert os.path.isfile(f"{workflow_prefix}/pipemake/backups/config.yml.bkp")
    assert os.path.isdir(f"{workflow_prefix}/pipemake/modules")
    assert os.path.isfile(
        f"{workflow_prefix}/pipemake/modules/fastq_process_wildcards.smk"
    )
    assert os.path.isfile(f"{workflow_prefix}/pipemake/modules/fastq_trim_fastp.smk")
    assert not os.path.isfile(
        f"{workflow_prefix}/pipemake/modules/fastq_sra_paired_end_download.smk"
    )
    assert not os.path.isfile(
        f"{workflow_prefix}/pipemake/modules/fastq_sra_single_end_download.smk"
    )
    assert os.path.isdir(f"{workflow_prefix}/pipemake/modules")
    assert os.path.isdir(f"{workflow_prefix}/FASTQ/Input")


# Absolute path to the test directory (resolved before any test changes directory)
TEST_DIR = os.path.abspath("tests")


def runPipemake(monkeypatch, workflow_dir, *extra_args):
    """Run pipemake on the fastq-filter test pipeline"""
    monkeypatch.setenv("PM_SNAKEMAKE_DIR", os.path.join(TEST_DIR, "files/snakemakeIO"))
    test_cmd = [
        "",
        "fastq-filter",
        "--fastq-wildcard",
        os.path.join(TEST_DIR, "files/wildcardIO/{samples}_{reads}.fq.gz"),
        "--workflow-dir",
        str(workflow_dir),
        "--path-test",
        TEST_DIR,
        *extra_args,
    ]
    with unittest.mock.patch("sys.argv", test_cmd):
        main()


@pytest.mark.parametrize("scale_arg", ["--scale-threads", "--scale-mem"])
@pytest.mark.parametrize("scale_value", ["0", "0.0", "-1", "nan"])
def test_pipemake_main_scale_must_be_positive(
    tmp_path, monkeypatch, capsys, scale_arg, scale_value
):
    with pytest.raises(SystemExit) as excinfo:
        runPipemake(monkeypatch, tmp_path / "workflow", scale_arg, scale_value)

    assert excinfo.value.code == 2
    assert scale_arg in capsys.readouterr().err
    assert not (tmp_path / "workflow").exists()


def test_pipemake_main_logs_version(tmp_path, monkeypatch):
    workflow = tmp_path / "workflow"
    runPipemake(monkeypatch, workflow)

    log_text = (workflow / "pipemake" / "pipeline.log").read_text()
    assert f"pipemake version: {pipemake.__version__}" in log_text


def test_pipemake_main_existing_workflow_dir_not_deleted(tmp_path, monkeypatch):
    workflow = tmp_path / "workflow"
    runPipemake(monkeypatch, workflow)

    # Add a result to the workflow directory
    result = workflow / "result.txt"
    result.write_text("important")

    # Running again without --overwrite must stop and keep the results
    with pytest.raises(Exception, match="already exists"):
        runPipemake(monkeypatch, workflow)
    assert result.read_text() == "important"


def test_pipemake_main_no_overwrite_flag_removed(tmp_path, monkeypatch, capsys):
    # The old --no-overwrite flag is no longer accepted, so users of the old
    # default get an error instead of silently running
    with pytest.raises(SystemExit):
        runPipemake(monkeypatch, tmp_path / "workflow", "--no-overwrite")
    assert "unrecognized arguments: --no-overwrite" in capsys.readouterr().err
    assert not (tmp_path / "workflow").exists()


def test_pipemake_main_overwrite_previous_workflow(tmp_path, monkeypatch):
    workflow = tmp_path / "workflow"
    runPipemake(monkeypatch, workflow)
    result = workflow / "result.txt"
    result.write_text("old")

    runPipemake(monkeypatch, workflow, "--overwrite")

    assert not result.exists()
    assert (workflow / "Snakefile").is_file()
    assert (workflow / "pipemake" / "pipeline.log").is_file()


def test_pipemake_main_overwrite_non_workflow_dir_refused(tmp_path, monkeypatch):
    other_dir = tmp_path / "results"
    other_dir.mkdir()
    (other_dir / "data.vcf").write_text("vcf")

    with pytest.raises(Exception, match="previous pipemake workflow"):
        runPipemake(monkeypatch, other_dir, "--overwrite")
    assert (other_dir / "data.vcf").read_text() == "vcf"


def test_pipemake_main_overwrite_current_directory_refused(tmp_path, monkeypatch):
    workflow = tmp_path / "workflow"
    runPipemake(monkeypatch, workflow)
    (workflow / "input.vcf").write_text("vcf")

    # --workflow-dir . would otherwise delete the current directory
    monkeypatch.chdir(workflow)
    with pytest.raises(Exception, match="current directory"):
        runPipemake(monkeypatch, ".", "--overwrite")
    assert (workflow / "input.vcf").read_text() == "vcf"


@pytest.mark.parametrize("copy_error", [False, True])
def test_pipemake_main_overwrite_failed_build_restores_previous(
    tmp_path, monkeypatch, copy_error
):
    workflow = tmp_path / "workflow"
    runPipemake(monkeypatch, workflow)
    result = workflow / "result.txt"
    result.write_text("old")

    # Fail the build, and optionally the copy of the failed log
    with (
        unittest.mock.patch(
            "pipemake.pipemake.SnakePipelineIO.writeConfig",
            side_effect=RuntimeError("build failed"),
        ),
        unittest.mock.patch(
            "pipemake.pipemake.shutil.copy",
            side_effect=PermissionError("copy failed") if copy_error else shutil.copy,
        ),
    ):
        # The original build error must be raised, even if the log copy fails
        with pytest.raises(RuntimeError, match="build failed"):
            runPipemake(monkeypatch, workflow, "--overwrite")

    # The previous workflow must be back, and unchanged
    assert result.read_text() == "old"
    assert (workflow / "Snakefile").is_file()
    assert (workflow / "pipemake" / "pipeline.log").is_file()

    # Only the failed log, if it could be copied, should be left beside the workflow
    failed_logs = list(tmp_path.glob("workflow.failed.*.log"))
    assert [p for p in tmp_path.iterdir() if p.name != "workflow"] == failed_logs
    if copy_error:
        assert not failed_logs
    else:
        assert "pipemake version" in failed_logs[0].read_text()


def test_pipemake_main_overwrite_removes_previous_workflow(tmp_path, monkeypatch):
    workflow = tmp_path / "workflow"
    runPipemake(monkeypatch, workflow)
    (workflow / "result.txt").write_text("old")

    runPipemake(monkeypatch, workflow, "--overwrite")

    # The renamed previous workflow must be deleted after a successful build
    assert not (workflow / "result.txt").exists()
    assert [p.name for p in tmp_path.iterdir()] == ["workflow"]


def test_pipemake_main_failed_build_wo_previous_workflow(tmp_path, monkeypatch):
    workflow = tmp_path / "workflow"

    with unittest.mock.patch(
        "pipemake.pipemake.SnakePipelineIO.writeConfig",
        side_effect=RuntimeError("build failed"),
    ):
        with pytest.raises(RuntimeError, match="build failed"):
            runPipemake(monkeypatch, workflow)

    # Nothing to restore, so no previous or failed log files are created
    assert not list(tmp_path.glob("workflow_previous.*"))
    assert not list(tmp_path.glob("workflow.failed.*"))
