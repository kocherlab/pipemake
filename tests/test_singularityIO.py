import pytest

from pipemake.singularityIO import Singularity


@pytest.fixture(autouse=True)
def mockCheckSingularity(monkeypatch):
    # Allow the tests to run without singularity or apptainer installed
    monkeypatch.setattr(
        "pipemake.singularityIO.checkSingularity", lambda: "singularity"
    )


@pytest.mark.parametrize(
    "url, image_filename",
    [
        ("docker://aewebb/bcftools:v1.20", "bcftools.v1.20.sif"),
        ("docker://localhost:5000/aewebb/bcftools:v1.20", "bcftools.v1.20.sif"),
        ("docker://ubuntu:22.04", "ubuntu.22.04.sif"),
    ],
)
def test_Singularity_fromURL(tmp_path, url, image_filename):
    test_singularity = Singularity.fromURL(url, str(tmp_path))
    assert test_singularity.returnPath() == str(tmp_path / image_filename)


@pytest.mark.parametrize(
    "url",
    [
        "docker://ubuntu",
        "docker://aewebb/bcftools",
        "docker://localhost:5000/aewebb/bcftools",
    ],
)
def test_Singularity_fromURL_wo_tag(tmp_path, url):
    with pytest.raises(Exception, match="must include a tag"):
        Singularity.fromURL(url, str(tmp_path))


@pytest.mark.parametrize("quote", ['"', "'"])
@pytest.mark.parametrize(
    "url, rule_url, replaced",
    [
        ("docker://x/y:1", "docker://x/y:1", True),
        ("docker://x/y:1", "docker://x/y:10", False),
        ("docker://x/y:10", "docker://x/y:10", True),
    ],
)
def test_Singularity_updateContainer(tmp_path, quote, url, rule_url, replaced):
    test_singularity = Singularity.fromURL(url, str(tmp_path))
    rule_line = f"    {quote}{rule_url}{quote}"

    expected = (
        f"    {quote}{test_singularity.returnPath()}{quote}" if replaced else rule_line
    )
    assert test_singularity.updateContainer(rule_line) == expected
