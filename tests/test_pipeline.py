"""The graded entry point: `make pipeline` must run unattended and emit every output."""

import subprocess
import sys

import pytest

from conftest import ROOT

OUTPUTS = ROOT / "outputs"

EXPECTED_FILES = [
    "part2_cell_frequencies.csv",
    "part3_statistics_by_sample.csv",
    "part3_statistics_by_subject.csv",
    "part3_boxplot.html",
    "part4_baseline_samples.csv",
    "part4_samples_per_project.csv",
    "part4_subjects_by_response.csv",
    "part4_subjects_by_sex.csv",
    "part4_mean_b_cells_melanoma_male_responders.csv",
]

# PNG export needs a Chrome runtime for kaleido, which a bare container may lack.
# The pipeline degrades to HTML there, so the PNG is checked only when produced.
OPTIONAL_FILES = ["part3_boxplot.png"]


@pytest.fixture(scope="module")
def pipeline_run():
    """Run the pipeline exactly as the grader will, with no arguments."""
    result = subprocess.run(
        [sys.executable, "run_pipeline.py"],
        cwd=ROOT, capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr
    return result


@pytest.mark.parametrize("filename", EXPECTED_FILES)
def test_pipeline_writes_expected_output(pipeline_run, filename):
    path = OUTPUTS / filename
    assert path.exists(), f"{filename} was not produced"
    assert path.stat().st_size > 0, f"{filename} is empty"


@pytest.mark.parametrize("filename", OPTIONAL_FILES)
def test_optional_output_is_valid_when_produced(pipeline_run, filename):
    path = OUTPUTS / filename
    if not path.exists():
        pytest.skip(f"{filename} needs a Chrome runtime for kaleido; HTML was written instead")
    assert path.stat().st_size > 0


def test_pipeline_reports_every_part(pipeline_run):
    for part in ("PART 1", "PART 2", "PART 3", "PART 4"):
        assert part in pipeline_run.stdout


def test_pipeline_states_the_finding(pipeline_run):
    """It must report the corrected conclusion, not an overclaimed one."""
    assert "No cell population differs significantly" in pipeline_run.stdout
    assert "cd4_t_cell" in pipeline_run.stdout


def test_pipeline_reports_the_mean_b_cell_answer(pipeline_run):
    """Part 4's final question, printed to two decimals as the brief asks."""
    assert "10206.15" in pipeline_run.stdout


def test_pipeline_outputs_match_the_analysis(pipeline_run):
    """The written CSVs must carry the same numbers the analysis returns."""
    import pandas as pd

    import analysis

    written = pd.read_csv(OUTPUTS / "part4_samples_per_project.csv")
    assert written.set_index("project")["samples"].to_dict() == {"prj1": 384, "prj3": 272}

    stats = pd.read_csv(OUTPUTS / "part3_statistics_by_sample.csv")
    expected = analysis.compare_responders(unit="sample")
    assert stats["population"].tolist() == expected["population"].tolist()
    assert stats["p_value"].round(10).tolist() == expected["p_value"].round(10).tolist()
    assert stats["p_adjusted"].round(10).tolist() == expected["p_adjusted"].round(10).tolist()

    b_cells = pd.read_csv(OUTPUTS / "part4_mean_b_cells_melanoma_male_responders.csv")
    assert round(float(b_cells["mean_b_cells"].iloc[0]), 2) == 10206.15


def test_pipeline_is_repeatable(pipeline_run):
    """Running it twice must succeed and leave the same summary table."""
    first = (OUTPUTS / "part2_cell_frequencies.csv").read_bytes()
    again = subprocess.run(
        [sys.executable, "run_pipeline.py"], cwd=ROOT, capture_output=True, text=True
    )
    assert again.returncode == 0, again.stderr
    assert (OUTPUTS / "part2_cell_frequencies.csv").read_bytes() == first
