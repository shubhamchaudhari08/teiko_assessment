"""Parts 2-4: the analysis returns the figures the task asks for."""

import pytest

import analysis
from conftest import POPULATIONS

# Cohort sizes derived independently from the raw CSV.
BASELINE_SAMPLES = 656
# Melanoma males, responders, day 0, across ALL sample types and treatments.
MEAN_B_CELLS = 10206.15
MEAN_B_CELLS_SAMPLES = 485
COHORT_SAMPLES = {"yes": 993, "no": 975}
COHORT_SUBJECTS = {"yes": 331, "no": 325}


# ------------------------------------------------------------------ Part 2

def test_summary_table_columns(database):
    """The task fixes both the column names and their order."""
    assert list(analysis.summary_table().columns) == [
        "sample", "total_count", "population", "count", "percentage",
    ]


def test_summary_table_covers_every_sample(database):
    summary = analysis.summary_table()
    assert len(summary) == 52_500
    assert summary["sample"].nunique() == 10_500
    assert set(summary["population"]) == set(POPULATIONS)


def test_percentages_sum_to_100_per_sample(database):
    totals = analysis.summary_table().groupby("sample")["percentage"].sum()
    assert totals.sub(100).abs().max() < 1e-9


def test_counts_sum_to_total_count(database):
    summary = analysis.summary_table()
    per_sample = summary.groupby("sample").agg(
        summed=("count", "sum"), reported=("total_count", "first")
    )
    assert (per_sample["summed"] == per_sample["reported"]).all()


def test_percentage_is_count_over_total(database):
    summary = analysis.summary_table().head(1000)
    expected = 100.0 * summary["count"] / summary["total_count"]
    assert (summary["percentage"] - expected).abs().max() < 1e-9


# ------------------------------------------------------------------ Part 3

def test_cohort_is_melanoma_miraclib_pbmc_only(database, conn):
    """Every sample in the Part 3 cohort must match all three filters."""
    samples = set(analysis.responder_frequencies()["sample"])
    mismatched = conn.execute(f"""
        SELECT COUNT(*) FROM samples s
        JOIN subjects sub ON sub.subject_id = s.subject_id
        WHERE s.sample_id IN ({','.join('?' * len(samples))})
          AND NOT (sub.condition = 'melanoma' AND sub.treatment = 'miraclib'
                   AND s.sample_type = 'PBMC' AND sub.response IN ('yes', 'no'))
    """, tuple(samples)).fetchone()[0]
    assert mismatched == 0


def test_sample_level_cohort_size(database):
    frequencies = analysis.responder_frequencies(unit="sample")
    per_response = frequencies.groupby("response")["sample"].nunique()
    assert per_response.to_dict() == COHORT_SAMPLES


def test_subject_level_averages_each_patient_once(database):
    frequencies = analysis.responder_frequencies(unit="subject")
    per_response = frequencies.groupby("response")["subject"].nunique()
    assert per_response.to_dict() == COHORT_SUBJECTS
    # One row per subject per population, not one per sample.
    assert len(frequencies) == sum(COHORT_SUBJECTS.values()) * len(POPULATIONS)


def test_unknown_unit_is_rejected(database):
    with pytest.raises(ValueError):
        analysis.responder_frequencies(unit="timepoint")


@pytest.mark.parametrize("unit, expected", [
    ("sample", COHORT_SAMPLES),
    ("subject", COHORT_SUBJECTS),
])
def test_compare_responders_shape(database, unit, expected):
    stats = analysis.compare_responders(unit=unit)
    assert len(stats) == len(POPULATIONS)
    assert set(stats["population"]) == set(POPULATIONS)
    assert (stats["n_responder"] == expected["yes"]).all()
    assert (stats["n_non_responder"] == expected["no"]).all()


def test_p_values_are_valid_and_ordered(database):
    stats = analysis.compare_responders()
    assert stats["p_value"].between(0, 1).all()
    assert stats["p_value"].is_monotonic_increasing  # most significant first


def test_significance_flag_follows_the_adjusted_threshold(database):
    """Significance is judged on q, not on the raw p-value."""
    stats = analysis.compare_responders()
    expected = stats["p_adjusted"] < analysis.SIGNIFICANCE_LEVEL
    assert (stats["significant"] == expected).all()


def test_adjustment_is_monotonic_and_never_shrinks_a_p_value(database):
    """Benjamini-Hochberg can only raise a p-value, and preserves their ordering."""
    stats = analysis.compare_responders()
    assert (stats["p_adjusted"] >= stats["p_value"] - 1e-12).all()
    assert stats["p_adjusted"].between(0, 1).all()
    assert stats["p_adjusted"].is_monotonic_increasing


def test_difference_matches_the_reported_medians(database):
    stats = analysis.compare_responders()
    expected = stats["responder_median_pct"] - stats["non_responder_median_pct"]
    assert (stats["difference_pct"] - expected).abs().max() < 1e-9


def test_nothing_survives_multiple_comparison_correction(database):
    """The headline finding: cd4_t_cell leads on the raw p-value but does not survive
    correction for testing five populations. Must hold whichever unit is used."""
    for unit in ("sample", "subject"):
        stats = analysis.compare_responders(unit=unit)
        assert not stats["significant"].any(), f"changed at unit={unit}"
        leader = stats.iloc[0]
        assert leader["population"] == "cd4_t_cell", f"changed at unit={unit}"
        assert leader["p_value"] < analysis.SIGNIFICANCE_LEVEL, f"changed at unit={unit}"
        assert leader["p_adjusted"] > analysis.SIGNIFICANCE_LEVEL, f"changed at unit={unit}"


def test_conclusion_does_not_overclaim(database):
    """The prose must not assert a significant finding when none survives correction."""
    text = analysis.conclusion(analysis.compare_responders()).lower()
    assert "no cell population differs significantly" in text
    assert "cd4_t_cell" in text


# ------------------------------------------------------------------ Part 4

def test_baseline_subset_size(database):
    assert len(analysis.baseline_samples()) == BASELINE_SAMPLES


def test_baseline_samples_are_all_at_day_zero(database, conn):
    samples = set(analysis.baseline_samples()["sample"])
    times = conn.execute(f"""
        SELECT DISTINCT time_from_treatment_start FROM samples
        WHERE sample_id IN ({','.join('?' * len(samples))})
    """, tuple(samples)).fetchall()
    assert times == [(0,)]


@pytest.mark.parametrize("name, key, value_column, expected", [
    ("samples_per_project", "project", "samples", {"prj1": 384, "prj3": 272}),
    ("subjects_by_response", "response", "subjects", {"no": 325, "yes": 331}),
    ("subjects_by_sex", "sex", "subjects", {"F": 312, "M": 344}),
])
def test_baseline_breakdowns(database, name, key, value_column, expected):
    result = analysis.baseline_breakdowns()[name].set_index(key)[value_column]
    assert result.to_dict() == expected
    # Every breakdown must partition the same 656-sample cohort.
    assert result.sum() == BASELINE_SAMPLES


def test_mean_baseline_b_cells(database):
    """Part 4's final question, to two decimals."""
    row = analysis.mean_baseline_b_cells().iloc[0]
    assert round(float(row["mean_b_cells"]), 2) == MEAN_B_CELLS
    assert int(row["samples"]) == MEAN_B_CELLS_SAMPLES


def test_mean_b_cells_cohort_is_not_restricted_to_pbmc_miraclib(database, conn):
    """The question says "all sample and treatment types", so this cohort must be
    span more than one sample type and more than one treatment. (It is smaller than the
    656-sample subset overall, because it is also narrowed to males and to responders.)"""
    types, treatments = conn.execute("""
        SELECT COUNT(DISTINCT s.sample_type), COUNT(DISTINCT sub.treatment)
        FROM samples s
        JOIN subjects sub ON sub.subject_id = s.subject_id
        WHERE sub.condition = 'melanoma' AND sub.sex = 'M'
          AND sub.response = 'yes' AND s.time_from_treatment_start = 0
    """).fetchone()
    assert types > 1 and treatments > 1


def test_baseline_has_one_sample_per_subject(database):
    baseline = analysis.baseline_samples()
    assert baseline["subject"].nunique() == len(baseline)


def test_missing_database_is_reported_clearly(tmp_path):
    with pytest.raises(FileNotFoundError, match="load_data.py"):
        analysis.summary_table(db_path=tmp_path / "absent.db")
