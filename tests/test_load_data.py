"""Part 1: the loader builds a correct, constrained, reproducible database."""

import sqlite3

import pytest

from conftest import DB_PATH, POPULATIONS, run_loader


def test_creates_database_file(database):
    assert database.exists()
    assert database.suffix == ".db"
    assert database.parent == DB_PATH.parent  # repository root


def test_runs_without_arguments():
    result = run_loader()
    assert result.returncode == 0
    assert "cell_counts.db" in result.stdout


@pytest.mark.parametrize("table, expected", [
    ("subjects", 3_500),
    ("samples", 10_500),
    ("cell_counts", 52_500),
])
def test_row_counts(conn, table, expected):
    assert conn.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0] == expected


def test_every_csv_row_loaded(conn, csv_rows):
    """One sample per CSV row, and one count row per population per sample."""
    assert conn.execute("SELECT COUNT(*) FROM samples").fetchone()[0] == len(csv_rows)
    assert (conn.execute("SELECT COUNT(*) FROM cell_counts").fetchone()[0]
            == len(csv_rows) * len(POPULATIONS))


def test_counts_match_source_csv(conn, csv_rows):
    """Spot-check the first, middle and last CSV rows against the database."""
    for row in (csv_rows[0], csv_rows[len(csv_rows) // 2], csv_rows[-1]):
        stored = dict(conn.execute(
            'SELECT population, "count" FROM cell_counts WHERE sample_id = ?',
            (row["sample"],),
        ).fetchall())
        assert stored == {pop: int(row[pop]) for pop in POPULATIONS}


def test_subject_attributes_match_source_csv(conn, csv_rows):
    row = csv_rows[0]
    stored = conn.execute(
        "SELECT project, condition, age, sex, treatment FROM subjects WHERE subject_id = ?",
        (row["subject"],),
    ).fetchone()
    assert stored == (row["project"], row["condition"], int(row["age"]),
                      row["sex"], row["treatment"])


def test_every_sample_has_all_five_populations(conn):
    incomplete = conn.execute("""
        SELECT COUNT(*) FROM (
            SELECT sample_id FROM cell_counts GROUP BY sample_id HAVING COUNT(*) != 5
        )
    """).fetchone()[0]
    assert incomplete == 0


def test_response_is_null_only_for_untreated(conn):
    """The healthy arm has no response to record; everyone else must have one."""
    assert conn.execute(
        "SELECT COUNT(*) FROM subjects WHERE response IS NULL AND treatment != 'none'"
    ).fetchone()[0] == 0
    assert conn.execute(
        "SELECT COUNT(*) FROM subjects WHERE response IS NOT NULL AND treatment = 'none'"
    ).fetchone()[0] == 0


def test_no_orphan_foreign_keys(conn):
    assert conn.execute("PRAGMA foreign_key_check").fetchall() == []


def test_frequency_view_exists(conn):
    columns = [row[1] for row in conn.execute("PRAGMA table_info(v_sample_frequencies)")]
    assert columns == ["sample", "total_count", "population", "count", "percentage"]


def test_rerunning_is_idempotent(conn):
    """Loading twice leaves exactly the same data, so the build is repeatable."""
    before = conn.execute('SELECT COUNT(*), SUM("count") FROM cell_counts').fetchone()
    assert run_loader().returncode == 0
    after = sqlite3.connect(DB_PATH).execute(
        'SELECT COUNT(*), SUM("count") FROM cell_counts'
    ).fetchone()
    assert before == after


@pytest.mark.parametrize("statement", [
    "INSERT INTO subjects VALUES ('x','p','melanoma',50,'X','miraclib','yes')",   # bad sex
    "INSERT INTO subjects VALUES ('x','p','melanoma',50,'M','miraclib','maybe')", # bad response
    "INSERT INTO samples VALUES ('s','ghost','PBMC',0)",                          # missing subject
    "INSERT INTO cell_counts VALUES ('sample00000','b_cell',-1)",                 # negative count
])
def test_schema_rejects_invalid_data(conn, statement):
    with pytest.raises(sqlite3.IntegrityError):
        conn.execute(statement)
    conn.rollback()


def test_conflicting_subject_rows_are_rejected(tmp_path):
    """A subject whose attributes disagree across rows must stop the load, not be
    silently resolved in favour of whichever row happened to come first."""
    import csv as csv_module

    import load_data

    header = ["project", "subject", "condition", "age", "sex", "treatment", "response",
              "sample", "sample_type", "time_from_treatment_start", *POPULATIONS]
    base = ["prj1", "sbj000", "melanoma", "57", "M", "miraclib", "no",
            "sample00000", "PBMC", "0", "1", "2", "3", "4", "5"]
    conflicting = base.copy()
    conflicting[4] = "F"                 # same subject, contradictory sex
    conflicting[7] = "sample00001"

    path = tmp_path / "cell-count.csv"
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv_module.writer(fh)
        writer.writerows([header, base, conflicting])

    with pytest.raises(ValueError, match="conflicting attributes"):
        load_data.read_csv(path)
