"""Shared fixtures: build the database once, exactly the way a user would."""

import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

CSV_PATH = ROOT / "cell-count.csv"
DB_PATH = ROOT / "cell_counts.db"

POPULATIONS = ("b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte")


def run_loader():
    """Run `python load_data.py` with no arguments, as the task requires."""
    return subprocess.run(
        [sys.executable, "load_data.py"],
        cwd=ROOT, capture_output=True, text=True,
    )


@pytest.fixture(scope="session")
def database():
    result = run_loader()
    assert result.returncode == 0, result.stderr
    return DB_PATH


@pytest.fixture(scope="session")
def conn(database):
    import sqlite3
    connection = sqlite3.connect(database)
    connection.execute("PRAGMA foreign_keys = ON")
    yield connection
    connection.close()


@pytest.fixture(scope="session")
def csv_rows():
    import csv
    with CSV_PATH.open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))
