#!/usr/bin/env python3
"""Part 1: initialise the SQLite database and load every row of cell-count.csv.

Run it with no arguments from anywhere:

    python load_data.py

Uses only the standard library, so it works before `pip install -r requirements.txt`.
Re-running is safe: the database is rebuilt from scratch each time.
"""

import csv
import sqlite3
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CSV_PATH = ROOT / "cell-count.csv"
SCHEMA_PATH = ROOT / "schema.sql"
DB_PATH = ROOT / "cell_counts.db"

# The five immune cell populations, one CSV column each.
POPULATIONS = ("b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte")


def read_csv(csv_path):
    """Split the flat CSV into subject, sample and cell-count records."""
    subjects = {}
    samples = []
    counts = []

    with csv_path.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            subject_id = row["subject"]
            sample_id = row["sample"]

            # A subject's attributes repeat on every one of their samples, so the first
            # row we see for a subject defines them. Later rows must agree: silently
            # keeping the first and discarding a contradiction is the wrong failure
            # mode for clinical data, so a mismatch stops the load.
            record = (
                subject_id,
                row["project"],
                row["condition"],
                int(row["age"]),
                row["sex"],
                row["treatment"],
                row["response"] or None,  # blank for the untreated healthy arm
            )
            existing = subjects.setdefault(subject_id, record)
            if existing != record:
                raise ValueError(
                    f"subject {subject_id} has conflicting attributes across its rows: "
                    f"{existing} != {record} (at sample {sample_id})"
                )

            samples.append((
                sample_id,
                subject_id,
                row["sample_type"],
                int(row["time_from_treatment_start"]),
            ))

            for population in POPULATIONS:
                counts.append((sample_id, population, int(row[population])))

    return list(subjects.values()), samples, counts


def build_database(subjects, samples, counts):
    """Create the schema and insert the records in foreign-key order.

    schema.sql drops the existing tables first, so re-running rebuilds the data in
    place rather than deleting the file - which would fail on Windows whenever the
    dashboard happens to have the database open.
    """
    conn = sqlite3.connect(DB_PATH)
    try:
        conn.executescript(SCHEMA_PATH.read_text(encoding="utf-8"))
        conn.executemany("INSERT INTO subjects VALUES (?, ?, ?, ?, ?, ?, ?)", subjects)
        conn.executemany("INSERT INTO samples VALUES (?, ?, ?, ?)", samples)
        conn.executemany("INSERT INTO cell_counts VALUES (?, ?, ?)", counts)
        conn.commit()
    finally:
        conn.close()


def main():
    for path in (CSV_PATH, SCHEMA_PATH):
        if not path.exists():
            sys.exit(f"error: {path.name} not found in {ROOT}")

    try:
        subjects, samples, counts = read_csv(CSV_PATH)
    except ValueError as error:
        sys.exit(f"error: {CSV_PATH.name} is inconsistent - {error}")

    build_database(subjects, samples, counts)

    print(f"Created {DB_PATH.name}")
    print(f"  subjects     {len(subjects):>7,}")
    print(f"  samples      {len(samples):>7,}")
    print(f"  cell_counts  {len(counts):>7,}")


if __name__ == "__main__":
    main()
