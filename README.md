# Loblaw Bio - Cell Count Analysis

Analysis of immune cell population frequencies from the miraclib clinical trial: a SQLite
database built from `cell-count.csv`, a reproducible analysis pipeline, and an interactive
Streamlit dashboard. Everything runs from three `make` targets in a GitHub Codespace.

## Quick start

Open this repository in a GitHub Codespace, then run the three targets in order:

```bash
make setup       # install dependencies
make pipeline    # build the database and write every table and plot to outputs/
make dashboard   # serve the interactive dashboard
```

When `make dashboard` starts, Codespaces pops up a **"Open in Browser"** toast for port
8501; if you miss it, the **Ports** tab at the bottom of the editor has the forwarded URL.
Stop the server with `Ctrl+C`.

`make dashboard` works without `make pipeline` having been run first - the dashboard builds
the database from `cell-count.csv` on startup if it is not already there. Running the
pipeline first is still the intended order, since that is what writes `outputs/`.

| Target | What it does |
|---|---|
| `make setup` | `pip install -r requirements.txt` |
| `make pipeline` | Runs Part 1 (build + load), then Parts 2-4, writing 10 files to `outputs/` |
| `make dashboard` | Serves the dashboard on port 8501, bound to `0.0.0.0` so Codespaces can forward it (`make dashboard PORT=8600` to change) |
| `make test` | Runs the 59-test suite |
| `make clean` | Removes `outputs/` and the database |

Each script also runs standalone: `python3 load_data.py`, `python3 run_pipeline.py`,
`streamlit run app.py`.

### Generated outputs

`make pipeline` writes 10 files to `outputs/` (committed to the repository):

| File | Contents |
|---|---|
| `part2_cell_frequencies.csv` | The Part 2 summary table - 52,500 rows |
| `part3_statistics_by_sample.csv` | Mann-Whitney results per population, sample level |
| `part3_statistics_by_subject.csv` | The same test at subject level |
| `part3_boxplot.png` / `.html` | Responder vs non-responder boxplot |
| `part4_baseline_samples.csv` | The 656 baseline samples |
| `part4_samples_per_project.csv` | Baseline samples per project |
| `part4_subjects_by_response.csv` | Baseline subjects by response |
| `part4_subjects_by_sex.csv` | Baseline subjects by sex |
| `part4_mean_b_cells_melanoma_male_responders.csv` | Mean B-cell count, melanoma male responders at day 0 |

The boxplot is written as both PNG and HTML. PNG export goes through kaleido, which needs a
Chrome runtime that a bare container may not have; if it is unavailable the pipeline logs a
note, still writes the interactive HTML, and exits successfully. The committed PNG in
`outputs/` means the image in this README renders either way.

---

## Database schema

```
subjects (subject_id PK, project, condition, age, sex, treatment, response)
    |
    +--< samples (sample_id PK, subject_id FK, sample_type, time_from_treatment_start)
             |
             +--< cell_counts (sample_id FK, population, count)   PK (sample_id, population)
```

3,500 subjects, 10,500 samples, 52,500 count rows.

### Why this design

**Subject attributes are stored once, not on every row.** Each subject contributes three
samples (days 0, 7 and 14), and the CSV repeats their project, condition, age, sex,
treatment and response on all three. Storing them once removes that
redundancy and makes a subject-level fact unable to contradict itself - you cannot have a
patient who is female on day 0 and male on day 7.

**`cell_counts` is long, not five count columns.**
Every question in the brief is asked *per population*, so long format turns them into a
`GROUP BY` instead of a five-way `UNION`. More importantly the panel is not fixed: a wide
table makes a sixth population an `ALTER TABLE` plus a rewrite of every query that names
the five columns, while long format makes it an `INSERT` that no existing query needs to
know about. The cost is five times the row count, which indexes absorb.

**Constraints are enforced, not assumed.** Foreign keys are on, `sex` and `response` are
restricted to their valid values, and counts must be non-negative. Bad data fails at load
rather than surfacing later. `response` is `NULL` for the untreated healthy arm, which has no response to record - and a test asserts that `NULL` occurs there
and nowhere else.

**One view defines the frequency.** `v_sample_frequencies` computes `total_count` and
`percentage` in SQL with a window function. The dashboard, the pipeline read it .

### How this scales

**The shape already scales.** Growing the trial means inserting rows, not changing
structure. At 100x the current data (~5M count rows) SQLite is still comfortable - these
are indexed lookups, not table scans, and the cohort filters used are already covered
by the three existing indexes.

**What I would change, and when:**

- **Promote `project` to its own table.** It is currently a text attribute on `subjects`
  because it carries no data of its own - a lookup table would add a join and store
  nothing. Once projects gain attributes (site, principal investigator, protocol version,
  enrolment window) they become a real entity: add `projects` and turn `subjects.project`
  into a foreign key. That is an additive migration, and existing queries keep working
- **Move to PostgreSQL when the access pattern changes** - concurrent writers, multiple
  users needing row-level access control, or roughly 50-100M+ rows. The schema translates
  unchanged; only the connection inside `analysis.query()` changes, which is precisely why
  every database read in the project goes through that one function.
- **Add indexes as query patterns emerge, not before.** The current three cover the filters
  this brief asks for.

**For analytics specifically:** the view pattern is the scaling mechanism. Each new derived
measure (per-subject trajectories, per-project QC, change from baseline) becomes another
view over the same three tables, costing nothing to add and inheriting the constraints.
When wide aggregate scans start to dominate - "mean frequency by population by timepoint
across every melanoma cohort" - the answer is a different engine, not a different schema:
materialise the hot views into tables refreshed by `make pipeline`, or point DuckDB at
Parquet exports of these same three tables. Row-store serves the per-sample lookups,
column-store serves the wide aggregates, and neither requires remodelling the data.

---

## Code structure

| File | Responsibility |
|---|---|
| `load_data.py` | Part 1 - build the schema and load the CSV |
| `schema.sql` | Table definitions, constraints, indexes and the frequency view |
| `analysis.py` | Parts 2-4 - all database reads, statistics and the figure |
| `run_pipeline.py` | Batch entry point: runs everything, writes `outputs/` |
| `app.py` | Streamlit dashboard - display only |
| `tests/` | 59 tests |

The organising principle is **one definition of every number, consumed by two front ends.**
`analysis.py` returns DataFrames and never prints; `run_pipeline.py` and `app.py` are both
thin consumers of it. That is why the boxplot and the plain-English conclusion live in
`analysis.py` rather than in the dashboard - the pipeline needs the identical figure, and
duplicating either one is how a chart and a table start to disagree. Likewise the Part 3/4
cohort filter is written once, as `MELANOMA_MIRACLIB_PBMC`, rather than retyped across four
queries, and the three Part 4 breakdowns are three reshapes of one `baseline_samples()`
result rather than three near-identical queries that could drift apart.

`load_data.py` deliberately uses **only the standard library**, so the database can be built
before `pip install` has run. Keeping the DDL in `schema.sql` rather than in Python string
literals keeps the schema reviewable on its own terms and keeps the loader short.

---

## Tests

```bash
make test      # 59 tests
```

Covering DB ingestion integrity against the source CSV (including rejection of a subject whose
attributes contradict across rows), schema constraint enforcement, idempotent re-runs, the Part 2 percentage identities, Part 3 cohort filtering and statistics under both
analysis units, every Part 4 figure quoted above, and the `make pipeline` entry point itself
- that it runs unattended, writes all ten outputs, and produces numbers matching the
analysis functions. Two tests exist specifically to stop the analysis quietly overclaiming:
one asserts significance is judged on the adjusted p-value rather than the raw one, and one
asserts the prose conclusion does not assert a significant finding when none survives
correction.
