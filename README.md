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

Requires Python 3.11+, `pip` and `make` - all three are preinstalled in the default
Codespaces image, so no devcontainer configuration is needed. Developed and tested on
Windows with Python 3.12.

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
treatment and response on all three. I verified those six fields are genuinely constant
within every subject before modelling them this way. Storing them once removes that
redundancy and makes a subject-level fact unable to contradict itself - you cannot have a
patient who is female on day 0 and male on day 7.

**`cell_counts` is long, not five count columns.** This is the decision that matters most.
Every question in the brief is asked *per population*, so long format turns them into a
`GROUP BY` instead of a five-way `UNION`. More importantly the panel is not fixed: a wide
table makes a sixth population an `ALTER TABLE` plus a rewrite of every query that names
the five columns, while long format makes it an `INSERT` that no existing query needs to
know about. The cost is five times the row count, which indexes absorb.

**Constraints are enforced, not assumed.** Foreign keys are on, `sex` and `response` are
restricted to their valid values, and counts must be non-negative. Bad data fails at load
rather than surfacing later as a strange statistic. `response` is `NULL` for the untreated
healthy arm, which has no response to record - and a test asserts that `NULL` occurs there
and nowhere else.

**One view defines the frequency.** `v_sample_frequencies` computes `total_count` and
`percentage` in SQL with a window function. The dashboard, the pipeline and the tests all
read it, so no two of them can disagree about what a percentage is.

### How this scales

*Hundreds of projects, thousands of samples, many kinds of analytics.*

**The shape already scales.** Growing the trial means inserting rows, not changing
structure. At 100x the current data (~5M count rows) SQLite is still comfortable - these
are indexed lookups, not table scans, and the cohort filters used today are already covered
by the three existing indexes.

**What I would change, and when:**

- **Promote `project` to its own table.** It is currently a text attribute on `subjects`
  because it carries no data of its own - a lookup table would add a join and store
  nothing. Once projects gain attributes (site, principal investigator, protocol version,
  enrolment window) they become a real entity: add `projects` and turn `subjects.project`
  into a foreign key. That is an additive migration, and existing queries keep working
  behind a view.
- **Scope populations to a panel.** If several assay panels coexist, add `panels` and a
  `panel_id` on `cell_counts`, so "b_cell measured on panel A" stays distinguishable from
  panel B. Long format is what makes this a column addition rather than a redesign.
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

## Analysis

**Part 2 - frequencies.** For each sample: the total across all five populations, and each
population as a percentage of that total. Columns: `sample`, `total_count`, `population`,
`count`, `percentage`.

**Part 3 - responders vs non-responders.** Melanoma patients on miraclib, PBMC samples only:
1,968 samples from 656 subjects. Each population is compared with a two-sided Mann-Whitney U
test. Mann-Whitney rather than a t-test because the frequencies are mildly right-skewed
(mean above median in all ten groups); a Welch t-test reaches the same conclusion here.

Five populations are tested at once, so a raw p < 0.05 would turn up roughly one time in
four by chance alone. Significance is therefore judged on **q**, the Benjamini-Hochberg
adjusted p-value controlling the false discovery rate across the family of five. Both are
reported, so the correction is visible rather than implied.

| population | responder median | non-responder median | raw p | q (BH) |
|---|---|---|---|---|
| cd4_t_cell | 30.22% | 29.66% | 0.013 | 0.067 |
| b_cell | 9.43% | 9.79% | 0.056 | 0.139 |
| nk_cell | 14.51% | 14.80% | 0.121 | 0.202 |
| monocyte | 19.61% | 19.94% | 0.163 | 0.204 |
| cd8_t_cell | 24.73% | 24.60% | 0.639 | 0.639 |

> **Finding: no population differs significantly once the five tests are corrected for.**
> `cd4_t_cell` is the strongest candidate - higher in responders at 30.22% vs 29.66% median,
> raw p = 0.013 - but q = 0.067, so it does not clear a 5% false discovery rate. The effect
> is also small: a 0.56-point shift on a ~30% baseline (about 1.9% relative), detectable here
> only because each arm has ~1,000 samples. The defensible conclusion for Yah is that
> `cd4_t_cell` warrants pre-registered follow-up in an independent cohort, **not** that it
> predicts miraclib response.

![Responder vs non-responder cell population frequencies](outputs/part3_boxplot.png)

The dashboard offers a **per-subject** view alongside the default per-sample one. Each
subject appears three times in the sample-level data, so those 1,968 rows are not 1,968
independent patients - a reviewer will raise this. Averaging each subject's timepoints first
(n = 656) is the stricter test. It reaches the same place - cd4_t_cell again leads on the
raw p-value (0.012) and again fails correction (q = 0.062) - so the conclusion is not an
artifact of counting each patient three times in either direction.

**Part 4 - baseline subset.** Melanoma PBMC samples at day 0 from miraclib-treated patients:
**656 samples**.

| Breakdown | Result |
|---|---|
| Samples per project | prj1: 384, prj3: 272 |
| Subjects by response | responder: 331, non-responder: 325 |
| Subjects by sex | male: 344, female: 312 |

Project counts are samples; response and sex counts are distinct subjects, matching how the
brief asks for each.

**Average B cells - melanoma males, responders, at time = 0: `10206.15`**
(485 samples from 485 subjects.)

This last question is deliberately asked of a *wider* cohort than the subset above - "all
sample and treatment types" means the `PBMC` and `miraclib` filters are dropped, keeping
only melanoma, male, responder and day 0. `analysis.mean_baseline_b_cells()` is therefore
the one Part 4 query that does not reuse the shared `MELANOMA_MIRACLIB_PBMC` cohort clause,
and a test asserts it spans more than one sample type and more than one treatment so that
filter cannot creep back in.

---

## Tests

```bash
make test      # 59 tests
```

Covering loader integrity against the source CSV (including rejection of a subject whose
attributes contradict across rows), schema constraint enforcement, idempotent re-runs, the Part 2 percentage identities, Part 3 cohort filtering and statistics under both
analysis units, every Part 4 figure quoted above, and the `make pipeline` entry point itself
- that it runs unattended, writes all ten outputs, and produces numbers matching the
analysis functions. Two tests exist specifically to stop the analysis quietly overclaiming:
one asserts significance is judged on the adjusted p-value rather than the raw one, and one
asserts the prose conclusion does not assert a significant finding when none survives
correction.
