"""Parts 2-4: the analysis Bob asked for, read straight out of cell_counts.db.

Every function returns a pandas DataFrame. The dashboard (app.py) is the display layer;
nothing here prints.
"""

import sqlite3
from contextlib import closing
from pathlib import Path

import pandas as pd
import plotly.graph_objects as go
from scipy.stats import false_discovery_control, mannwhitneyu

DB_PATH = Path(__file__).resolve().parent / "cell_counts.db"

# Part 3 and Part 4 both study melanoma patients on miraclib, PBMC samples only.
MELANOMA_MIRACLIB_PBMC = """
    FROM samples s
    JOIN subjects sub ON sub.subject_id = s.subject_id
    WHERE sub.condition = 'melanoma'
      AND sub.treatment = 'miraclib'
      AND s.sample_type = 'PBMC'
"""

SIGNIFICANCE_LEVEL = 0.05

# Categorical slots 1 and 2 of the reference palette, stepped for each surface.
LIGHT = {"yes": "#2a78d6", "no": "#eb6834", "text": "#0b0b0b",
         "muted": "#52514e", "grid": "rgba(0,0,0,0.10)"}
DARK = {"yes": "#3987e5", "no": "#d95926", "text": "#ffffff",
        "muted": "#c3c2b7", "grid": "rgba(255,255,255,0.12)"}

LABELS = {"yes": "Responder", "no": "Non-responder"}


def query(sql, db_path=None):
    """Run a read-only query and return the result as a DataFrame."""
    path = Path(db_path) if db_path else DB_PATH
    if not path.exists():
        raise FileNotFoundError(f"{path.name} not found - run `python load_data.py` first")
    # closing() rather than the connection's own context manager, which commits but
    # never closes - these are read-only calls and the handles should not accumulate.
    with closing(sqlite3.connect(path)) as conn:
        return pd.read_sql_query(sql, conn)


# --------------------------------------------------------------------------- Part 2

def summary_table(db_path=None):
    """Relative frequency of each population in each sample.

    Columns: sample, total_count, population, count, percentage.
    """
    return query(
        """
        SELECT sample, total_count, population, "count", percentage
        FROM v_sample_frequencies
        ORDER BY sample, population
        """,
        db_path=db_path,
    )


# --------------------------------------------------------------------------- Part 3

def responder_frequencies(unit="sample", db_path=None):
    """Population frequencies for melanoma/miraclib/PBMC samples with a known response.

    unit="sample"  - one row per sample (as the task words it)
    unit="subject" - each subject's timepoints averaged first, so every patient counts once
    """
    if unit not in ("sample", "subject"):
        raise ValueError("unit must be 'sample' or 'subject'")

    frequencies = query(
        f"""
        SELECT cohort.sample     AS sample,
               cohort.subject    AS subject,
               cohort.response   AS response,
               f.population      AS population,
               f.percentage      AS percentage
        FROM v_sample_frequencies f
        JOIN (
            SELECT s.sample_id  AS sample,
                   s.subject_id AS subject,
                   sub.response AS response
            {MELANOMA_MIRACLIB_PBMC}
              AND sub.response IN ('yes', 'no')
        ) AS cohort ON cohort.sample = f.sample
        """,
        db_path=db_path,
    )

    if unit == "subject":
        frequencies = (
            frequencies
            .groupby(["subject", "response", "population"], as_index=False)["percentage"]
            .mean()
        )

    return frequencies


def compare_responders(unit="sample", db_path=None):
    """Test each population for a difference in frequency between responders and not.

    Mann-Whitney U, two-sided: the frequencies are mildly right-skewed, and this makes no
    normality assumption. One row per population, most significant first.

    Five populations are tested at once, so a raw p < 0.05 would be expected roughly one
    time in four by chance alone. Significance is therefore judged on the Benjamini-Hochberg
    adjusted p-value, which controls the false discovery rate across the family of five.
    The raw p-value is kept alongside it so the correction is visible rather than implied.
    """
    frequencies = responder_frequencies(unit=unit, db_path=db_path)

    results = []
    for population, group in frequencies.groupby("population"):
        responders = group.loc[group["response"] == "yes", "percentage"]
        non_responders = group.loc[group["response"] == "no", "percentage"]

        _, p_value = mannwhitneyu(responders, non_responders, alternative="two-sided")

        results.append({
            "population": population,
            "n_responder": len(responders),
            "n_non_responder": len(non_responders),
            "responder_median_pct": responders.median(),
            "non_responder_median_pct": non_responders.median(),
            "difference_pct": responders.median() - non_responders.median(),
            "p_value": p_value,
        })

    frame = pd.DataFrame(results).sort_values("p_value", ignore_index=True)
    frame["p_adjusted"] = false_discovery_control(frame["p_value"])  # Benjamini-Hochberg
    frame["significant"] = frame["p_adjusted"] < SIGNIFICANCE_LEVEL
    return frame


# --------------------------------------------------------------------------- Part 4

def baseline_samples(db_path=None):
    """Melanoma PBMC samples at baseline (time_from_treatment_start = 0) on miraclib."""
    return query(
        f"""
        SELECT s.sample_id  AS sample,
               s.subject_id AS subject,
               sub.project   AS project,
               sub.response  AS response,
               sub.sex       AS sex,
               sub.age       AS age
        {MELANOMA_MIRACLIB_PBMC}
          AND s.time_from_treatment_start = 0
        ORDER BY s.sample_id
        """,
        db_path=db_path,
    )


def baseline_breakdowns(db_path=None):
    """Part 4 breakdowns of the baseline cohort: one query, three reshapes.

    Derived from baseline_samples() rather than re-running three near-identical
    queries, so all four Part 4 numbers provably describe one cohort definition
    instead of four independently written WHERE clauses that could drift.

    Project counts samples; response and sex count distinct subjects, matching how
    the brief asks for each. The baseline cohort happens to hold exactly one sample
    per subject, so the two coincide today - nunique keeps it correct if that stops
    being true.
    """
    baseline = baseline_samples(db_path=db_path)

    def by_subject(column):
        return (baseline.groupby(column, as_index=False)["subject"]
                        .nunique().rename(columns={"subject": "subjects"}))

    return {
        "samples_per_project": (baseline.groupby("project", as_index=False)
                                        .size().rename(columns={"size": "samples"})),
        "subjects_by_response": by_subject("response"),
        "subjects_by_sex": by_subject("sex"),
    }


def mean_baseline_b_cells(db_path=None):
    """Part 4: average B-cell count for melanoma male responders at day 0.

    Deliberately NOT filtered to PBMC or miraclib - the question asks for all
    sample and treatment types, so this cannot reuse MELANOMA_MIRACLIB_PBMC.
    """
    return query(
        """
        SELECT COUNT(*)                    AS samples,
               COUNT(DISTINCT s.subject_id) AS subjects,
               AVG(c."count")              AS mean_b_cells
        FROM cell_counts c
        JOIN samples  s   ON s.sample_id    = c.sample_id
        JOIN subjects sub ON sub.subject_id = s.subject_id
        WHERE c.population = 'b_cell'
          AND sub.condition = 'melanoma'
          AND sub.sex       = 'M'
          AND sub.response  = 'yes'
          AND s.time_from_treatment_start = 0
        """,
        db_path=db_path,
    )

# --------------------------------------------------------- Part 3 presentation
# Kept here rather than in app.py so the dashboard and the batch pipeline render
# the identical figure and wording.

def boxplot(frequencies, stats, palette=None):
    """Responder vs non-responder frequency, one box pair per population."""
    palette = palette or LIGHT
    populations = sorted(stats["population"])

    figure = go.Figure()
    for response in ("yes", "no"):
        subset = frequencies[frequencies["response"] == response]
        figure.add_trace(go.Box(
            x=subset["population"],
            y=subset["percentage"],
            name=LABELS[response],
            marker_color=palette[response],
            line_width=2,
            boxpoints="outliers",
            marker_size=4,
            marker_opacity=0.45,
        ))

    # Annotate each population with its own result so the chart states its own finding.
    # The label sits just above that population's own boxes rather than at a shared
    # height, so it stays visually attached to the data it describes.
    tops = frequencies.groupby("population")["percentage"].max()
    for population in populations:
        row = stats[stats["population"] == population].iloc[0]
        figure.add_annotation(
            x=population,
            y=tops[population],
            # q is the Benjamini-Hochberg adjusted p across the five populations; it is
            # what significance is judged on, so it is shown next to the raw p, not instead.
            text=f"p = {row['p_value']:.3g}<br>q = {row['p_adjusted']:.3g}"
                 + (" *" if row["significant"] else ""),
            showarrow=False,
            yshift=26,
            align="center",
            font=dict(size=11,
                      color=palette["text"] if row["significant"] else palette["muted"]),
        )

    figure.update_layout(
        boxmode="group",
        boxgap=0.35,
        boxgroupgap=0.08,
        yaxis_title="Relative frequency (%)",
        xaxis_title=None,
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)",
        font=dict(color=palette["text"]),
        legend=dict(orientation="h", yanchor="bottom", y=1.02, x=0),
        margin=dict(t=60, r=20, b=40, l=60),
        height=520,
    )
    figure.update_yaxes(gridcolor=palette["grid"], zeroline=False)
    figure.update_xaxes(showgrid=False)
    return figure


def conclusion(stats, unit="sample"):
    """One paragraph stating what the test does and does not support.

    Significance is judged on the Benjamini-Hochberg adjusted p-value. When nothing
    survives the correction this says so plainly and still names the strongest
    candidate, because "the best signal we have, and it is not yet significant" is a
    more useful finding for Bob than a bare null.
    """
    hits = stats[stats["significant"]]

    if not hits.empty:
        parts = []
        for _, row in hits.iterrows():
            direction = "higher" if row["difference_pct"] > 0 else "lower"
            parts.append(
                f"**{row['population']}** is {direction} in responders "
                f"({row['responder_median_pct']:.2f}% vs "
                f"{row['non_responder_median_pct']:.2f}% median, "
                f"p = {row['p_value']:.3g}, BH-adjusted q = {row['p_adjusted']:.3g})"
            )
        return (f"Significant difference between responders and non-responders in "
                f"{len(parts)} of {len(stats)} populations, after Benjamini-Hochberg "
                f"correction across all {len(stats)} tests ({unit}-level data): "
                + "; ".join(parts) + ".")

    best = stats.iloc[0]
    direction = "higher" if best["difference_pct"] > 0 else "lower"
    return (
        f"**No cell population differs significantly** between responders and "
        f"non-responders once the {len(stats)} tests are corrected for "
        f"(Benjamini-Hochberg, q < {SIGNIFICANCE_LEVEL}, {unit}-level data). "
        f"The strongest candidate is **{best['population']}**, {direction} in responders "
        f"at {best['responder_median_pct']:.2f}% vs "
        f"{best['non_responder_median_pct']:.2f}% median "
        f"(raw p = {best['p_value']:.3g}, but q = {best['p_adjusted']:.3g}). "
        f"That is a {abs(best['difference_pct']):.2f}-point shift on a "
        f"{best['non_responder_median_pct']:.0f}% baseline - a small effect detected only "
        f"because the cohort is large. It warrants pre-registered follow-up in an "
        f"independent cohort, not a claim that it predicts miraclib response."
    )
