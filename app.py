"""Interactive dashboard for Bob's analysis (Parts 2-4).

    streamlit run app.py

Reads cell_counts.db, so run `python load_data.py` first.
"""

import streamlit as st

import analysis
import load_data

st.set_page_config(page_title="Loblaw Bio - Cell Count Analysis", layout="wide")

# The dashboard is self-sufficient: on a cold container (Codespaces, Streamlit
# Community Cloud) the database will not exist yet, so build it rather than erroring.
if not analysis.DB_PATH.exists():
    with st.spinner("Building the database from cell-count.csv..."):
        load_data.main()


def theme():
    """Match the chart to the viewer's resolved theme.

    st.context.theme reports what the browser is actually rendering. st.get_option
    ("theme.base") reads *configuration* instead, and returns None when no
    .streamlit/config.toml sets it - which would pin the chart to the light palette
    and leave dark-mode viewers with near-black text on a dark background.
    """
    return analysis.DARK if getattr(st.context.theme, "type", None) == "dark" else analysis.LIGHT


# Queries are pure reads of a static database, so cache them across reruns.
summary_table = st.cache_data(analysis.summary_table)
responder_frequencies = st.cache_data(analysis.responder_frequencies)
compare_responders = st.cache_data(analysis.compare_responders)
baseline_samples = st.cache_data(analysis.baseline_samples)
baseline_breakdowns = st.cache_data(analysis.baseline_breakdowns)
mean_baseline_b_cells = st.cache_data(analysis.mean_baseline_b_cells)


st.title("Loblaw Bio - Cell Count Analysis")
st.caption("miraclib trial - immune cell population frequencies and treatment response")

frequencies_tab, response_tab, baseline_tab = st.tabs([
    "Cell Frequencies",
    "Responders vs Non-responders",
    "Baseline Subset",
])

# ----------------------------------------------------------------- Part 2
with frequencies_tab:
    st.subheader("Relative frequency of each population in each sample")

    summary = summary_table()
    search = st.text_input("Filter by sample id", placeholder="e.g. sample00000")
    if search:
        summary = summary[summary["sample"].str.contains(search, case=False, na=False)]

    st.caption(f"{len(summary):,} rows - {summary['sample'].nunique():,} samples "
               f"x {summary['population'].nunique()} populations")
    # column_config formats natively; pandas Styler caps out below this table's size.
    st.dataframe(
        summary,
        width="stretch",
        hide_index=True,
        height=560,
        column_config={
            "total_count": st.column_config.NumberColumn(format="%d"),
            "count": st.column_config.NumberColumn(format="%d"),
            "percentage": st.column_config.NumberColumn(format="%.2f"),
        },
    )

# ----------------------------------------------------------------- Part 3
with response_tab:
    st.subheader("Melanoma patients on miraclib, PBMC samples only")

    unit = st.radio(
        "Analysis unit",
        options=["sample", "subject"],
        format_func=lambda u: {
            "sample": "Per sample (every timepoint counts separately)",
            "subject": "Per subject (each patient's timepoints averaged)",
        }[u],
        horizontal=True,
    )
    if unit == "subject":
        st.caption("Each subject contributes three samples (days 0, 7 and 14). Averaging "
                   "them first means every patient is counted once.")

    frequencies = responder_frequencies(unit=unit)
    stats = compare_responders(unit=unit)

    st.plotly_chart(analysis.boxplot(frequencies, stats, theme()), width="stretch")
    st.markdown(analysis.conclusion(stats, unit))

    st.dataframe(
        stats,
        width="stretch",
        hide_index=True,
        column_config={
            "responder_median_pct": st.column_config.NumberColumn(
                "responder median %", format="%.2f"),
            "non_responder_median_pct": st.column_config.NumberColumn(
                "non-responder median %", format="%.2f"),
            "difference_pct": st.column_config.NumberColumn("difference", format="%+.2f"),
            "p_value": st.column_config.NumberColumn("p-value", format="%.4f"),
            "p_adjusted": st.column_config.NumberColumn("q (BH-adjusted)", format="%.4f"),
            "n_responder": st.column_config.NumberColumn("n responder", format="%d"),
            "n_non_responder": st.column_config.NumberColumn("n non-responder", format="%d"),
        },
    )
    st.caption(f"Two-sided Mann-Whitney U per population. Significance is judged on q, "
               f"the Benjamini-Hochberg adjusted p-value controlling the false discovery "
               f"rate across all five tests, at q < {analysis.SIGNIFICANCE_LEVEL}.")

# ----------------------------------------------------------------- Part 4
with baseline_tab:
    st.subheader("Melanoma PBMC samples at baseline (day 0) on miraclib")

    baseline = baseline_samples()
    breakdowns = baseline_breakdowns()
    st.metric("Baseline samples", f"{len(baseline):,}")

    projects, responses, sexes = st.columns(3)
    with projects:
        st.markdown("**Samples per project**")
        st.dataframe(breakdowns["samples_per_project"], width="stretch", hide_index=True)
    with responses:
        st.markdown("**Subjects by response**")
        st.dataframe(breakdowns["subjects_by_response"], width="stretch", hide_index=True)
    with sexes:
        st.markdown("**Subjects by sex**")
        st.dataframe(breakdowns["subjects_by_sex"], width="stretch", hide_index=True)

    with st.expander(f"Show the {len(baseline):,} underlying samples"):
        st.dataframe(baseline, width="stretch", hide_index=True)

    st.divider()
    st.markdown("**Average B cells - melanoma males, responders, day 0**")
    b_cells = mean_baseline_b_cells().iloc[0]
    st.metric("Mean B-cell count", f"{b_cells['mean_b_cells']:.2f}")
    st.caption(f"Across all sample types and all treatments - a wider cohort than the "
               f"subset above, as the question asks. {int(b_cells['samples']):,} samples "
               f"from {int(b_cells['subjects']):,} subjects.")
