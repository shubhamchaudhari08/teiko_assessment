#!/usr/bin/env python3
"""Run the whole analysis end to end and write every output to outputs/.

    python run_pipeline.py

Builds the database (Part 1), then produces the summary table (Part 2), the
responder comparison and boxplot (Part 3) and the baseline subset breakdowns
(Part 4). No interaction required - this is what `make pipeline` runs.
"""

import sys
from pathlib import Path

import analysis
import load_data

ROOT = Path(__file__).resolve().parent
OUTPUTS = ROOT / "outputs"


def write_table(frame, name):
    path = OUTPUTS / f"{name}.csv"
    # Force LF so the committed outputs are byte-identical whether the pipeline ran on
    # Windows or on the grader's Linux container. Without this pandas emits CRLF here.
    frame.to_csv(path, index=False, lineterminator=chr(10))
    print(f"  {path.relative_to(ROOT)}  ({len(frame):,} rows)")
    return path


def main():
    print("=" * 70)
    print("PART 1  Building the database")
    print("=" * 70)
    load_data.main()

    OUTPUTS.mkdir(exist_ok=True)

    print()
    print("=" * 70)
    print("PART 2  Relative frequency of each population in each sample")
    print("=" * 70)
    summary = analysis.summary_table()
    write_table(summary, "part2_cell_frequencies")
    print()
    print(summary.head(10).to_string(index=False))

    print()
    print("=" * 70)
    print("PART 3  Responders vs non-responders (melanoma, miraclib, PBMC)")
    print("=" * 70)
    for unit in ("sample", "subject"):
        stats = analysis.compare_responders(unit=unit)
        write_table(stats, f"part3_statistics_by_{unit}")
        print()
        print(f"Analysed per {unit}:")
        print(stats.to_string(index=False))
        print()
        print("  " + analysis.conclusion(stats, unit).replace("**", ""))
        print()

    # The figure uses the sample-level result, as the task words it.
    frequencies = analysis.responder_frequencies(unit="sample")
    stats = analysis.compare_responders(unit="sample")
    figure = analysis.boxplot(frequencies, stats)
    figure.update_layout(paper_bgcolor="#ffffff", plot_bgcolor="#ffffff",
                         width=1150, height=520)

    png_path = OUTPUTS / "part3_boxplot.png"
    html_path = OUTPUTS / "part3_boxplot.html"
    # include_plotlyjs="cdn" keeps this ~250KB instead of inlining 3MB of plotly.js.
    figure.write_html(html_path, include_plotlyjs="cdn")
    print(f"  {html_path.relative_to(ROOT)}")
    try:
        figure.write_image(png_path, scale=2)
        print(f"  {png_path.relative_to(ROOT)}")
    except Exception as error:  # kaleido missing or unable to start
        print(f"  (PNG export skipped: {error})", file=sys.stderr)

    print("=" * 70)
    print("PART 4  Melanoma PBMC samples at baseline (day 0) on miraclib")
    print("=" * 70)
    baseline = analysis.baseline_samples()
    write_table(baseline, "part4_baseline_samples")

    titles = {
        "samples_per_project": "Samples per project",
        "subjects_by_response": "Subjects by response",
        "subjects_by_sex": "Subjects by sex",
    }
    for name, frame in analysis.baseline_breakdowns().items():
        write_table(frame, f"part4_{name}")
        print()
        print(f"{titles[name]}:")
        print(frame.to_string(index=False))
        print()

    # Asked of a deliberately wider cohort than the subset above: melanoma males at
    # day 0 across ALL sample types and ALL treatments, not just miraclib PBMC.
    b_cells = analysis.mean_baseline_b_cells()
    write_table(b_cells, "part4_mean_b_cells_melanoma_male_responders")
    row = b_cells.iloc[0]
    print()
    print("Average B cells - melanoma males, responders, time = 0,")
    print("all sample types and all treatments:")
    print(f"  {row['mean_b_cells']:.2f}  "
          f"({int(row['samples']):,} samples from {int(row['subjects']):,} subjects)")
    print()

    print("=" * 70)
    print(f"Done. {len(list(OUTPUTS.iterdir()))} files written to outputs/")
    print("=" * 70)


if __name__ == "__main__":
    main()
