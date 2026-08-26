-- Schema for the Loblaw Bio cell-count database.
--
-- Three tables follow the natural grain of the data:
--   subjects     one row per patient   (attributes verified constant across their samples)
--   samples      one row per specimen  (each subject has several, at different timepoints)
--   cell_counts  one row per population per sample
--
-- cell_counts is stored long rather than as five count columns. Every question Bob asks is
-- "per population", so long format makes those queries a GROUP BY instead of a five-way
-- UNION, and a sixth population becomes an INSERT rather than a schema change.

PRAGMA foreign_keys = ON;

DROP VIEW  IF EXISTS v_sample_frequencies;
DROP TABLE IF EXISTS cell_counts;
DROP TABLE IF EXISTS samples;
DROP TABLE IF EXISTS subjects;

CREATE TABLE subjects (
    subject_id TEXT    PRIMARY KEY,
    project    TEXT    NOT NULL,
    condition  TEXT    NOT NULL,
    age        INTEGER NOT NULL CHECK (age > 0),
    sex        TEXT    NOT NULL CHECK (sex IN ('M', 'F')),
    treatment  TEXT    NOT NULL,
    -- NULL for the untreated healthy arm, which has no response to record.
    response   TEXT             CHECK (response IN ('yes', 'no'))
);

CREATE TABLE samples (
    sample_id                 TEXT    PRIMARY KEY,
    subject_id                TEXT    NOT NULL REFERENCES subjects(subject_id),
    sample_type               TEXT    NOT NULL,
    time_from_treatment_start INTEGER NOT NULL
);

CREATE TABLE cell_counts (
    sample_id  TEXT    NOT NULL REFERENCES samples(sample_id),
    population TEXT    NOT NULL,
    "count"    INTEGER NOT NULL CHECK ("count" >= 0),
    PRIMARY KEY (sample_id, population)
);

CREATE INDEX idx_samples_subject    ON samples(subject_id);
CREATE INDEX idx_samples_type_time  ON samples(sample_type, time_from_treatment_start);
CREATE INDEX idx_subjects_cohort    ON subjects(condition, treatment, response);

-- Part 2: relative frequency of each population within each sample.
-- Defined once here so the dashboard and the tests read identical numbers.
CREATE VIEW v_sample_frequencies AS
SELECT
    sample_id                                             AS sample,
    SUM("count") OVER (PARTITION BY sample_id)            AS total_count,
    population                                            AS population,
    "count"                                               AS "count",
    100.0 * "count" / SUM("count") OVER (PARTITION BY sample_id) AS percentage
FROM cell_counts;
