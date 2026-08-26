# Grading entry points. Run in order: setup -> pipeline -> dashboard.
#
# This file must keep LF line endings; see .gitattributes. A CRLF Makefile makes
# GNU make pass the carriage return through to the shell, and every recipe fails
# with "command not found".
#
# Override the interpreter if `python3` is not on PATH: make setup PYTHON=python
PYTHON ?= python3
PORT ?= 8501

.PHONY: setup pipeline dashboard test clean

## Install all dependencies.
setup:
	$(PYTHON) -m pip install --upgrade pip
	$(PYTHON) -m pip install -r requirements.txt

## Build the database and produce every table and plot into outputs/.
pipeline:
	$(PYTHON) run_pipeline.py

## Serve the interactive dashboard.
dashboard:
	$(PYTHON) -m streamlit run app.py --server.port $(PORT) --server.address 0.0.0.0 --server.headless true

## Run the test suite.
test:
	$(PYTHON) -m pytest tests/ -q

## Remove generated artefacts.
clean:
	rm -rf outputs cell_counts.db __pycache__ tests/__pycache__ .pytest_cache
