# Run from the repository root.
PYTHON ?= $(if $(wildcard .venv/bin/python),.venv/bin/python,python3)

.PHONY: all venv data evt study test render

all: data evt study render

venv:
	python3 -m venv .venv
	.venv/bin/pip install -r requirements.txt

data:
	$(PYTHON) scripts/generate_losses.py
	$(PYTHON) scripts/oracle_truth.py

evt:
	Rscript scripts/compute_evt.R

study:
	$(PYTHON) scripts/sampling_losses.py
	Rscript scripts/sampling_study.R

test:
	Rscript -e 'testthat::test_dir("tests/testthat", stop_on_failure = TRUE)'

render:
	quarto render
