# The Tail You Cannot Fit

> Extreme Value Theory and Operational Loss Tail Estimation

Author: Patrick Lefler

Published: 2026-06-17 (revised December 2026)

Rendered: https://seeking-eureka.com/evt-operational-loss/

## Project Introduction

> How much of an operational loss tail figure comes from the data, and how much from modeling choices? A synthetic five-year register, scored against its known generator.

## Overview

A Generalized Pareto Distribution fitted to losses over a threshold (Peaks-Over-Threshold) is compared with log-normal fits and historical simulation, for a single loss and for the annual aggregate. NexaCore Financial Technologies is fictional and all euro amounts are illustrative.

The December 2026 revision replaces the June 2026 findings. The log-normal benchmark could not see the large losses, the GPD fit had stopped short of the maximum likelihood solution, and a block-maxima cross-check was misdescribed.

## Key Findings

99.9th percentile, single loss (true value €474k):

| Model | VaR | 95% interval |
|---|---|---|
| GPD | €443k | €293k–€1,103k |
| LN-full | €894k | €678k–€1,180k |
| LN-trunc | €369k | €253k–€541k |
| Historical simulation | €344k | €254k–€377k |

- Across 500 fresh registers the GPD's median estimate was 11% below the truth, and it was within ±25% of the truth 59% of the time. LN-full always overstated; LN-trunc usually understated.
- Annual 99.9% aggregate loss: spliced GPD €5.59m, LN-full €8.29m, LN-trunc €3.75m, true €6.08m.

## Reproduce

Requires R 4.5.2, Python 3.14 and Quarto 1.8.26. From the repository root:

```bash
Rscript -e 'renv::restore()'
make venv     # creates .venv from requirements.txt
make all      # data, model fits, sampling study, render
make test
```

## Repository Structure

```
evt-operational-loss/
├── index.qmd               # Overview page
├── data.qmd                # Loss register and threshold
├── models.qmd              # GPD fit and model comparison
├── capital.qmd             # Repeated sampling, annual loss, regulation
├── reproducibility.qmd     # Rebuild steps, limitations, session information
├── license.qmd             # Footer license page
├── params.yaml             # Every parameter and seed
├── R/
│   ├── 00_setup.R          # Shared by every page
│   ├── models.R            # Fitting and tail-measure functions
│   └── repro_env.R         # Environment table
├── assets/                 # Logo and favicon
├── theme.scss
├── scripts/
│   ├── dgp.py              # Data-generating process
│   ├── generate_losses.py  # Loss register
│   ├── oracle_truth.py     # True tail values from the generator
│   ├── compute_evt.R       # Fits, intervals, tests, aggregate, figures
│   ├── sampling_losses.py  # Fresh registers
│   ├── sampling_study.R    # Refits on each
│   └── brand.R             # Plot colors from _brand.yml
├── tests/testthat/         # Unit tests
├── data/                   # Generated CSVs
├── output/                 # Diagnostic PNGs
├── docs/                   # Rendered site
├── references.bib
├── INSTRUCTIONS.md         # Specification and decision log
└── Makefile
```

## License

MIT License. See [LICENSE](LICENSE).

## Contact

Patrick Lefler [https://www.linkedin.com/in/patricklefler/](https://www.linkedin.com/in/patricklefler/) | [patrick-lefler.github.io](https://patrick-lefler.github.io) | [https://substack.com/@pflefler](https://substack.com/@pflefler)
