"""The data-generating process, shared by the register, the oracle and the sampling study.

Settings come from params.yaml so the three cannot drift apart.
"""

from pathlib import Path
import sys

import numpy as np
import yaml
from scipy import stats


def load_params():
    if not (Path("_quarto.yml").exists() and Path("params.yaml").exists()):
        sys.exit("Run this script from the repository root (the folder holding params.yaml).")
    with open("params.yaml", encoding="utf-8") as f:
        return yaml.safe_load(f)


def tail_count(g, n):
    return n - int(np.round(n * g["bulk_fraction"]))


def draw_bulk_gross(g, rng, size):
    raw = rng.lognormal(mean=np.log(g["bulk_median_eur"]), sigma=g["bulk_sigma"], size=size)
    return np.maximum(raw, g["bulk_floor_eur"])


def draw_register(g, rng, tail_rng):
    """One register of n_events losses with a fixed bulk/tail allocation.

    The order of the random draws is part of the data definition: changing it
    changes the published register.
    """
    n = g["n_events"]
    n_tail = tail_count(g, n)
    n_bulk = n - n_tail

    n_days = (np.datetime64(g["date_end"]) - np.datetime64(g["date_start"])).astype(int)
    day_offsets = np.sort(rng.integers(0, n_days, size=n))

    component = np.array(["bulk"] * n_bulk + ["tail"] * n_tail)
    rng.shuffle(component)
    bulk = component == "bulk"
    tail = ~bulk

    gross = np.empty(n)
    gross[bulk] = np.round(draw_bulk_gross(g, rng, n_bulk), 2)
    gross[tail] = np.round(
        stats.pareto.rvs(b=g["tail_pareto_b"], scale=g["tail_scale_eur"],
                         size=n_tail, random_state=tail_rng),
        2,
    )

    rates = np.empty(n)
    rates[bulk] = rng.uniform(*g["bulk_recovery"], size=n_bulk)
    rates[tail] = rng.uniform(*g["tail_recovery"], size=n_tail)

    recovery = np.round(gross * rates, 2)
    return {
        "day_offsets": day_offsets,
        "component": component,
        "gross": gross,
        "recovery": recovery,
        "net": np.round(gross - recovery, 2),
    }


def draw_severity(g, rng, size):
    """Independent single-event net losses from the true mixture.

    Membership is random with the same expected tail share as the register.
    """
    tail = rng.random(size) < 1 - g["bulk_fraction"]
    n_tail = int(tail.sum())
    net = np.empty(size)
    net[~tail] = draw_bulk_gross(g, rng, size - n_tail) * (
        1 - rng.uniform(*g["bulk_recovery"], size=size - n_tail))
    net[tail] = (g["tail_scale_eur"] * (1 - rng.random(n_tail)) ** (-1 / g["tail_pareto_b"])
                 * (1 - rng.uniform(*g["tail_recovery"], size=n_tail)))
    return net, tail
