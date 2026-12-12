"""True tail quantities of the generator, by Monte Carlo (data/oracle_truth.csv).

The analysis normally cannot know these. Here the data are synthetic, so every
model can be scored against them.
"""

import numpy as np
import pandas as pd

from dgp import draw_severity, load_params

P = load_params()
G, A, O = P["generator"], P["analysis"], P["oracle"]
u = A["threshold_eur"]
rng = np.random.default_rng(O["seed"])

net, tail = draw_severity(G, rng, O["draws"])
rows = []
for level in A["confidence_levels"]:
    var = float(np.quantile(net, level))
    rows.append(("VaR", level, var))
    rows.append(("ES", level, float(net[net >= var].mean())))

exceed = net > u
rows.append(("p_exceed_u", np.nan, float(exceed.mean())))
rows.append(("tail_share_of_exceedances", np.nan, float(tail[exceed].mean())))

# Annual aggregate loss: Poisson frequency at the true annual rate
rate = G["n_events"] / G["n_years"]
counts = rng.poisson(rate, O["aggregate_years"])
totals = np.empty(O["aggregate_years"])
for start in range(0, O["aggregate_years"], 10_000):
    k = counts[start:start + 10_000]
    losses, _ = draw_severity(G, rng, int(k.sum()))
    year = np.repeat(np.arange(k.size), k)
    totals[start:start + k.size] = np.bincount(year, weights=losses, minlength=k.size)
var = float(np.quantile(totals, P["aggregate"]["level"]))
rows.append(("aggregate_mean", np.nan, float(totals.mean())))
rows.append(("aggregate_VaR", P["aggregate"]["level"], var))
rows.append(("aggregate_ES", P["aggregate"]["level"], float(totals[totals >= var].mean())))

out = pd.DataFrame(rows, columns=["quantity", "confidence_level", "value"])
out.to_csv("data/oracle_truth.csv", index=False)
print(out.to_string(index=False))
