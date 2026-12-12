"""Fresh five-year registers from the same generator, for the sampling study.

Writes data/sim_losses.csv.gz (large and reproducible, so not committed).
"""

import numpy as np
import pandas as pd

from dgp import draw_register, load_params

P = load_params()
G, S = P["generator"], P["sampling_study"]

children = np.random.SeedSequence(S["seed"]).spawn(S["datasets"])
frames = []
for i, child in enumerate(children, start=1):
    main, tail = child.spawn(2)
    draws = draw_register(G, np.random.default_rng(main),
                          np.random.RandomState(tail.generate_state(1)[0]))
    frames.append(pd.DataFrame({"dataset": i, "net_loss_eur": draws["net"]}))

pd.concat(frames).to_csv("data/sim_losses.csv.gz", index=False,
                         compression={"method": "gzip", "mtime": 0})
print(f"data/sim_losses.csv.gz: {S['datasets']} datasets")
