# Proposed interface (change it in the first 10 minutes if you like)

```python
# burgers/forward.py
def solve(nu: float, nx: int = 256, nt: int = 2000, forcing=None) -> tuple:
    """Solve on x in [-1, 1], t in [0, 1]. Returns (x, t, U) with U.shape == (nt+1, nx+1)."""

def at_points(nu: float, t, x, **kw):
    """u at scattered points (t, x), by interpolating the solution of solve()."""

# data loading (everyone)
import numpy as np
t, x, u = np.loadtxt("data/base_noise1pct_r0.csv", delimiter=",", skiprows=1, unpack=True)
```

Inference results: `results/<method>_<dataset>.json`, for example
`results/mcmc_base_noise1pct_r0.json`, with keys

```json
{"nu_mean": 0.0, "nu_lo95": 0.0, "nu_hi95": 0.0, "runtime_s": 0.0, "notes": ""}
```

Person 4 collects these into the coverage plot.
