# Proposed interface (change it in the first 10 minutes if you like)

All lengths are scaled with the period, L = 1. The gas stripe is centred in the period.

```python
# slip/parallel.py
def b_parallel(phi: float, N: int, bs: float = float("inf"), H: float = float("inf")) -> float:
    """Effective slip length for shear flow parallel to the stripes.
    phi: gas fraction; N: resolution (points per period);
    bs: local slip length on the gas stripes (inf = shear-free);
    H: channel height (inf = semi-infinite shear flow)."""

# slip/perpendicular.py
def b_perpendicular(phi, N, bs=float("inf"), H=float("inf")) -> float:
    """Same, for flow perpendicular to the stripes."""

# slip/analytical.py
def b_parallel_exact(phi): ...
def b_perpendicular_exact(phi): ...
```

Results: `results/<name>.csv` with columns `phi,N,bs,H,b`.
