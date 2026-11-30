# Proposed interface (change it in the first 10 minutes if you like)

```python
# cavity/solver.py
def solve(Re: float, N: int, aspect: float = 1.0) -> dict:
    """Steady lid-driven cavity. Width 1, depth `aspect`, lid at the top (y = aspect)
    moving with u = 1. N = number of grid intervals across the width.
    Re = U W / nu, based on the lid speed and the cavity WIDTH (= 1), for any aspect.

    Returns a dict with
      x   : (Nx,) grid coordinates, including the walls
      y   : (Ny,)
      u, v: (Ny, Nx) velocity components
      psi : (Ny, Nx) stream function (psi = 0 on the walls)
      info: dict with iterations, final residual, runtime in seconds
    """
```

```text
refs/ghia_re100_u.csv   y,u   (u on the vertical centreline x = 0.5)
refs/ghia_re100_v.csv   x,v   (v on the horizontal centreline y = 0.5)
refs/ghia_re100_vortex.txt    primary vortex centre (x, y) and psi_min
```

`verify/compare_ghia.py` reads the solver output and the files in `refs/`, and
writes a plot and an error table to `results/`.
