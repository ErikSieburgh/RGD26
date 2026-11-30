Person 3: put the reference data from Ghia, Ghia & Shin (1982) here, in the format
given in SPEC.md. Double-check the transcription: it is easy for an AI (or a
human) to get a digit or a column wrong.

Ghia, U., Ghia, K. N. & Shin, C. T. (1982). High-Re solutions for incompressible flow
using the Navier–Stokes equations and a multigrid method. *J. Comput. Phys.* 48, 387–411.
https://doi.org/10.1016/0021-9991(82)90058-4

## Files (Re = 100, square cavity, 129 x 129 grid in the paper)

| File | Columns | Source in the paper |
|---|---|---|
| `ghia_re100_u.csv` | `y,u`: u on the vertical centreline x = 0.5 | Table I, p. 398, column Re = 100 (17 points) |
| `ghia_re100_v.csv` | `x,v`: v on the horizontal centreline y = 0.5 | Table II, p. 399, column Re = 100 (17 points) |
| `ghia_re100_vortex.txt` | `x,y,psi_min,omega_vc`: primary vortex | Table V, pp. 408–409, column Re = 100, row "Primary" |

Each file is a header line, the data, then `#` comment lines with the provenance at the
**end** (comments at the top would break `loadtxt(skiprows=1)` and `genfromtxt(names=True)`).
Read them with any of:

```python
np.loadtxt(f, delimiter=",", comments="#", skiprows=1)
np.genfromtxt(f, delimiter=",", comments="#", names=True)
pandas.read_csv(f, comment="#")
```

## How the transcription was checked (2026-11-30)
- Read from the page images of the PDF (Elsevier copy, 25 pages), not from memory.
- Cross-checked by script against the PDF's own text layer: every value's digits are found
  on the right page; every coordinate equals (grid pt. no. − 1)/128 rounded to 4 digits,
  using the point numbers printed in the tables. The extrema match the values the paper
  underscores (u = −0.21090 at y = 0.4531; v = −0.24533 at x = 0.8047, v = 0.17527 at x = 0.2344).
- **Limits of that check:** the text layer garbles minus signs ("-0." reads as "AI" or "a."),
  so signs were checked against the page image only, and physically (u < 0 below the centre and
  v < 0 near the right wall, as expected for a clockwise primary vortex).

## Conventions and uncertainties to keep in mind
- Lid at y = 1 moving in +x; `psi_min < 0` for the primary vortex (same sign as the
  `ASSUMPTION sign` in `scripts/harness.py`).
- The vortex centre is given at a grid point: its position is resolved only to h = 1/128 ≈ 0.008.
  Do not demand better agreement than that.
- The profile coordinates are rounded to 4 digits (e.g. 0.9766 = 125/128 = 0.97656…).
- These are Ghia's numerical results on a 129² grid, not an exact solution. Compared with
  the spectral results of Botella & Peyret (below), Ghia's centreline extrema are **1.5 % to 3.3 %
  smaller in magnitude**: u_min 0.21090 vs 0.21404 (−1.5 %), v_max 0.17527 vs 0.17957 (−2.4 %),
  v_min 0.24533 vs 0.25380 (−3.3 %). Botella's Table 2 also lists Deng et al.'s Richardson
  extrapolation (0.21405, 0.17949, 0.25399), which agrees with Botella, not Ghia.
  **Consequences for the verifier:** a well-converged solver should approach Botella, not Ghia;
  agreement with Ghia is expected only to a few per cent; and agreement with Ghia to 4 digits
  would be suspicious (see "Beware of remembering the answer" in `CLAUDE.md`).

## Second, independent reference for Re = 100: Botella & Peyret (1998)

Botella, O. & Peyret, R. (1998). Benchmark spectral results on the lid-driven cavity flow.
*Computers & Fluids* 27(4), 421–433. https://doi.org/10.1016/S0045-7930(98)00002-4
(volume, issue and pages read from the PDF's first page; DOI built from its PII S0045-7930(98)00002-4)

| File | Content | Source in the paper |
|---|---|---|
| `botella_re100_extrema.csv` | `quantity,value,x,y`: u_min on x = 0.5, v_max and v_min on y = 0.5, vorticity at the centre (0.5, 0.5) | Tables 2 and 3, p. 424, row N = 96 |

- Chebyshev collocation with the corner singularities subtracted; the extrema are converged to
  7 digits from N = 48 on (Table 2).
- **Their lid moves the other way** (u = −1 at y = 1, p. 422). The file is converted to our
  convention (x → 1 − x, u → −u, v → v, ω → −ω); the values as printed are kept in its comments.
  Checks on the conversion: their u_max at y = 0.4581 is our u_min (Ghia: y = 0.4531), and their
  x_max = 0.7630, x_min = 0.1896 become 0.2370 and 0.8104 (Ghia: 0.2344 and 0.8047).
- They give **no velocity profiles and no vortex centre at Re = 100** (their full tables are
  for Re = 1000). Profiles and the vortex centre with error bars: see Marchi et al. below.
- Vorticity: Botella defines ω = ∂v/∂x − ∂u/∂y. In our orientation that is negative in the
  primary vortex (−1.174412 at the centre); Ghia reports vortex-centre vorticity with the opposite
  sign (+3.16646). If the solver returns a vorticity, the group must fix one sign convention.
- Transcription checked by script: all 7 numbers found in the PDF's text layer for page 424.

## Third reference for Re = 100, with error bars: Marchi et al. (2021) — the best we have

Marchi, C. H., Santiago, C. D. & de Carvalho Jr., C. A. R. (2021). Lid-driven square cavity flow:
a benchmark solution with an 8192 × 8192 grid. *J. Verif. Valid. Uncert. Quant.* 6(4), 041004.
https://doi.org/10.1115/1.4052149

| File | Content | Source in the paper |
|---|---|---|
| `marchi_re100_extrema.csv` | `quantity,value,Uc`: u_min, v_min, v_max, ψ_min and their positions | Table 11, p. 041004-7 |
| `marchi_re100_u.csv` | `y,u,Uc`: u on x = 1/2, 28 points | Table 12, pp. 041004-7/8 |
| `marchi_re100_v.csv` | `x,v,Uc`: v on y = 1/2, 28 points | Table 13, p. 041004-8 |

- 2nd-order finite volume, grids up to 8192², then Richardson extrapolation over three grids;
  every value comes with its estimated discretization error `Uc` (≈ 10⁻¹⁰). Same orientation as ours.
- All profile points are multiples of 1/128, i.e. **they include all of Ghia's points** (checked),
  so the verifier can compare the solver with Marchi at exactly the points Ghia tabulates.
- Extracted by script from the PDF text layer (the numbers have 11 digits; reading them off the image
  is more error-prone); first and last rows, row counts and the extrema checked against the page images.
- **Independent confirmations:** Marchi and Botella (different methods: 2nd-order FV vs spectral) agree
  on all 7 digits Botella prints, at the same positions (u_min at y = 0.4581, v_max at x = 0.2370,
  v_min at x = 0.8104). This also confirms the mirror conversion of Botella's data above.
- Primary vortex: ψ_min = −0.10352095 at (0.61575, 0.73731) (Marchi) vs −0.103423 at (0.6172, 0.7344)
  (Ghia). Ghia's position is off by less than one of its grid spacings (1/128).
- The method itself is a template for our own convergence study: apparent order p_U from three grids
  with ratio 2, Richardson extrapolation, GCI with safety factor 1.25 (eqs. 5–10, p. 041004-4).

### What Marchi shows about Ghia (for the verifier's tolerances)
Ghia − Marchi at Ghia's points: up to 5×10⁻³ in u and up to 9×10⁻³ in v (near x = 0.86), smooth and
systematic, i.e. Ghia's grid error. **One point does not fit:** Ghia's u = −0.04775 at y = 0.0703 differs
from Marchi by 1.1×10⁻³, while its neighbours (y = 0.0625 and 0.1016) differ by only 5–7×10⁻⁵.
The value is transcribed correctly (page image and text layer agree), and Marchi's own Table 12 lists the
same 1.1×10⁻³ difference against Ghia (his ref. [6]). So it is most likely an error in Ghia's table. The
verifier should not be surprised by a large error at that one point, and should not tune anything to it.

## Higher Re (only if the twist needs it): Erturk et al.

Erturk, E., Corke, T. C. & Gokcol, C. (2005). Numerical solutions of 2-D steady incompressible
driven cavity flow at high Reynolds numbers. *Int. J. Numer. Meth. Fluids* 48, 747–774.
https://doi.org/10.1002/fld.953

Erturk, E. (2009). Discussions on driven cavity flow. *Int. J. Numer. Meth. Fluids* 60, 275–294
(published online 2008). https://doi.org/10.1002/fld.1887

Nothing transcribed from these yet: they cover **square cavities at Re ≥ 1000 only**, and none of
the three papers treats a deeper cavity, so none is a reference for the twist itself. Where to look:

| Paper | Table | Content |
|---|---|---|
| Erturk et al. 2005 | Table I (p. 755) | primary vortex at Re = 1000, several grids + Richardson extrapolation, vs Botella |
| Erturk et al. 2005 | Table V (p. 764) | primary and secondary vortices, Re = 1000 … 21 000 (601² grid) |
| Erturk et al. 2005 | Tables VI, VII (pp. 768–769) | u and v on the centrelines, Re = 1000 … 21 000 |
| Erturk 2009 | Table I (p. 282) | vortex properties, Re = 1000 … 20 000 (values differ slightly from the 2005 Table V; read the paper for the grid) |
| Botella & Peyret 1998 | Tables 6, 9–15 (pp. 425–430) | Re = 1000: vortices, centreline u, v, p, ω |

Two points from Erturk (2009) that matter for **verification and validation of the twist**:
- **A check that needs no reference (conservation):** the net flow rate through any line across the
  cavity must be zero, e.g. Q1 = |∫₀¹ u(0.5, y) dy| and Q2 = |∫₀¹ v(x, 0.5) dx| (his Table II,
  p. 285, normalised by Qc = 0.5, gives 10⁻¹¹ to 10⁻⁸ for his solutions). For a deep cavity the
  vertical-line integral runs over 0 ≤ y ≤ aspect. This works for any Re and aspect.
- **Limits of the 2D model (validation):** he cites a 3D stability analysis (Albensoeder et al.)
  in which the steady 2D flow in a square cavity becomes unstable to 3D Taylor–Görtler-like
  vortices at Re ≈ 786, and 2D Hopf bifurcations near Re ≈ 8000 (pp. 285–290). A steady 2D
  solution above those values can be mathematically correct and still not describe a real flow.
  These thresholds are for the **square** cavity; for a deeper one they are not known to us.

## Deep cavities (the twist): what the literature says, qualitatively

Kuhlmann, H. C. & Romanò, F. *The lid-driven cavity*. Review, TU Wien (the PDF we have is a
preprint dated 2018-04-03 that does not name the book or journal; look it up before citing it on a slide).

**Different scaling:** x ∈ [−1/2, 1/2], lid velocity = Re (viscous scale), Γ = depth/width (p. 6).
Γ is our `aspect`, and Re = UL/ν with L the width, as in ours; any number taken from it must be
converted (positions shifted by 1/2, velocities divided by Re).

What to expect, with page numbers in the PDF:
- **Deep cavities (Γ ≫ 1): a stack of counter-rotating vortices** (p. 21; Fig. 10, p. 22, shows three
  vortices for Re = 1000, Γ = 3). Each weaker vortex is driven by the one above. In creeping flow, far
  from the lid, the eddies repeat with depth Δy ≈ 1.39 widths (Moffatt 1964, quoted p. 21). For
  `aspect` = 2 expect at least a second vortex below the primary one, with ψ of the opposite sign.
  This is a qualitative check that needs no reference data.
- **Steady or not?** For Γ = 2 the 2D flow becomes time-dependent at Re_c between 2000 and 5000
  (Goodrich et al. 1990, quoted p. 22); for Γ = 1 near Re ≈ 8000–10 000. A steady solver that does not
  converge above that may be telling the truth.
- **3D instability:** for Γ = 1 the 2D flow is unstable to 3D Taylor–Görtler vortices at Re_c = 786.3 ± 6
  (p. 28; experiments: 791 ± 15). For deep cavities (Γ > 1.207) another 3D centrifugal mode is critical
  (p. 28). So for Re ≳ 800 a 2D result is a model answer, not what an experiment would show.
- Albensoeder and Lin et al. (2011, lattice Boltzmann, deep cavities) are cited there; we do **not** have
  numerical data for a deep cavity. Under SPEC the twist has no reference anyway.

## Other papers checked (nothing transcribed)

| Paper | What it has | Why not used |
|---|---|---|
| AbdelMigid, T. A., Saqr, K. M., Kotb, M. A. & Aboelfarag, A. A. (2017). Revisiting the lid-driven cavity flow problem: review and new steady state benchmarking results using GPU accelerated code. *Alexandria Eng. J.* 56, 123–135. https://doi.org/10.1016/j.aej.2016.09.013 | Literature table (Table 1); vortex properties Re = 100 … 5000 (Tables 3–7); centreline profiles (Tables 8, 9) | Re = 100 is already covered better by Marchi and Botella; square cavity only |
| Chiang, T. P., Sheu, W. H. & Hwang, R. R. (1998). Effect of Reynolds number on the eddy structure in a lid-driven cavity. *Int. J. Numer. Meth. Fluids* 26, 557–579 | 3D finite-volume cavity, depth:width 1:1, span:width 3:1; transition from 2D to 3D and to oscillatory flow with Re | 3D, square: useful as background for "is 2D valid?", not as data |

The PDFs themselves are not in the repository (copyright); each person keeps a local copy.
