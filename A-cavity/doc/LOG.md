# LOG: what the AI got wrong

One entry per incident. Short is fine.

| Time | Who | What the AI did wrong | How we caught it | What we did |
|---|---|---|---|---|
| 2026-11-30 | builder | Claude gave `.venv/bin/python -m pytest -q` without saying it must run from `A-cavity/` | command failed from repo root: "No such file or directory" | ran it from `A-cavity/`; SPEC already says to run everything from there |
| 2026-11-30 | reviewer | Claude put provenance `#` comments at the top of the Ghia CSVs; `genfromtxt(names=True)` took the first comment as the header and `loadtxt(skiprows=1)` hit the real header | its own read-back script failed | moved the comments to the end of each file; documented the read commands in `doc/refs/README.md` |
| 2026-11-30 | reviewer | Claude's cross-check script listed grid point 31 for y = 0.2813 in Table I (the paper prints 37) | the check flagged a coordinate mismatch; the PDF page showed the data file was right and the script wrong | fixed the script; a failing check needs a look at the source before anything is changed |
| 2026-11-30 | reviewer | Claude wrote the Botella & Peyret volume/pages, an author's accents and a "finer grid" claim about Erturk 2009 from memory into `doc/refs/README.md` | self-check: every bibliographic detail re-read from the PDFs | the citation was right; the unverified claim and the accents were removed. Citations are reference data too |
| 2026-11-30 | reviewer | (near miss) Botella & Peyret drive the lid with u = −1: their extrema sit at mirrored x and their vorticity has the opposite sign | their Table 2 lists Ghia's v extrema at x = 0.7656 / 0.1953 instead of Ghia's printed 0.2344 / 0.8047; confirmed on p. 422 | converted to our convention, kept the printed values in the file comments |
| 2026-11-30 | reviewer | Claude first wrote in `doc/refs/README.md` that a converged solver "may differ from Ghia in the 3rd–4th digit"; Botella and Marchi show Ghia is off by up to 9×10⁻³ (3–4 %) and has one outlier (u at y = 0.0703) | comparing three independent references point by point | corrected the README; tolerances against Ghia must be a few per cent, and the best reference for Re = 100 is Marchi (with error bars) |
