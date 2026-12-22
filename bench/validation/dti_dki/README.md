# DTI and DKI against DIPY

Stage 2 of DTI's and DKI's validation, on the template that every family follows: the design and
the results are in [docs/validation.md](../../../docs/validation.md), "Stage 2: the design" and "DTI
and DKI against DIPY". From the repository's root, with OUTDIR a folder for the data (about 20 MB):

```bash
julia --project=bench bench/validation/dti_dki/simulate.jl OUTDIR
```

```bash
python3 -m venv OUTDIR/venv && OUTDIR/venv/bin/pip install -r bench/validation/dti_dki/requirements.txt
```

```bash
OUTDIR/venv/bin/python -I bench/validation/dti_dki/fit_dipy.py OUTDIR
```

```bash
julia -t auto --project=bench bench/validation/dti_dki/compare.jl OUTDIR
```

- cases.jl: the protocols, the tissues and the noise, shared by the two Julia scripts.
- simulate.jl: the data, Gaussian and Rician, as plain files both tools read (about 15 s).
- fit_dipy.py: DIPY's NLLS fits on one thread, timed (about 10 s).
- compare.jl: EQUIP's fits of the same files; prints a verdict for each question (EQUIP against
  DIPY, crlb against the fits) and for convergence, and the speed; writes OUTDIR/results.csv
  (about 4 minutes on 4 threads, most of it compiling).

The steps meet only through OUTDIR's files, so the middle one can run on another machine.

A study kept beside them, not part of the check: design.jl, protocol design for a derived quantity
(DTI's FA, DKI's AK), which prediction of its error ranks protocols as Monte Carlo does (its header
has the results; docs/decisions.md, 2026-12-21).
