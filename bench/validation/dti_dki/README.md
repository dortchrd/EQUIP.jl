# DTI and DKI against DIPY

Stage 2 of DTI's and DKI's validation: the plan, the pass criteria and the results are in
[docs/validation.md](../../../docs/validation.md), "DTI and DKI against DIPY". From the repository's
root, with OUTDIR a folder for the data (about 100 MB):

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
- simulate.jl: the data, Gaussian and Rician, for both tools (about 15 s).
- fit_dipy.py: DIPY's NLLS and WLS fits on one thread (about 2.5 minutes).
- compare.jl: EQUIP's fits; prints each criterion's summary, writes OUTDIR/criteria.csv and
  OUTDIR/rician.csv.
- mk_quadrature.jl: MK from DIPY's fits against the mean of K(n) by quadrature (about a minute).
- draws.jl: crlb's derived quantities by draws against EQUIP's fits (about three minutes).
- design.jl: protocol design for a derived quantity (DTI's FA, DKI's AK): which prediction
  ranks protocols as Monte Carlo does, `dti` or `dki` (about 1.5 and 10 minutes on 4 threads;
  its header has the results).
