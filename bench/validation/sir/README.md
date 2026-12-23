# SIR qMT against qMRLab

Stage 2 of SIR qMT's validation, on the template that every family follows: the design and the
results are in [docs/validation.md](../../../docs/validation.md), "Stage 2: the design" and "SIR
qMT against qMRLab". From the repository's root, with OUTDIR a folder for the data (about 6 MB)
and QMRLAB a copy of qMRLab at v3.0.0 (`git clone --branch v3.0.0
https://github.com/qMRLab/qMRLab.git`):

```bash
julia --project=bench bench/validation/sir/simulate.jl OUTDIR
```

```bash
matlab -batch "addpath('bench/validation/sir'); fit_qmrlab('OUTDIR', 'QMRLAB')"
```

```bash
julia -t auto --project=bench bench/validation/sir/compare.jl OUTDIR
```

In Octave instead of MATLAB (with its optim package; on Ubuntu, `apt-get install octave
octave-optim octave-io octave-image`):

```bash
octave --no-gui --eval "addpath('bench/validation/sir'); fit_qmrlab('OUTDIR', 'QMRLAB')"
```

- cases.jl: the protocols, the fits, the tissues and the noise, shared by the two Julia scripts.
- simulate.jl: the data, Gaussian and Rician, and the settings qMRLab is given, as plain files
  (a few seconds).
- fit_qmrlab.m: qMRLab's `qmt_sirfse` fits, its settings matched to EQUIP's, timed (about 12
  minutes in Octave on one core).
- compare.jl: EQUIP's fits of the same files; prints a verdict for each question (EQUIP against
  qMRLab, crlb against the fits) and for convergence, and the speed; writes OUTDIR/results.csv.

The steps meet only through OUTDIR's files, so the middle one can run on another machine: copy
OUTDIR there and back.
