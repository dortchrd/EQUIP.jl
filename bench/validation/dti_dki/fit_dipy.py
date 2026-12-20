"""DIPY's fits for DTI's and DKI's stage 2 (docs/validation.md, "DTI and DKI against DIPY").

    python -I bench/validation/dti_dki/fit_dipy.py OUTDIR

Reads simulate.jl's files in OUTDIR and fits each with DIPY's NLLS (fail_is_nan, so that a
failure shows) and WLS, its default, on one thread: the tissue voxels and CSF's (the last)
apart, each timed. Writes dipy_MODEL_NOISE_METHOD.f64
(Float64, voxels × columns, column-major: S0, the six elements of D in EQUIP's order Dxx, Dyy,
Dzz, Dxy, Dxz, Dyz, DKI's fifteen of V = MD²·W, MD, FA, AD, RD, DKI's MK, AK, RK and MKT, and
the smallest eigenvalue), dipy_timings.csv and dipy_versions.txt.
"""
import os

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[var] = "1"  # one thread: set before NumPy loads its linear algebra

import platform
import sys
import time
import warnings

import dipy
import numpy as np
import scipy
from dipy.core.gradients import gradient_table
from dipy.io.gradients import read_bvals_bvecs
from dipy.reconst.dki import DiffusionKurtosisModel
from dipy.reconst.dti import TensorModel


def columns(name, fit):
    """The columns written for one fit, in the order of the module's docstring."""
    q = fit.quadratic_form
    cols = [fit.S0_hat, q[:, 0, 0], q[:, 1, 1], q[:, 2, 2], q[:, 0, 1], q[:, 0, 2], q[:, 1, 2]]
    if name == "dki":
        cols += list((fit.kt * fit.md[:, None] ** 2).T)  # DIPY's kt order is EQUIP's V order
    cols += [fit.md, fit.fa, fit.ad, fit.rd]
    if name == "dki":
        cols += [fit.mk(), fit.ak(), fit.rk(), fit.mkt()]  # DIPY's defaults
    cols.append(fit.evals.min(axis=1))
    return np.column_stack(cols)


out = sys.argv[1]
timings = ["model,noise,method,voxels,seconds,warnings"]
for name, Model in (("dti", TensorModel), ("dki", DiffusionKurtosisModel)):
    bvals, bvecs = read_bvals_bvecs(f"{out}/{name}.bval", f"{out}/{name}.bvec")
    gtab = gradient_table(bvals, bvecs=bvecs)
    with open(f"{out}/{name}_cases.csv") as f:
        rows = [line.split(",") for line in f.read().split()[1:]]
    csf = min(int(r[3]) for r in rows if r[0] == "csf") - 1  # CSF's first voxel, from 0
    for noise in ("gaussian", "rician"):
        y = np.fromfile(f"{out}/{name}_{noise}.f64").reshape((len(bvals), -1))
        y = np.ascontiguousarray(y.T)  # voxels × images
        for method, options in (("NLLS", {"fail_is_nan": True}), ("WLS", {})):
            model = Model(gtab, fit_method=method, return_S0_hat=True, **options)
            cols = []
            for part, voxels in (("tissue", slice(0, csf)), ("csf", slice(csf, None))):
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always")
                    start = time.perf_counter()
                    fit = model.fit(y[voxels])
                    seconds = time.perf_counter() - start
                cols.append(columns(name, fit))
                n = y[voxels].shape[0]
                timings.append(f"{name},{noise},{method} {part},{n},{seconds:.3f},{len(caught)}")
                print(timings[-1], flush=True)
            cols = np.vstack(cols)
            np.ascontiguousarray(cols.T).tofile(f"{out}/dipy_{name}_{noise}_{method}.f64")

with open(f"{out}/dipy_timings.csv", "w") as f:
    f.write("\n".join(timings) + "\n")
with open(f"{out}/dipy_versions.txt", "w") as f:
    f.write(f"python {platform.python_version()}\nnumpy {np.__version__}\n"
            f"scipy {scipy.__version__}\ndipy {dipy.__version__}\n{platform.platform()}\n")
