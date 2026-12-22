"""DIPY's fits for DTI's and DKI's stage 2 (docs/validation.md, "DTI and DKI against DIPY").

    python -I bench/validation/dti_dki/fit_dipy.py OUTDIR

Reads simulate.jl's files in OUTDIR and fits each with DIPY's NLLS, the same least-squares
objective as EQUIP's default fit (fail_is_nan, so that a failure shows), on one thread, timed
(about 1.5 minutes). Writes dipy_MODEL_NOISE.f64 (Float64, voxels × columns, column-major: S0,
the six elements of D in EQUIP's order Dxx, Dyy, Dzz, Dxy, Dxz, Dyz, DKI's fifteen of V = MD²·W,
MD, FA, AD, RD, and DKI's MK, AK, RK and MKT), dipy_timings.csv and dipy_versions.txt.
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
    return np.column_stack(cols)


out = sys.argv[1]
timings = ["model,noise,voxels,seconds,warnings"]
for name, Model in (("dti", TensorModel), ("dki", DiffusionKurtosisModel)):
    bvals, bvecs = read_bvals_bvecs(f"{out}/{name}.bval", f"{out}/{name}.bvec")
    model = Model(gradient_table(bvals, bvecs=bvecs), fit_method="NLLS", return_S0_hat=True,
                  fail_is_nan=True)
    for noise in ("gaussian", "rician"):
        y = np.fromfile(f"{out}/{name}_{noise}.f64").reshape((len(bvals), -1))
        y = np.ascontiguousarray(y.T)  # voxels × images
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            start = time.perf_counter()
            fit = model.fit(y)
            seconds = time.perf_counter() - start
        timings.append(f"{name},{noise},{y.shape[0]},{seconds:.3f},{len(caught)}")
        print(timings[-1], flush=True)
        np.ascontiguousarray(columns(name, fit).T).tofile(f"{out}/dipy_{name}_{noise}.f64")

with open(f"{out}/dipy_timings.csv", "w") as f:
    f.write("\n".join(timings) + "\n")
with open(f"{out}/dipy_versions.txt", "w") as f:
    f.write(f"python {platform.python_version()}\nnumpy {np.__version__}\n"
            f"scipy {scipy.__version__}\ndipy {dipy.__version__}\n{platform.platform()}\n")
