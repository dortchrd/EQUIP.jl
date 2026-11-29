# =================================================================================================
# EQUIPSciMLBaseExt: QMTODE's solver, SciML's ODE solvers (loaded with any of them: SciMLBase
# comes with OrdinaryDiffEq and its sub-packages, `using OrdinaryDiffEqTsit5`)
#
# QMTODE (src/models/qmt/qmt_ode.jl) calls `_odestep(solver, f, x, T, q, tol)`: the state after T
# seconds of dx/dt = f(x, q, t) from x. Here for any of SciML's ODE algorithms (Tsit5, Vern9, ...),
# out of place on a static vector, only the end kept, stepping on the pulse's samples (its
# amplitude's kinks); dual numbers pass through (a fit's derivatives, crlb's). EQUIP itself does not depend on SciML: the extension is loaded when a
# solver is (the owner, 2026-11-28: "benchmark against ode solvers (this is where Julia shines
# ...)"; docs/design.md item 6).
# =================================================================================================
module EQUIPSciMLBaseExt

using EQUIP
using SciMLBase: ODEProblem, AbstractODEAlgorithm, solve

function EQUIP._odestep(solver::AbstractODEAlgorithm, f, x, T, q, tol)
    T <= 0 && return x
    prob = ODEProblem(f, x, (zero(T), T), q)
    return solve(prob, solver; reltol = tol, abstol = tol, tstops = EQUIP._odekinks(q), save_everystep = false,
                 save_start = false).u[end]
end

end
