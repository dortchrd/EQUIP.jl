# =================================================================================================
# EQUIPSciMLBaseExt: SciML's ODE solvers for QMTMAMT's RF pulses (loaded with any of them:
# SciMLBase comes with OrdinaryDiffEq and its sub-packages, `using OrdinaryDiffEqTsit5`)
#
# QMTMAMT with `solver = Tsit5()` (or any of SciML's ODE algorithms) plays each RF pulse by
# solving its Bloch–McConnell equations as an ODE (src/models/magnetizationtransfer/blochmcconnell.jl, `_pulsemap`, which
# holds the physics); here only the solve, `_odesolve(solver, f, V0, T, tstops, tol)`: the state
# after T seconds of dV/dt = f(V, nothing, t) from V0, out of place on a static vector, stepping
# on `tstops`, only the end kept; dual numbers pass through (a fit's derivatives, crlb's). EQUIP
# itself does not depend on SciML (the owner, 2026-11-28: "benchmark against ode solvers (this is
# where Julia shines ...)"; docs/design.md item 6).
module EQUIPSciMLBaseExt

using EQUIP
using SciMLBase: ODEProblem, AbstractODEAlgorithm, solve

function EQUIP._odesolve(solver::AbstractODEAlgorithm, f, V0, T, tstops, tol)
    T <= 0 && return V0
    prob = ODEProblem(f, V0, (zero(T), T))
    return solve(prob, solver; reltol = tol, abstol = tol, tstops, save_everystep = false, save_start = false).u[end]
end

end
