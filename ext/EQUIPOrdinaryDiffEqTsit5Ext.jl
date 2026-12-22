# =================================================================================================
# EQUIPOrdinaryDiffEqTsit5Ext: QMTMAMT's continuous RF, its pulses solved by Tsit5 (loaded with
# `using OrdinaryDiffEqTsit5`)
#
# QMTMAMT with `rf = :continuous` plays each RF pulse as a continuous function, its samples
# interpolated linearly, by solving its Bloch–McConnell equations as an ODE
# (src/models/magnetizationtransfer/blochmcconnell.jl, `_playedpulse`, which holds the physics);
# here only the solve, `_odesolve(f, V0, duration, tstops, tol)`: the state after `duration`
# seconds of dV/dt = f(V, nothing, t) from V0, out of place on a static vector, stepping on
# `tstops`, only the end kept; dual numbers pass through (a fit's derivatives, crlb's). One
# solver, Tsit5, chosen for the user, so that the RF is a switch, piecewise or continuous
# (design.md item 6). SciMLBase's `solve` runs it, a dependency of OrdinaryDiffEqTsit5, so loading
# that one loads both. EQUIP itself does not depend on SciML: the extension is optional
# (decisions.md, 2026-12-04).
module EQUIPOrdinaryDiffEqTsit5Ext

using EQUIP
using SciMLBase: ODEProblem, solve
using OrdinaryDiffEqTsit5: Tsit5

# The state after `duration` seconds from V0 (the header), its end only
function EQUIP._odesolve(f, V0, duration, tstops, tol)
    duration <= 0 && return V0
    prob = ODEProblem(f, V0, (zero(duration), duration))
    return solve(prob, Tsit5(); reltol = tol, abstol = tol, tstops,
                 save_everystep = false, save_start = false).u[end]
end

end
