# =================================================================================================
# The time a map and its Jacobian (5 partials) take, per exponential, segments (:mid) against
# 4th-order Magnus (:m4): what the commutator and the second node cost.
#
#   julia -t 1 --project=test bench/magnetizationtransfer/magnus/timing.jl  (about a minute)
#
# Measured 2026-12-14 on e3fa780, one thread: per exponential 0.25-0.33 µs (:mid) and 0.15-0.28
# (:m4) in plain numbers, 1.1-2.8 and 1.0-2.6 µs for the Jacobian; so a pulse's cost is its count
# of exponentials, the commutator not measurable beside them.
# =================================================================================================

include(joinpath(@__DIR__, "methods.jl"))

# per exponential, Float64 map and 5-partial Jacobian, at N steps (µs)
function pertime(method, p, N)
    nd = nodes(method, p, N)
    tm = besttime(() -> pulsemap(method, p, X0, nd, N); n = 20)
    jacobian() = ForwardDiff.jacobian(y -> vec(pulsemap(method, p, y, nd, N)), X0)
    tj = besttime(jacobian; n = 20)
    k = nexp(method, p, N)
    return tm, tj, k
end
for (name, p) in (("Gaussian MT 4 kHz", gaussmt(4e3)), ("Gaussian MT 16 kHz", gaussmt(16e3)),
                  ("Gaussian 90° on resonance", gaussexc()), ("HS inversion", hs()))
    println("== ", name)
    for method in (:mid, :m4), N in (64, 256)
        tm, tj, k = pertime(method, p, N)
        @printf("  %-4s N %4d: %4d exps; map %7.1f µs (%.2f per exp), ", method, N, k, 1e6tm,
                1e6tm / k)
        @printf("Jacobian %8.1f µs (%.2f per exp)\n", 1e6tj, 1e6tj / k)
    end
end
