# =================================================================================================
# Each method's error against a fine reference, in one pulse's map from a spoiled state (as
# `_playedpulse`: the Mz rows for an MT pulse, all rows on resonance) and in its Jacobian in
# (B1, B0, kmf, PSR, T2m), each column per relative change (B0 per 100 Hz), at N = 1 to 4096
# steps. The reference: 4th-order Magnus at 0.25 µs, against 0.5 µs within 1e-11.
#
#   julia --project=test bench/magnetizationtransfer/magnus/accuracy.jl      (about 3 minutes)
#
# Printed as exponentials:map error/Jacobian error. Measured 2026-12-14 on e3fa780: a block is
# exact in one step by every method; Gaussian MT pulses (25 ms, 500°) at 1, 4 and 16 kHz: at the
# counts that reach 1e-6, :m4 needs as many or more exponentials than :mid; where its steps are
# long for the offset its errors reach 0.1-2 in the map and up to 2e2 in the Jacobian. On
# resonance (a 90° Gaussian, 2 ms; an HS inversion, 10 ms) :m4 is 4th order and needs 4-10×
# fewer. Wherever a method has converged, its Jacobian's error is 1-5× its map's.
# =================================================================================================

include(joinpath(@__DIR__, "methods.jl"))

const NS = [1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096]

# the reference: 4th-order Magnus at h ≈ 0.25 µs, checked against 0.5 µs
function reference(p)
    Nr = max(4096, round(Int, p.T / 0.25e-6))
    M, J = mapjac(:m4, p, X0, nodes(:m4, p, Nr), Nr)
    M2, J2 = mapjac(:m4, p, X0, nodes(:m4, p, Nr ÷ 2), Nr ÷ 2)
    @printf("  reference: %d steps; against half as many: map %.1e, Jacobian %.1e\n",
            Nr, maximum(abs, M - M2), maximum(abs, J - J2))
    return M, J
end

# per method: map error (rows Mz, rows Mxy), Jacobian error, at each N
function scan(name, p; methods = (:mid, :avg, :avgE, :m4), rows = :z)
    println("== ", name)
    M0, J0 = reference(p)
    zr = rows === :z ? (3:4) : (1:4)
    for method in methods
        line = @sprintf("  %-5s", method)
        for N in NS
            N > 4096 && continue
            nd = nodes(method, p, N)
            M, J = mapjac(method, p, X0, nd, N)
            em = maximum(abs, (M - M0)[zr, :])
            ej = maximum(abs, (J - J0)[vcat([zr .+ 4(c - 1) for c in 1:3]...), :])
            line *= @sprintf(" %4d:%.0e/%.0e", nexp(method, p, N), em, ej)
        end
        println(line)
    end
end

scan("block 180°, 1 ms, on resonance (B0 100 Hz): all rows", block; rows = :all)
for off in (1e3, 4e3, 16e3)
    scan("Gaussian MT 500°, 25 ms, $(Int(off)) Hz (B0 100 Hz): Mz rows", gaussmt(off))
end
scan("Gaussian 90°, 2 ms, on resonance (B0 100 Hz): all rows", gaussexc(); rows = :all)
scan("HS inversion 10 ms, 15 µT (B0 100 Hz): all rows", hs(); methods = (:mid, :avg, :m4),
     rows = :all)
