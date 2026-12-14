# =================================================================================================
# The fewest exponentials with which each method's map stays within 1e-4, 1e-6 and 1e-8 of M0f
# of the fine reference at every finer step count (accuracy.jl), on a grid of counts.
#
#   julia --project=test bench/magnetizationtransfer/magnus/thresholds.jl    (about 3 minutes)
#
# Measured 2026-12-14 on e3fa780 (1e-4 / 1e-6 / 1e-8; segments counted with their mirror
# sharing):
#                                  :mid           :avg (merge)     :m4
#   Gaussian MT 25 ms,  1 kHz      16  48  512    32  384 4096     32  64 192
#                       2 kHz      32  32  192    32  384 3072     64  64 192
#                       4 kHz      64  64  128    64  256 3072    128 128 192
#                       8 kHz       4 128  128    16  192 1536     24 256 256
#                      16 kHz       3  12  256     6   64  768     24  64 512
#   Gaussian 90° 2 ms, on res.     24 192 2048    32  384 3072     12  32  96
#   HS inversion 10 ms            256 2048  -     384 3072  -      64 192 768
# :avgE and :rms (energy kept) need what :mid needs, or fewer; :avg (mamtsegments' rule) 4-8×
# more at 1e-6, about the same at 1e-4 (merge.jl: its counts there unchanged).
# =================================================================================================

include(joinpath(@__DIR__, "methods.jl"))

const GRID = [4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512, 768, 1024, 1536,
              2048, 3072, 4096, 6144, 8192]

# the fewest exponentials from which every finer count on the grid is within tol (map rows zr)
function fewest(method, p, M0, zr, tol)
    errs = [(nexp(method, p, N), maximum(abs, (pulsemap(method, p, X0, nodes(method, p, N), N) -
                                                M0)[zr, :])) for N in GRID]
    i = findlast(e -> e[2] > tol, errs)
    return i === nothing ? errs[1][1] : i == length(errs) ? -1 : errs[i+1][1]
end

function table(name, p, methods; rows = :z)
    Nr = max(4096, round(Int, p.T / 0.25e-6))
    M0 = pulsemap(:m4, p, X0, nodes(:m4, p, Nr), Nr)
    zr = rows === :z ? (3:4) : (1:4)
    line = @sprintf("%-34s", name)
    for method in methods, tol in (1e-4, 1e-6, 1e-8)
        line *= @sprintf(" %5s", fewest(method, p, M0, zr, tol))
    end
    println(line)
end

println("exponentials to reach 1e-4 / 1e-6 / 1e-8 of M0f in the map (-1: not on the grid)")
println(rpad("", 34), "   mid (1e-4 1e-6 1e-8) | avg | avgE | rms | m4")
ms = (:mid, :avg, :avgE, :rms, :m4)
for off in (1e3, 2e3, 4e3, 8e3, 16e3)
    table("Gaussian MT 25 ms, $(Int(off / 1e3)) kHz (Mz rows)", gaussmt(off), ms)
end
table("Gaussian 90° 2 ms, on res. (all rows)", gaussexc(), ms; rows = :all)
table("HS inversion 10 ms (all rows)", hs(), (:mid, :avg, :m4); rows = :all)
