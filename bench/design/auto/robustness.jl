# =================================================================================================
# Is a protocol found by fits genuine, or has the search gamed the fit? Each protocol found by
# fitsonly.jl, fitsonly_suite.jl and fitspolish.jl, and auto's, under four checks: the score
# with the fit as searched (kmf from the grid), with the fit's starts moved (today's fit, kmf from
# one start; and the grid shifted off every tissue's true kmf; T1 from one start, 1.23 s, none of
# the truths), with every timing moved by up to ±0.5 ms (12 copies, the range), and crlb's
# objective there (Inf: the protocol cannot identify the model). Scores at seed 101 for the moved
# timings, else the mean of the yardstick's seeds.
#
# 2026-12-25 (4 threads, 5 minutes):
#
#   SIR, kmf free            as searched  one start  shifted  timings moved   crlb
#   lesion5  fits only           1.33       1.33       1.33    1.37–1.39       2.6
#            crlb+polish         7.05      13.7        6.98   23.9–130         Inf
#            auto+polish         2.8        3.45       2.82    2.79–2.95       1.69
#            auto                3.58       3.6        3.59    3.44–3.64       1.21
#   four5    fits only           1.32       1.32       1.32    1.32–1.35       1.95
#            crlb+polish         2.26       2.26       2.26    2.28–2.33       4.01
#            auto+polish         3.02       4.39       3.01    3–3.14          3.58
#            auto                3.59       4.12       3.52    3.56–3.75       2.31
#   wm5      fits start 1        0.199     95.7        1.9     0.229–0.276     1e9
#            fits start 2        0.191     19.4        0.18    0.162–0.241     1550
#            crlb+polish         0.256      0.315      0.256   1.12–6.07       Inf
#            auto+polish         0.396      0.396      0.396   0.389–0.391     0.307
#            auto                0.423      0.423      0.425   0.416–0.419     0.287
#
#   T1 IR, 4 points          as searched  one start            timings moved   crlb
#            fits only           0.00163    0.0017             0.00119–0.00182 0.00159
#            crlb+polish         0.35       2.92               0.00137–0.349   0.00138
#            auto+polish         0.00134    1.68               0.00134–0.00141 0.00135
#            auto                0.00158    1.69               0.00142–0.00173 0.00132
#
# (The protocols as printed, to the ms: T1's fits-only and crlb+polish scored 0.00116 and 0.00137
# before rounding, each on the good side of a cliff in its timings.) Three checks catch every
# protocol that gamed the fit, each catching some: crlb Inf, the model not identifiable from the
# protocol (two points the same, or T2's three echo times for four parameters, fitsonly_suite.jl);
# the score collapsing with the timings moved by less than the scanner's step (T1's two, the two
# polishes with a repeated point); and the score collapsing with the fit's starts moved (white
# matter's start 1, whose grid held kmf at its true value). Auto+polish passes all three in every
# case, as do the full search's lesion and four-tissue winners and four5's crlb+polish.
#
# Run from the repository folder (4 threads, about 5 minutes):
#   julia -t auto --project=test bench/design/auto/robustness.jl
# =================================================================================================

empty!(ARGS)                                    # so fitsonly.jl runs no search of its own
include(joinpath(@__DIR__, "fitsonly.jl"))

# A protocol's score at seed 101 for 12 copies, every timing moved by up to ±0.5 ms
function moved(d, p, make)
    rng = Xoshiro(7)
    jitter(v, hi) = clamp.(v .+ 0.001 .* (rand(rng, length(v)) .- 0.5), 0.01, hi)
    return extrema(montecarlo(d, make(p, jitter); noise = :gaussian, rng = Xoshiro(101)).value
                   for _ in 1:12)
end

const SIRROWS = [
    (:lesion5, "fits only", [0.027, 0.01, 1.481, 0.151, 0.546], [0.833, 6.135, 0.01, 4.153, 3.239]),
    (:lesion5, "crlb+polish", [0.01, 0.01, 0.135, 0.232, 1.025], [3.496, 3.496, 2.919, 2.99, 0.01]),
    (:lesion5, "auto+polish", [0.01, 0.033, 0.085, 0.497, 1.576],
     [3.596, 5.659, 3.326, 3.598, 0.014]),
    (:lesion5, "auto", [0.01, 0.033, 0.116, 0.43, 1.329], [4.545, 5.229, 3.161, 3.352, 0.01]),
    (:four5, "fits only", [0.155, 1.324, 0.01, 0.569, 0.034], [4.418, 0.01, 5.542, 2.92, 0.524]),
    (:four5, "crlb+polish", [0.01, 0.014, 0.151, 0.514, 1.052], [1.815, 6.71, 5.203, 2.143, 0.01]),
    (:four5, "auto+polish", [0.01, 0.039, 0.152, 0.576, 0.825],
     [2.644, 4.863, 2.218, 4.294, 0.013]),
    (:four5, "auto", [0.01, 0.033, 0.131, 0.538, 0.836], [2.155, 4.431, 2.145, 4.853, 0.01]),
    (:wm5, "fits start 1", [2.785, 0.882, 0.019, 0.125, 2.762],
     [0.163, 0.461, 3.243, 2.478, 0.456]),
    (:wm5, "fits start 2", [0.015, 1.041, 0.04, 0.27, 0.345], [2.976, 0.881, 0.647, 1.177, 0.342]),
    (:wm5, "crlb+polish", [0.078, 0.293, 0.389, 0.507, 0.507], [3.047, 0.836, 1.286, 0.012, 0.012]),
    (:wm5, "auto+polish", [0.01, 0.042, 0.17, 0.551, 0.638], [0.532, 2.65, 0.901, 1.639, 0.01]),
    (:wm5, "auto", [0.01, 0.047, 0.203, 0.528, 0.684], [0.496, 2.707, 0.854, 1.623, 0.01])]

println("SIR (kmf free): as searched / one start / grid shifted / timings moved / crlb")
for (case, label, TI, TD) in SIRROWS
    c, p = CASES[case], sir(TI, TD)
    dg = designfor(c, Free(start = BestOf(GRID)))
    lo, hi = moved(dg, p, (q, j) -> sir(j(q.TI, 10.0), j(q.TD, 10.0)))
    @printf("  %-8s %-13s %-6.3g %-6.3g %-6.3g %.3g–%-8.3g %.3g\n", case, label,
            mean(yardstick(dg, p)), mean(yardstick(designfor(c, Free()), p)),
            mean(yardstick(designfor(c, Free(start = BestOf(SHIFTED))), p)), lo, hi, dg(p))
end

# T1 by inversion recovery (fitsonly_suite.jl's problem): the fit as searched (T1 from its grid,
# built from the TIs) and from one start
t1scen(T1) = scenarios(T1IRTD, nominal(T1IRTD; T1 = 1.0); vary = (T1 = [0.6, 1.0, 1.5, 2.0],),
                       starts = :model, T1...)
t1kw = (snr = 200, acquisition = (TI = (0.01, 5.0), TD = (0.01, 5.0)), scantime = st,
        weights = (M0 = 0, Sf = 0, T1 = 1))
template = T1IRTD(TI = collect(range(0.05, 2.0, 4)), TD = fill(1.0, 4))
dt = ProtocolDesign(template, t1scen(()); t1kw...)
d1 = ProtocolDesign(template, t1scen((T1 = Free(start = 1.23, upper = 5.0),)); t1kw...)
t1yard(d, p) = mean(montecarlo(d, p; noise = :gaussian, rng = Xoshiro(s)).value for s in (101, 102))
println("T1 IR, 4 points: as searched / one start / timings moved / crlb")
for (label, TI, TD) in (("fits only", [0.013, 0.342, 1.251, 5.0], [1.071, 0.995, 5.0, 0.01]),
                        ("crlb+polish", [0.01, 0.01, 0.878, 5.0], [1.339, 1.332, 5.0, 0.01]),
                        ("auto+polish", [0.01, 0.01, 0.972, 5.0], [1.413, 0.899, 5.0, 0.011]),
                        ("auto", [0.01, 0.01, 0.971, 5.0], [1.174, 1.174, 5.0, 0.01]))
    p = T1IRTD(TI = TI, TD = TD)
    lo, hi = moved(dt, p, (q, j) -> T1IRTD(TI = j(q.TI, 5.0), TD = j(q.TD, 5.0)))
    @printf("  %-13s %-9.4g %-9.4g %.4g–%-9.4g %.4g\n", label, t1yard(dt, p), t1yard(d1, p),
            lo, hi, dt(p))
end
