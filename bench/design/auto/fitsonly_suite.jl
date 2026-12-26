# =================================================================================================
# The search judged by fits alone (fitsonly.jl) beyond SIR: the optimizer suite's two designs
# where crlb's pick failed in profiledefault.jl and the fits are fast, T1 by inversion recovery
# with a TD per point (4 points, four T1s, T1 weighted) and myelin water's biexponential T2
# (8 echoes, fshort 0.05 and 0.25, every parameter weighted). Each searched as fitsonly.jl does
# (design(f, lower, upper), f the design's objective by fits on fixed noise, from the template, 2
# starts), beside crlb's pick and auto's (the profile, then the choice by fits; profiledefault.jl's
# searches, the same seeds), all on profiledefault.jl's yardstick (two seeds, 10,000 fits).
#
# 2026-12-25 (4 threads; mean of the two seeds):
#
#   t1_4   13 min, 163,737 scores. Both starts 0.00116–0.00117 against auto's 0.00158 and crlb's
#          0.00237, but on a cliff: rounded to the ms 0.00163, and with the timings moved by up to
#          ±0.5 ms half the copies near 0.0012 and half near 0.0017 (robustness.jl). T1's start
#          grid spans the TIs (min/5 to 5·max), so the shortest TI moves every grid point, which
#          changes a rare tail of slightly-off fits in the T1 = 2 s tissue. Not genuine.
#   t2     28 min, 178,727 scores. Start 1 1.06 against auto's 103 and crlb's 183, from TEs at
#          three times only (5, 27, 95 ms) for four parameters: crlb Inf, the model unidentifiable,
#          the fit's answer set by its starts and bounds. Start 2 53. Not genuine.
#
# `polish:NAME` instead: Nelder–Mead alone on the objective by fits (fitspolish.jl's, for SIR),
# from crlb's pick and from auto's, each result with crlb's objective there, its number of
# distinct timings, and (T1) the spread over 12 copies with every timing moved by up to ±0.5 ms.
#
# Run from the repository folder (4 threads; a problem by name, `@n` for the fits per score in
# the search, 1000 by default):
#   julia -t auto --project=test bench/design/auto/fitsonly_suite.jl t1_4 t2 polish:t1_4 polish:t2
#
# Runs with EQUIP at 0e5108e: it uses options removed since (docs/decisions.md, 2026-12-26).
# =================================================================================================

using EQUIP, Random, Printf, Statistics

const SEARCHNOISE = 2024                       # the noise of every protocol the search tries
# Scan time (s) of an inversion recovery protocol: each point's TI and TD, 0.3 s readout
st(m) = sum(m.TI .+ m.TD .+ 0.3)

# The two problems, as in profiledefault.jl: (template, scenarios, the design's keywords)
problem(name) = name == :t1_4 ?
    (T1IRTD(TI = collect(range(0.05, 2.0, 4)), TD = fill(1.0, 4)),
     scenarios(T1IRTD, nominal(T1IRTD; T1 = 1.0); vary = (T1 = [0.6, 1.0, 1.5, 2.0],),
               starts = :model),
     (snr = 200, acquisition = (TI = (0.01, 5.0), TD = (0.01, 5.0)), scantime = st,
      weights = (M0 = 0, Sf = 0, T1 = 1))) :
    (T2BiexpDecay(TE = collect(range(0.01, 0.2, 8))),
     scenarios(T2BiexpDecay, (S0 = 1.0, fshort = 0.15, T2short = 0.02, T2long = 0.08);
               vary = (fshort = [0.05, 0.25],), starts = :model),
     (snr = 200, acquisition = (TE = (0.005, 0.3),), scantime = m -> 1.0))

# A protocol on the yardstick: its objective by fits on each of profiledefault.jl's seeds
yardstick(d, p) = [montecarlo(d, p; noise = :gaussian, rng = Xoshiro(s)).value for s in (101, 102)]
# Each scenario's relative RMSE of the weighted parameters at seed 101, and the share of far fits
function errors(d, p, weighted)
    mc = montecarlo(d, p; noise = :gaussian, rng = Xoshiro(101))
    return join(("($k) " * join((@sprintf("%s %.1f%%", w, 100 * getfield(q.relrmse, w))
                                 for w in weighted), " ") *
                 @sprintf(" far %.1f%%", 100 * maximum(values(q.far)))
                 for (k, q) in enumerate(mc.results)), "; ")
end

# One problem: crlb's and auto's picks, the search by fits, then all on the yardstick
function measure(arg)
    name, n = occursin('@', arg) ? (Symbol(split(arg, '@')[1]), parse(Int, split(arg, '@')[2])) :
                                   (Symbol(arg), 1000)
    m, ss, kw = problem(name)
    d = ProtocolDesign(m, ss; kw...)
    on = ProtocolDesign(m, ss; kw..., profile = 0.5)
    weighted = name == :t1_4 ? (:T1,) : (:S0, :fshort, :T2short, :T2long)
    protocol(x) = EQUIP._sortedprotocol(d, x)
    score(x) = montecarlo(d, protocol(x); noise = :gaussian, n, rng = Xoshiro(SEARCHNOISE)).value
    x0 = EQUIP._start(d)
    score(x0)                                                       # compiled first
    r1 = design(d; starts = 4, rng = Xoshiro(1))                    # crlb's pick
    auto = montecarlo(design(on; starts = 4, rng = Xoshiro(1)); noise = :gaussian,
                      rng = Xoshiro(2)).protocol
    t = @elapsed r = design(score, d.lower, d.upper; start = x0, starts = 2, rng = Xoshiro(21))
    println("== ", name, ": ", length(ss), " scenarios, ", length(d.lower), " dimensions, ",
            n, " fits a scenario per score")
    @printf("  fits-only search: %.0f min, %d protocols scored, best %.4g on its own noise\n",
            t / 60, r.evaluations, r.value)
    rows = [[("start $i", protocol(x)) for (i, x) in enumerate(r.startprotocols)];
            ("crlb", r1.protocol); ("auto", auto)]
    for (label, p) in rows
        v = yardstick(d, p)
        @printf("  %-8s by fits %.4g [%.4g–%.4g]  crlb %.4g\n", label, mean(v), minimum(v),
                maximum(v), d(p))
        println("      ", errors(d, p, weighted))
        println("      ", join((string(k, " ", round.(getfield(p, k); digits = 3))
                                for k in keys(kw.acquisition)), "  "))
    end
    flush(stdout)
end

# Nelder–Mead on the objective by fits, from crlb's pick and from auto's
function polishproblem(name)
    m, ss, kw = problem(name)
    d = ProtocolDesign(m, ss; kw...)
    on = ProtocolDesign(m, ss; kw..., profile = 0.5)
    protocol(x) = EQUIP._sortedprotocol(d, x)
    calls = Ref(0)
    score(x) = (calls[] += 1; montecarlo(d, protocol(x); noise = :gaussian, n = 1000,
                                         rng = Xoshiro(SEARCHNOISE)).value)
    obj = EQUIP.VectorObjective(score, d.lower, d.upper, nothing, nothing)
    crlbpick = design(d; starts = 4, rng = Xoshiro(1))
    autopick = montecarlo(design(on; starts = 4, rng = Xoshiro(1)); noise = :gaussian,
                          rng = Xoshiro(2))
    fields = keys(kw.acquisition)
    timings(p) = reduce(vcat, (collect(getfield(p, k)) for k in fields))
    println("== polish: ", name)
    for (label, x0) in (("from crlb's pick", crlbpick.x), ("from auto's pick",
                        autopick.protocol isa typeof(m) ? timings(autopick.protocol) : nothing))
        x0 === nothing && continue
        calls[] = 0
        t = @elapsed (x, _, _) = EQUIP._polish(obj, x0, EQUIP._rank(obj, x0);
                                               iterations = 200 * length(x0))
        p, p0 = protocol(x), protocol(x0)
        v0, v = yardstick(d, p0), yardstick(d, p)
        @printf("  %s: %.0f s, %d scores; before %.4g  after %.4g [%.4g–%.4g]; crlb %.4g; \
                 %d distinct timings of %d\n", label, t, calls[], mean(v0), mean(v),
                minimum(v), maximum(v), d(p), length(unique(round.(x; digits = 4))), length(x))
        if name == :t1_4
            rng = Xoshiro(7)
            moved(q) = T1IRTD(TI = clamp.(q.TI .+ 0.001 .* (rand(rng, 4) .- 0.5), 0.01, 5.0),
                              TD = clamp.(q.TD .+ 0.001 .* (rand(rng, 4) .- 0.5), 0.01, 5.0))
            w = sort([montecarlo(d, moved(p); noise = :gaussian, rng = Xoshiro(101)).value
                      for _ in 1:12])
            println("      moved ±0.5 ms: ", join(map(y -> @sprintf("%.4g", y), w), " "))
        end
        println("      ", join((string(k, " ", round.(getfield(p, k); digits = 3))
                                for k in fields), "  "))
        flush(stdout)
    end
end

for arg in ARGS
    startswith(arg, "polish:") ? polishproblem(Symbol(arg[8:end])) : measure(arg)
end
