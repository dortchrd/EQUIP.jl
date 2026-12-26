# =================================================================================================
# A protocol search that needs no specialist knowledge, measured (SIR, kmf free or fixed): crlb
# searches supply the candidates and Monte Carlo, with fits started as `fit` starts them, chooses.
#
#   crlb only     design's own pick, 8 starts, no profile: what a user gets knowing nothing
#   hand recipe   the guide's: kmf started from a grid, `profile = 0.5`, 4 starts, montecarlo(r)
#   auto          8 starts with `profile = 0.5` and 8 without, every start's protocol scored by
#                 Monte Carlo on the same noise, the best kept; `plain` with kmf = Free() as a
#                 user writes it, `grid` with kmf started from a grid as if the model supplied it
#   published     Dortch 2018's scheme with as many points, where there is one
#
# Every protocol kept is then measured on one yardstick: the design's objective by fits
# (montecarlo(d, p), 10,000 fits a tissue), on three seeds shared by all protocols, under the fit
# as `fit` does it today (kmf from 12.5) and with kmf started from the grid.
#
# 2026-12-24 (4 threads, the whole run 15 minutes): the design's objective by fits (relative MSE
# × T, the worst tissue's; PSR alone weighted where kmf is free), mean of the three seeds under
# today's fit; lower is better. The last column: auto's time, search and Monte Carlo.
#
#                          crlb    hand    auto,   auto,   published   time
#                          only   recipe   plain   grid
#   lesion, 5 points       51.7    4.08    10.4    3.61     7.37       29 s
#   lesion, 6 points       41.6    3.14    16.8    3.02      —         37 s
#   lesion, 8 points       43.7    3.41    23.5    3.93      —         59 s
#   white matter, 5        10.8    0.42    1.54    0.42     6.90       30 s
#   four tissues, 5        27.8    10.8    21.4    4.11     7.31       87 s
#   four, kmf fixed, 4     0.23    0.23    0.23     —       0.24       17 s
#
# - kmf as a user writes it (`Free()`, from 12.5) leaves the profile's fits starting at the fit
#   alone, which miss the valley: the search keeps protocols Monte Carlo scores 10–30, and Monte
#   Carlo can only choose among what it is given. With kmf from the grid, auto matches the hand
#   recipe (within the seeds' spread; 8 points 15% worse, another set of starts) or beats it
#   (four tissues 2.6×), and beats the published schemes under this objective (1.8–16×).
# - The search without the profile never supplied the winner where kmf is free (0 of 5); with
#   kmf fixed every candidate scored 0.23, crlb's own pick.
# - Monte Carlo is not the cost: 16 protocols at 10,000 fits a tissue in 1–3 s. The profile
#   search is (23–83 s for 8 starts).
# - The grid in the yardstick's fits: at the protocols chosen with the profile, the same within
#   1% but four tissues (4.11 → 3.59, hand 10.8 → 7.89). At crlb's own picks it differs: worse in
#   the lesion (51.7 → 105: the fits now reach the valley's far end, which the start at 12.5, near
#   the lesion's true 20, had hidden), better in white matter (10.8 → 5.45, its true kmf 5).
#
# Run from the repository folder (about 15 minutes on 4 threads; a case by name, e.g. lesion5):
#   julia -t auto --project=test bench/design/auto/measure.jl [CASE ...]
#
# Runs with EQUIP at 0e5108e: it uses options removed since (docs/decisions.md, 2026-12-26).
# =================================================================================================

using EQUIP, Random, Printf, Statistics
using EQUIP: BestOf

const GRID = [2.0, 5.0, 12.0, 30.0, 80.0]        # kmf's starts (s⁻¹), as the profile benches'
const SEEDS = (101, 102, 103)                      # the yardstick's noise
const FOUR = [:SIR_WM_I, :SIR_WM_II, :SIR_GM, :SIR_lesion]
const PSR = (PSR = 1, R1f = 0, Sf = 0, M0f = 0, kmf = 0)
const DORTCH = (PSR = 1, R1f = 1, Sf = 0, M0f = 0)

# Scan time (s): each point's TI and TD, and 0.3 s of readout
st(m) = sum(m.TI .+ m.TD .+ 0.3)
const KW = (acquisition = (TI = (0.01, 10.0), TD = (0.01, 10.0)), scantime = st,
            constraints = m -> m.TI .+ m.TD .- 0.5)

# The search's first protocol: n points, TIs spread over 0.02–2 s
template(n) = QMTSIR(TI = collect(range(0.02, 2.0, n)), TD = fill(1.0, n), magnitude = false)

# The cases: tissues, points, SNR, weights, whether kmf is estimated, the published scheme
const CASES = [
    (name = :lesion5, tissues = [:SIR_lesion], n = 5, snr = 100, w = PSR, free = true,
     published = SIR_5POINT),
    (name = :lesion6, tissues = [:SIR_lesion], n = 6, snr = 100, w = PSR, free = true,
     published = nothing),
    (name = :lesion8, tissues = [:SIR_lesion], n = 8, snr = 100, w = PSR, free = true,
     published = nothing),
    (name = :wm5, tissues = [:SIR_WM_I], n = 5, snr = 100, w = PSR, free = true,
     published = SIR_5POINT),
    (name = :four5, tissues = FOUR, n = 5, snr = 100, w = PSR, free = true,
     published = SIR_5POINT),
    (name = :four4fixed, tissues = FOUR, n = 4, snr = 200, w = DORTCH, free = false,
     published = SIR_4POINT)]

# The design for a case, with kmf as a user writes it (`plain`) or started from the grid
function designfor(c, kmf; profile = nothing)
    ss = scenarios(QMTSIR, c.tissues; starts = :model, kmf)
    return ProtocolDesign(template(c.n), ss; KW..., snr = c.snr, weights = c.w, profile)
end

# Monte Carlo's choice among candidate protocols: each scored on the same noise, the best kept
function choose(d, pool; rng)
    shared = rand(rng, UInt64)
    t = @elapsed values = map(p -> montecarlo(d, p; noise = :gaussian,
                                              rng = Xoshiro(shared)).value, pool)
    values = map(v -> isnan(v) ? Inf : v, values)
    return argmin(values), values, t
end

# One protocol on the yardstick: its score by fits under design d, on each seed
yardstick(d, p) = [montecarlo(d, p; noise = :gaussian, rng = Xoshiro(s)) for s in SEEDS]

# A row of the table: the method, its search time, scan time, its scores and PSR's error
function report(name, t, p, today, grid)
    sc(rs) = map(r -> r.value, rs)
    a, b = sc(today), grid === nothing ? [NaN] : sc(grid)
    rs = grid === nothing ? today : grid
    psr = maximum(q -> q.relrmse.PSR, rs[1].results)           # the worst tissue's, seed 1
    v = rs[1].results[argmax(map(q -> q.relrmse.PSR, rs[1].results))].verdict.PSR
    g = grid === nothing ? "  —" : @sprintf("%6.2f [%5.2f–%5.2f]", mean(b), minimum(b),
                                                maximum(b))
    @printf("  %-12s %4.0f s  T %5.1f s  today %6.2f [%5.2f–%5.2f]  grid %s  PSR %5.1f%% %s\n",
            name, t, st(p), mean(a), minimum(a), maximum(a), g, 100 * psr, v)
    println("      TI ", round.(p.TI; digits = 3), " TD ", round.(p.TD; digits = 3))
    flush(stdout)
end

# Every method on one case, then every protocol kept on the yardstick
function measure(c)
    println("== ", c.name, ": ", join(c.tissues, ", "), "; ", c.n, " points, SNR ", c.snr,
            c.free ? ", kmf free" : ", kmf 12.5 fixed"); flush(stdout)
    plain = c.free ? Free() : 12.5
    grid = Free(start = BestOf(GRID))
    dp = designfor(c, plain)                                  # today's fit, no profile
    dpP = designfor(c, plain; profile = 0.5)
    dg = c.free ? designfor(c, grid) : nothing
    dgP = c.free ? designfor(c, grid; profile = 0.5) : nothing
    rows = []
    t0 = @elapsed r0 = design(dp; starts = 8, rng = Xoshiro(11))
    push!(rows, ("crlb only", t0, r0.protocol))
    dh = c.free ? dgP : dpP                                   # the guide's recipe
    th = @elapsed begin
        rh = design(dh; starts = 4, rng = Xoshiro(5))
        ch = montecarlo(rh; noise = :gaussian, rng = Xoshiro(1))
    end
    push!(rows, ("hand recipe", th, ch.protocol))
    for (label, dP, dmc) in (c.free ? (("auto, plain", dpP, dp), ("auto, grid", dgP, dg)) :
                             (("auto", dpP, dp),))
        tP = @elapsed rP = design(dP; starts = 8, rng = Xoshiro(12))
        pool = [rP.startprotocols; r0.startprotocols]
        k, values, tm = choose(dmc, pool; rng = Xoshiro(7))
        from = k <= length(rP.startprotocols) ? "profile" : "no profile"
        @printf("  %s: profile search %.0f s, Monte Carlo %.0f s over %d; winner from the %s \
                search; scores %s\n", label, tP, tm, length(pool), from,
                join(map(v -> @sprintf("%.2f", v), values), " "))
        push!(rows, (label, tP + t0 + tm, pool[k]))
    end
    c.published === nothing ||
        push!(rows, ("published", 0.0, QMTSIR(; c.published..., magnitude = false)))
    for (name, t, p) in rows
        report(name, t, p, yardstick(dp, p), c.free ? yardstick(dg, p) : nothing)
    end
end

const PICK = isempty(ARGS) ? map(c -> c.name, CASES) : Symbol.(ARGS)
for c in CASES
    c.name in PICK && measure(c)
end
