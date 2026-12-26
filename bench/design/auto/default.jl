# =================================================================================================
# design's default (src/design/fitscheck.jl): crlb's protocol checked by fits on random tissues,
# and polished by fits where the check fails. Is 25% the right cutoff, and what does the polish
# gain?
#
#   julia -t auto --project=test bench/design/auto/default.jl SEED CASE...     ("all": every case)
#
# For each case: crlb's search over the ranges' corners and center (4 starts); the check, its
# score by fits over crlb's on 100 random tissues; then the polish whether or not the check
# passed, and crlb's protocol and the polished one scored on the same 100 new tissues. The cutoff
# is right if the polish gains little where the check passes, and much where it fails.
#
# The first six cases chose the method (docs/decisions.md, 2026-12-26); the others only test it.
#
# 2026-12-26 (two runs at once, one thread each), seeds 1 and 2; s: the search + the polish (the
# check itself takes 0.02-0.6 s)
#
#   case             fits/crlb   check        crlb's score      polished          gain        s
#   sir4             1.01  1     holds holds  0.106    0.0971   0.101    0.0968   x1.05 x1    23+14
#   sir5_kmf         2.99  2.52  fails fails  2.13     1.67     1.17     1.21     x1.81 x1.37 7+22
#   lesion5_kmf      24.7  26.2  fails fails  32.4     29.4     2.48     2.22     x13.1 x13.3 5+43
#   t1_4             316   333   fails fails  0.408    0.28     0.00128  0.00133  x319  x211  2+5
#   t1_6             422   396   fails fails  0.528    0.512    0.0013   0.00122  x407  x419  3+8
#   t2two            72.4  64.5  fails fails  39.2     55.2     11.6     20.7     x3.36 x2.66 3+27
#   sir5_kmf_snr300  1.32  1.08  fails holds  0.0903   0.0777   0.0903   0.0777   x1    x1    5+19
#   sir8_kmf_snr1000 0.995 1.03  holds holds  0.00728  0.00675  0.00576  0.0048   x1.27 x1.41 44+55
#   sir8_snr50       1.03  1.04  holds holds  0.957    0.947    0.957    0.893    x1    x1.06 180+40
#   t1signed         1     0.999 holds holds  0.00102  0.00101  0.00101  0.000992 x1.01 x1.02 1+4
#   t1signed_snr20   1.03  1.03  holds holds  0.106    0.104    0.105    0.104    x1.01 x1    1+4
#   t2               0.994 1.03  holds holds  0.000653 0.000653 0.000653 0.00062  x1    x1.05 1+1
#   t2_snr20         1.06  1.09  holds holds  0.0175   0.0176   0.0175   0.0167   x1    x1.05 0+1
#   t2_rician10      2.04  2.25  fails fails  0.133    0.141    0.132    0.141    x1.01 x1    0+1
#   flips            1.08  1.06  holds holds  0.144    0.141    0.136    0.135    x1.06 x1.05 1+2
#   flips_snr25      0.636 0.635 holds holds  1.29     1.36     1.21     1.32     x1.06 x1.03 0+1
#   kurtosis         1.07  1.04  holds holds  0.00468  0.00576  0.00468  0.00576  x1    x1    1+2
#   kurtosis_snr20   1.1   1.16  holds holds  0.132    0.149    0.132    0.149    x1    x1    0+2
#   ivim             49.5  48.2  fails fails  3.09     2.18     0.14     0.293    x22.1 x7.43 3+11
#   ivim_snr30       30.7  29.8  fails fails  17.5     17.9     11.6     10.7     x1.51 x1.67 3+31
# =================================================================================================
using EQUIP, Random, Printf, Statistics

# --- The cases -----------------------------------------------------------------------------------

sirtime(m) = sum(m.TI .+ m.TD .+ 0.3)
const PSRONLY = (PSR = 1, R1f = 0, Sf = 0, M0f = 0)
const BRAIN = (PSR = [0.05, 0.2], R1f = [0.5, 1.5], kmf = [5.0, 20.0], Sf = [-1.0, -0.85])
const LESION = (PSR = [0.03, 0.08], R1f = [0.4, 0.7], kmf = [10.0, 30.0], Sf = [-1.0, -0.85])

# SIR qMT, n points, over the ranges `vary`; kmf fixed at a value or Free()
function sir(vary, n, snr, kmf, weights = PSRONLY)
    m = QMTSIR(TI = collect(range(0.02, 2.0, n)), TD = fill(1.0, n), magnitude = false)
    ss = scenarios(QMTSIR, nominal(QMTSIR); vary, midpoint = true, kmf)
    kmf isa Free && (weights = merge(weights, (kmf = 0,)))
    return ProtocolDesign(m, ss; snr, weights, scantime = sirtime,
                          constraints = m -> m.TI .+ m.TD .- 0.5,
                          acquisition = (TI = (0.01, 10.0), TD = (0.01, 10.0)))
end

# T1 by inversion recovery with a TD per point, n points, magnitude images or signed
function t1(n, snr; magnitude = true)
    m = T1IRTD(; TI = collect(range(0.05, 2.0, n)), TD = fill(1.0, n), magnitude)
    ss = scenarios(T1IRTD, nominal(T1IRTD; T1 = 1.0); midpoint = true,
                   vary = (T1 = [0.6, 2.0], Sf = [-1.0, -0.8]))
    return ProtocolDesign(m, ss; snr, scantime = sirtime, weights = (M0 = 0, Sf = 0, T1 = 1),
                          acquisition = (TI = (0.01, 5.0), TD = (0.01, 5.0)))
end

# A model whose images all take the same time: truth θ, its ranges, the field to optimize
simple(m, θ, vary, snr, acquisition, weights; kw...) =
    ProtocolDesign(m, scenarios(typeof(m).name.wrapper, θ; vary, midpoint = true); snr,
                   acquisition, scantime = m -> 1.0, weights, kw...)
t2two(snr) = simple(T2BiexpDecay(TE = collect(range(0.01, 0.2, 8))),
                 (S0 = 1.0, fshort = 0.2, T2short = 0.02, T2long = 0.08),
                 (fshort = [0.05, 0.25], T2short = [0.015, 0.03], T2long = [0.06, 0.1]), snr,
                 (TE = (0.005, 0.3),), (S0 = 1, fshort = 1, T2short = 1, T2long = 1))
t2(snr; kw...) = simple(T2Decay(TE = [0.01, 0.03, 0.06, 0.1]), (S0 = 1.0, T2 = 0.08),
                     (T2 = [0.03, 0.15],), snr, (TE = (0.005, 0.3),), (S0 = 0, T2 = 1); kw...)
flips(snr) = simple(T1MFA(FA = [3.0, 10.0, 20.0], TR = 0.02), nominal(T1MFA; T1 = 1.0),
                 (T1 = [0.5, 3.0],), snr, (FA = (1.0, 60.0),), (M0 = 0, T1 = 1))
kurtosis(snr) = simple(ADCKurtosis(b = [0.0, 500.0, 1000.0, 2000.0, 2500.0]),
                    (S0 = 1.0, ADC = 1e-3, K = 0.8), (ADC = [0.7e-3, 1.2e-3], K = [0.5, 1.2]),
                    snr, (b = (0.0, 3000.0),), (S0 = 0, ADC = 1, K = 1))
ivim(snr) = simple(IVIM(b = [0.0, 20.0, 50.0, 100.0, 200.0, 400.0, 600.0, 800.0]),
                (S0 = 1.0, f = 0.1, Dstar = 0.02, D = 1e-3),
                (f = [0.05, 0.15], Dstar = [0.01, 0.05], D = [0.7e-3, 1.2e-3]), snr,
                (b = (0.0, 1000.0),), (S0 = 0, f = 1, Dstar = 0, D = 1))

const CASES = [
    "sir4" => () -> sir(BRAIN, 4, 200, 12.5, (PSR = 1, R1f = 1, Sf = 0, M0f = 0)),
    "sir5_kmf" => () -> sir(BRAIN, 5, 100, Free()),
    "lesion5_kmf" => () -> sir(LESION, 5, 100, Free()),
    "t1_4" => () -> t1(4, 200),
    "t1_6" => () -> t1(6, 200),
    "t2two" => () -> t2two(200),
    # not used to choose the method
    "sir5_kmf_snr300" => () -> sir(BRAIN, 5, 300, Free()),
    "sir8_kmf_snr1000" => () -> sir(BRAIN, 8, 1000, Free()),
    "sir8_snr50" => () -> sir(BRAIN, 8, 50, 12.5),
    "t1signed" => () -> t1(4, 200; magnitude = false),
    "t1signed_snr20" => () -> t1(4, 20; magnitude = false),
    "t2" => () -> t2(100),
    "t2_snr20" => () -> t2(20),
    "t2_rician10" => () -> t2(10; noise = :rician),
    "flips" => () -> flips(100),
    "flips_snr25" => () -> flips(25),
    "kurtosis" => () -> kurtosis(100),
    "kurtosis_snr20" => () -> kurtosis(20),
    "ivim" => () -> ivim(100),
    "ivim_snr30" => () -> ivim(30)]

# --- One case ------------------------------------------------------------------------------------

function run(name, d, seed)
    round = EQUIP._defaultround(d)
    tsearch = @elapsed r = design(d; crlbonly = true, starts = 4, rng = Xoshiro(seed))
    pick = isfinite(r.rounded_value) ? r.rounded : r.protocol
    check = EQUIP._overtissues(EQUIP._tissues(d, Xoshiro(seed + 10)), pick, UInt64(seed))
    tpolish = @elapsed xs = EQUIP._polishbyfits(d, r, round, Xoshiro(seed + 20))

    new = EQUIP._tissues(d, Xoshiro(seed + 30))
    protocols = [[pick]; [EQUIP._sortedprotocol(d, EQUIP._onstep(d, x, round)) for x in xs]]
    s = [EQUIP._overtissues(new, p, UInt64(seed + 40)) for p in protocols]
    best = argmin(i -> i > 1 && EQUIP._toogood(s[i].value, s[i].crlb) ? Inf : s[i].value,
                  eachindex(s))
    # what the winner is: crlb's protocol itself, or polished from crlb's or from a random one
    from = best == 1 ? "crlb's" : best <= length(xs) - 3 ? "crlb" : "random"
    @printf("%-17s %d  fits/crlb %-7.3g %-7s crlb's %-9.3g polished %-9.3g ", name, seed,
            check.value / check.crlb, EQUIP._holds(check) ? "holds" : "fails", s[1].value,
            s[best].value)
    @printf("gain x%-6.3g from %-7s %4.0f + %.0f s\n", s[1].value / s[best].value, from, tsearch,
            tpolish)
    flush(stdout)
end

seed = parse(Int, ARGS[1])
for (name, make) in CASES
    ("all" in ARGS || name in ARGS) && run(name, make(), seed)
end
