# =================================================================================================
# design's default (src/design/fitscheck.jl): crlb's protocol checked by fits on the tissues given
# and on random ones between them, and polished by fits where the check fails. Is 25% the right
# cutoff, what does the polish gain, and is the worst tissue safe?
#
#   julia -t auto --project=test bench/design/auto/default.jl SEED CASE...     ("all": every case)
#
# For each case: crlb's search over the ranges' corners and center (4 starts), or over the tissues
# given; the check; then the polish whether or not the check passed; and the protocol `design`
# would return beside crlb's own and the one chosen by the mean of the random tissues (the rule
# until 2026-12-26), all three by the worst tissue: the largest value among those given and 500 new
# random ones.
#
# 2026-12-26 (three runs at once, one thread each), seeds 1 and 2: the fits' score over crlb's, the
# check, and the worst tissue's score (relative MSE x T) of crlb's protocol, the one returned and
# the one the mean would return; s: seed 1's search + polish (compiled, the check takes 0.03-0.9 s,
# the final choice up to 2 s)
#
#   case             fits/crlb   check        crlb's          returned        by the mean     s
#   sir4             1.03  1.05  holds holds 0.432   0.451   0.432   0.451   0.432   0.451   23+14
#   sir5_kmf         8.01  9.21  fails fails 36.5    36.4    13.4    15.3    13.4    24.5    7+23
#   lesion5_kmf      65.7  71.7  fails fails 268     276     11      10.3    12.8    10.3    11+48
#   t1_4             322   330   fails fails 6.14    8.61    0.0027  0.00187 0.0255  0.00187 2+6
#   t1_6             423   393   fails fails 13      12.7    0.00167 0.00186 0.00167 0.00186 3+9
#   t2two            78.4  59    fails fails 600     587     291     184     303     184     3+31
#   sir5_kmf_snr300  6.77  6.1   fails fails 3.17    3.35    0.89    0.911   3.17    3.35    8+28
#   sir8_kmf_snr1000 1.52  1.32  fails fails 0.0549  0.0579  0.0393  0.0421  0.0549  0.0579  55+55
#   sir8_snr50       1.01  1.02  holds holds 4.06    4.12    4.06    4.12    4.06    4.12    226+51
#   t1signed         1.09  1     holds holds 0.00152 0.00164 0.00152 0.00164 0.00152 0.00164 1+5
#   t1signed_snr20   1.12  1.08  holds holds 0.147   0.176   0.147   0.176   0.147   0.176   1+5
#   t2               1     1.04  holds holds 0.000819 0.00071 0.000819 0.00071 0.000819 0.00071 1+2
#   t2_snr20         1.06  1.1   holds holds 0.0165  0.0202  0.0165  0.0202  0.0165  0.0202  0+2
#   t2_rician10      2.68  2.81  fails fails 0.145   0.185   0.145   0.185   0.132   0.185   0+2
#   flips            1.07  1.07  holds holds 0.16    0.154   0.16    0.154   0.16    0.154   2+2
#   flips_snr25      0.926 0.931 holds holds 2.38    1.93    2.38    1.93    2.38    1.93    0+2
#   kurtosis         1.14  1.06  holds holds 0.0355  0.0341  0.0355  0.0341  0.0355  0.0341  1+2
#   kurtosis_snr20   1.06  1.18  holds holds 0.448   0.482   0.448   0.482   0.448   0.482   0+1
#   ivim             288   330   fails fails 89.7    92.1    23.6    32.4    23.6    32.4    5+12
#   ivim_snr30       31.6  35.3  fails fails 106     106     67.7    64.7    72.6    62.5    3+36
#   both5_kmf_snr800 46.1  70.4  fails fails 9.07    9.43    0.44    0.48    9.07    9.43    5+33
#   both5_kmf_snr400 80.1  107   fails fails 72.6    69.9    2.26    2.43    2.26    2.43    7+35
#   ivim_snr1000     9.68  11.5  fails fails 0.0227  0.0284  0.00367 0.00357 0.0227  0.0284  6+9
#   t2two_snr3000    4.14  2.96  fails fails 0.693   0.725   0.486   0.544   0.693   0.725   5+16
#   four4            1.01  1.01  holds holds 0.25    0.237   0.25    0.237   0.25    0.237   6+11
#   four5_kmf        34.2  35.8  fails fails 26.6    27.6    3.03    1.49    3.07    1.49    1+18
#   four5_kmf_snr300 101   99.2  fails fails 8.61    8.44    0.242   0.17    0.208   0.201   1+20
#
# Where the check holds, polishing anyway gained at most 7% in the worst tissue (flips). By the
# mean, crlb's own protocol was returned in five designs where the polish makes the worst tissue 1.3-21
# times better (sir5_kmf_snr300, sir8_kmf_snr1000, both5_kmf_snr800, ivim_snr1000, t2two_snr3000).
# Where the check fails and the polish gains nothing, the noise floor is in the way (t2_rician10).
# =================================================================================================
using EQUIP, Random, Printf, Statistics

# --- The cases -----------------------------------------------------------------------------------

# The scan time of n points, 0.3 s of readout each (s)
sirtime(m) = sum(m.TI .+ m.TD .+ 0.3)
const PSRONLY = (PSR = 1, R1f = 0, Sf = 0, M0f = 0)
const BRAIN = (PSR = [0.05, 0.2], R1f = [0.5, 1.5], kmf = [5.0, 20.0], Sf = [-1.0, -0.85])
const LESION = (PSR = [0.03, 0.08], R1f = [0.4, 0.7], kmf = [10.0, 30.0], Sf = [-1.0, -0.85])
const BOTH = (PSR = [0.03, 0.2], R1f = [0.4, 1.5], kmf = [5.0, 30.0], Sf = [-1.0, -0.85])
const FOUR = (:SIR_WM_I, :SIR_WM_II, :SIR_GM, :SIR_lesion)

# SIR qMT, n points, over the ranges or the named tissues; kmf fixed at a value or Free()
function sir(tissues, n, snr, kmf, weights = PSRONLY)
    m = QMTSIR(TI = collect(range(0.02, 2.0, n)), TD = fill(1.0, n), magnitude = false)
    ss = tissues isa Tuple ? scenarios(QMTSIR, tissues; kmf) :
         scenarios(QMTSIR, nominal(QMTSIR); vary = tissues, midpoint = true, kmf)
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
    "ivim_snr30" => () -> ivim(30),
    # brain and lesion in one range; high SNR; tissues given one by one
    "both5_kmf_snr800" => () -> sir(BOTH, 5, 800, Free()),
    "both5_kmf_snr400" => () -> sir(BOTH, 5, 400, Free()),
    "ivim_snr1000" => () -> ivim(1000),
    "t2two_snr3000" => () -> t2two(3000),
    "four4" => () -> sir(FOUR, 4, 200, 12.5, (PSR = 1, R1f = 1, Sf = 1, M0f = 1)),
    "four5_kmf" => () -> sir(FOUR, 5, 100, Free()),
    "four5_kmf_snr300" => () -> sir(FOUR, 5, 300, Free())]

# --- One case ------------------------------------------------------------------------------------

# The worst tissue's score of protocol p, on tissues and noise that chose nothing: the tissues given
# and 500 random ones. The worst is found on one half of the noise and scored on the other, since
# the largest of many noisy values is mostly the noise's
function worst(d, p, seed)
    rng = Xoshiro(seed)
    sets = isempty(d.ranges) ? [d] : [d; [EQUIP._randomtissues(d, rng) for _ in 1:5]]
    half() = reduce(vcat, [montecarlo(t, p; n = t === d ? 2000 : 200, rng).values for t in sets])
    a, b = half(), half()
    return (b[argmax(a)] + a[argmax(b)]) / 2 * d.scantime(p)
end

# The mean over the random tissues, or over those given without ranges, by fits and by crlb
function average(d, between, p, seed)
    t = between === nothing ? d : between
    v = montecarlo(t, p; n = 100, rng = Xoshiro(seed)).values
    t(p)                                        # fills `values` with crlb's
    return mean(v), mean(t.values)
end

# The check, the polish and the choice for one design, printed on one line
function run(name, d, seed)
    round = EQUIP._defaultround(d)
    tsearch = @elapsed r = design(d; crlbonly = true, starts = 4, rng = Xoshiro(seed))
    pick = isfinite(r.rounded_value) ? r.rounded : r.protocol
    between = EQUIP._randomtissues(d, Xoshiro(seed + 10))
    tcheck = @elapsed check = EQUIP._scorebyfits(d, between, pick, UInt64(seed))
    byfits, bycrlb = average(d, between, pick, seed)
    meanholds = byfits <= EQUIP._HOLDSWITHIN * bycrlb
    tpolish = @elapsed xs = EQUIP._polishbyfits(d, r, round, Xoshiro(seed + 20))

    # the choice, and the one by the mean
    new = EQUIP._randomtissues(d, Xoshiro(seed + 30))
    protocols = [[pick]; [EQUIP._sortedprotocol(d, EQUIP._onstep(d, x, round)) for x in xs]]
    tchoice = @elapsed best = EQUIP._best([EQUIP._scorebyfits(d, new, p, UInt64(seed + 40))
                                           for p in protocols])
    means = [average(d, new, p, seed + 40) for p in protocols]
    meanbest = argmin(i -> i > 1 && EQUIP._toogood(means[i]...) ? Inf : means[i][1],
                      eachindex(means))

    scores = [worst(d, p, seed + 50) for p in protocols]
    returned = scores[EQUIP._holds(check) ? 1 : best]
    @printf("%-17s %d  %-7.3g %-5s  %-9.3g %-9.3g %-9.3g %-9.3g ", name, seed, check.ratio,
            EQUIP._holds(check) ? "holds" : "fails", scores[1], returned,
            scores[meanholds ? 1 : meanbest], scores[best])
    @printf("%4.0f + %.1f + %.0f + %.0f s\n", tsearch, tcheck, tpolish, tchoice)
    flush(stdout)
end

seed = parse(Int, ARGS[1])
for (name, make) in CASES
    ("all" in ARGS || name in ARGS) && run(name, make(), seed)
end
