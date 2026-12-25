# =================================================================================================
# The owner's question (2026-12-25): score a protocol by a Gaussian fitted to the histogram of its
# fits, to make the score less noisy? In the lesion (5 points, kmf free, kmf from the grid), for
# crlb's pick, auto's and the search by fits' winner: PSR's relative MSE × T at 1000 fits on five
# seeds, as the objective scores it and from a Gaussian fitted to the histogram's core (its centre
# the median, its SD 1.4826 × the median absolute deviation), beside the score at 10,000 fits.
#
# 2026-12-25 (4 threads, a minute): mean ± the spread between seeds (relative SD)
#
#                  as now          Gaussian         10,000 fits   far fits
#   crlb's pick    135 ± 5.8%      26.4 ± 32.5%     134           11.5%
#   auto           3.85 ± 7.6%     1.57 ± 10.1%     3.44           2.4%
#   fits only      1.40 ± 5.2%     1.17 ± 7.0%      1.37           0.5%
#
# The Gaussian is noisier, not less (the histogram a peak and a scattered tail, its centre and
# width moving between seeds), and it leaves out the far fits, which are the errors users see:
# crlb's pick 5× better than it is, auto's 2×, their difference from the winner shrunk from 2.5×
# to 1.3×. Not adopted.
#
# Run from the repository folder (4 threads):
#   julia -t auto --project=test bench/design/auto/gaussianscore.jl
# =================================================================================================

empty!(ARGS)                                    # so fitsonly.jl runs no search of its own
include(joinpath(@__DIR__, "fitsonly.jl"))

c = CASES[:lesion5]
dg = designfor(c, Free(start = BestOf(GRID)))
crlbpick = design(dg; starts = 4, rng = Xoshiro(1)).protocol
rows = [("crlb's pick", crlbpick), ("auto", c.auto),
        ("fits only", sir([0.027, 0.01, 1.481, 0.151, 0.546], [0.833, 6.135, 0.01, 4.153, 3.239]))]
const TRUTH = 0.05                                    # the lesion's PSR
# A Gaussian's SD from the histogram's core: the median absolute deviation, scaled
mad(v) = 1.4826 * median(abs.(v .- median(v)))
# PSR's relative MSE × T from the fits v, and from the Gaussian fitted to their core
asnow(v, T) = mean((v .- TRUTH) .^ 2) / TRUTH^2 * T
gaussian(v, T) = ((median(v) - TRUTH)^2 + mad(v)^2) / TRUTH^2 * T
# mean ± relative SD
spread(x) = @sprintf("%.3g ± %.1f%%", mean(x), 100 * std(x) / mean(x))

for (name, p) in rows
    T = st(p)
    fits = [montecarlo(dg, p; noise = :gaussian, n = 1000, rng = Xoshiro(s)).results[1]
            for s in 1:5]
    v = [q.result.params.PSR for q in fits]
    big = montecarlo(dg, p; noise = :gaussian, rng = Xoshiro(101)).results[1].result.params.PSR
    @printf("%-12s as now %-15s Gaussian %-15s 10,000 fits %-7.3g far %.1f%%\n", name,
            spread(asnow.(v, T)), spread(gaussian.(v, T)), asnow(big, T),
            100 * mean(q.far.PSR for q in fits))
end
