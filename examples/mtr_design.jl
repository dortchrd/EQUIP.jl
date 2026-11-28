# =================================================================================================
# examples/mtr_design.jl: an MTR protocol chosen by its CNR efficiency
#
#     julia -t auto --project=. examples/mtr_design.jl        (about half a minute)
#
# MTR is calculated from images, not fitted, so the protocol is judged by what MTR shows: the
# contrast between two tissues against MTR's noise, per √(scan time). One MT image and its
# reference (the MT pulse off), pulsed MT with SPGR (QMTYarnykh's model), the MT pulse 12 ms;
# searched: the MT pulse's offset and power, TR and the flip angle (one each, shared by the two
# images, so the reference matches the MT image's readout), under a SAR limit, the MT pulse's
# power over TR at most that of 8 µT for 12 ms every 30 ms (B1e²·tm/TR ≤ 25.6 µT²; the
# excitations' left out), and TR ≥ tm + ts, which the model's constructor would refuse.
#
# A recipe on three pieces: the protocol as a function of the values searched (`protocol(x)`,
# the model's keyword constructor), MTR from its images (`mtr(y[1], y[2])`), and its errors from
# the images' noise (`propagate(p, θ, g)`, the delta method); `design(f, lower, upper)` searches.
#
# The tissues' values are illustrative, not measured: white matter (PSR 0.15) against a lesion
# with less macromolecule and longer relaxation (PSR 0.08). snr = 800 on M0f is about SNR 100 in
# the reference at 10°.
#
# Found (2026-11-27, 8 starts, 3 s, every start within 1% of the best; the same to the last
# digit after the trim of 2026-11-28): with offsets from 2 kHz, 2 kHz, 6.5 µT, TR 20 ms, 13°, at
# the SAR limit: CNR per √s 31.0, against 25.6 for 2 kHz, 6 µT, TR 30 ms, 10° (+21%). The offset
# and TR are at their lower bounds. With offsets from 1 kHz the search goes there instead: 1 kHz,
# 10.9 µT, TR 56 ms, 23.5°, 32.1. But at 1-2 kHz Yarnykh's model is 5-79% above the two-pool
# Bloch equations' signal (QMTMAMT; docs/design.md item 6), so these optima are to be checked
# with QMTMAMT (docs/status.md, next step 3) before they are trusted.
# =================================================================================================

using EQUIP, Random, Printf

wm = (PSR = 0.15, kmf = 20.0, T2f = 0.040, T2m = 12e-6, M0f = 1.0, R1f = 1.2, R1m = 1.0, R1obs = 1.1, B1 = 1.0, B0 = 0.0)
lesion = merge(wm, (PSR = 0.08, T2f = 0.070, R1f = 0.9, R1obs = 0.85))
snr = 800
tm, ts = 0.012, 0.002

# The values searched, x = (offset, B1e, TR, FA): the MT image's offset and power, and one TR
# and flip angle for both images; image 2 is the reference (the MT pulse off)
protocol(x) = QMTYarnykh(offset = [x[1], 0.0], B1e = [x[2], 0.0], tm = tm, ts = ts, TR = x[3], FA = x[4])

# MTR's CNR per √s: the two images' scan time ∝ 2·TR (the same readout each)
function cnrefficiency(x)
    p = protocol(x)
    g(y) = mtr(y[1], y[2])                           # the MT image against the reference
    a, b = propagate(p, wm, g; snr), propagate(p, lesion, g; snr)
    return abs(a.truth - b.truth) / sqrt(a.sd^2 + b.sd^2) / sqrt(2 * x[3])
end
sar(x) = 25.6 - x[2]^2 * tm / x[3]

# A common protocol, for comparison and as a start: 2 kHz, 6 µT, TR 30 ms, 10°
common = [2e3, 6.0, 0.030, 10.0]
r = design(x -> -cnrefficiency(x), [2e3, 1.0, 0.02, 3.0], [20e3, 12.0, 0.1, 30.0];   # a maximum, negated
           start = common, constraints = x -> [sar(x), x[3] - tm - ts], round = [100, 0.1, 0.001, 0.5],
           rng = MersenneTwister(1))

show(stdout, MIME("text/plain"), r); println()
for (name, x) in (("common", common), ("found", r.rounded))
    p = protocol(x)
    a, b = propagate(p, wm, y -> mtr(y[1], y[2]); snr), propagate(p, lesion, y -> mtr(y[1], y[2]); snr)
    @printf("%-7s offset %6.0f Hz, B1e %4.1f µT, TR %4.0f ms, FA %4.1f°: MTR WM %.3f ± %.4f, lesion %.3f ± %.4f; CNR %.1f, per √s %.1f; SAR margin %.1f µT²\n",
            name, x[1], x[2], 1e3 * x[3], x[4], a.truth, a.sd, b.truth, b.sd,
            abs(a.truth - b.truth) / sqrt(a.sd^2 + b.sd^2), cnrefficiency(x), sar(x))
end
