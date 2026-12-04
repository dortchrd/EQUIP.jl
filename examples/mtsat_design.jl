# =================================================================================================
# examples/mtsat_design.jl: an MTsat protocol chosen by its CNR efficiency, against the MPM protocol
#
#     julia -t auto --project=. examples/mtsat_design.jl        (about a minute)
#
# MTsat is calculated from three FLASH images (`mtsat`), not fitted, so a protocol is judged by
# what MTsat shows: the contrast between two tissues against MTsat's spread, per √(scan time).
# The spread has two parts: the images' noise, and what B1 leaves in the corrected MTsat. Each
# candidate's MT pulse gets its own C for the B1 correction, from the qMT model
# (`mtsatcalibration`), as a protocol other than MPM must (C = 0.4 is the MPM pulse's), and
# MTsat corrected with it still moves a little with B1: that slope times B1's spread across the
# head (±10% at 3T) is added to the noise in quadrature, so the search prefers protocols whose
# corrected MTsat stays put.
#
# The images, as in the MPM protocol (Weiskopf et al., Front Neurosci 2013): PD-weighted,
# T1-weighted, and MT-weighted with the PD-weighted image's flip angle and TR; the MT pulse a
# 4-ms Gaussian, 0.5 ms before the excitation. Searched: the MT pulse's offset and flip angle,
# the two TRs and the two flip angles (the T1-weighted one up to 30°, where the small-angle
# closed forms hold). Constraint: no more MT-pulse power per TR than the MPM protocol's (its
# B1e²·tm/TR), so the comparison is at the same SAR from the MT pulse (the excitations' left
# out); TR from 10 ms, room for a readout.
#
# A recipe on three pieces, as examples/mtr_design.jl: the protocol from the values searched (the
# model's keyword constructor), MTsat from its images (`mtsat`, then `b1correctedmtsat`), and its
# errors from the images' noise (`propagate`); `design(f, lower, upper)` searches. The search runs on QMTYarnykh (fast);
# the protocols found are then checked with QMTMAMT, the two-pool Bloch equations, since below
# about 2 kHz Yarnykh's model departs from them (docs/design.md item 6).
#
# The tissues' values are illustrative, not measured: white matter (PSR 0.15) against a lesion
# with less macromolecule and longer relaxation (PSR 0.08), as in examples/mtr_design.jl. snr =
# 800 on M0f.
#
# Found (2026-12-04; 8 starts, 7 of them at the best, 8.5 s), CNR per √s on QMTYarnykh, then on
# QMTMAMT:
#   MPM:   2 kHz, 220°; PDw/MTw 6°, TR 23.7 ms; T1w 20°, TR 18.7 ms; C 0.38    25.0 (23.7)
#   found: 1 kHz, 185°; PDw/MTw 8.5°, TR 17 ms; T1w 17°, TR 10 ms; C 0.39    31.3 (29.2), +25% (+23%)
# at the offset's and TR's lower bounds and the MPM protocol's MT power. With offsets from 2 kHz
# (the MPM's; 1 kHz is more sensitive to B0, which this objective leaves out): 2 kHz, 195°;
# PDw/MTw 8.5°, TR 19 ms; T1w 16°, TR 10 ms; C 0.37: 28.9 (27.1), +16% (+14%). The gain is mostly
# the shorter TRs and the larger PDw/MTw flip angle at the same MT power; QMTMAMT, the two-pool
# Bloch equations, keeps it. Each candidate's C comes out 0.37-0.41: near MPM's 0.4 for these
# Gaussian pulses, though not equal to it.
# =================================================================================================
using EQUIP, Random, Printf
wm = (PSR = 0.15, kmf = 20.0, T2f = 0.040, T2m = 12e-6, M0f = 1.0, R1f = 1.2, R1m = 1.0, R1obs = 1.1, B1 = 1.0, B0 = 0.0)
lesion = merge(wm, (PSR = 0.08, T2f = 0.070, R1f = 0.9, R1obs = 0.85))
snr = 800
tm, ts = 4e-3, 0.5e-3
σB1 = 0.10                                         # B1's spread across the head, relative

# The values searched, x = (MT offset, MT flip angle, TR of PDw and MTw, TR of T1w, FA of PDw and
# MTw, FA of T1w); the images in the order PDw, T1w, MTw, the MT pulse in the third alone
protocol(x; M = QMTYarnykh) = M(; offset = [0.0, 0.0, x[1]], mtpulse = gaussianpulse(1, tm), mtflip = [0.0, 0.0, x[2]],
                               ts, TR = [x[3], x[4], x[3]], FA = [x[5], x[6], x[5]])
acquisition(p) = (FA = (MT = p.FA[3], PD = p.FA[1], T1 = p.FA[2]), TR = (MT = p.TR[3], PD = p.TR[1], T1 = p.TR[2]))
mtsatof(p) = y -> mtsat(y[3], y[1], y[2]; acquisition(p)...).MTsat

# The corrected MTsat's slope against B1, the B1 map exact: the images at B1 = 0.9 and 1.1, each
# corrected with its own B1 and the protocol's C
function b1slope(p, θ, C)
    function corrected(b)
        y = signal(p, merge(θ, (B1 = b,)))
        return b1correctedmtsat(mtsat(y[3], y[1], y[2]; acquisition(p)...).MTsat, b; C)
    end
    return (corrected(1.1) - corrected(0.9)) / 0.2
end

# MTsat's CNR per √s: the scan time ∝ the three TRs' sum (the same readout each)
function cnrefficiency(x; M = QMTYarnykh)
    p = protocol(x; M)
    C = mtsatcalibration(p, wm)                    # the protocol's own C (one, white matter's)
    a, b = propagate(p, wm, mtsatof(p); snr), propagate(p, lesion, mtsatof(p); snr)
    sa, sb = hypot(a.sd, b1slope(p, wm, C) * σB1), hypot(b.sd, b1slope(p, lesion, C) * σB1)
    return (cnr = abs(a.truth - b.truth) / hypot(sa, sb) / sqrt(sum(p.TR)), C = C, wm = a, lesion = b, sa = sa, sb = sb)
end

# The MPM protocol: 2 kHz, 220°, PDw and MTw 6° at TR 23.7 ms, T1w 20° at 18.7 ms
mpm = [2e3, 220.0, 0.0237, 0.0187, 6.0, 20.0]
b1eperdegree = protocol(mpm).B1e[3] / 220          # the Gaussian's power-equivalent amplitude, per degree
power(x) = (b1eperdegree * x[2])^2 * tm / x[3]     # B1e²·tm/TR (µT²)
sar(x) = power(mpm) - power(x)                     # ≥ 0: no more than the MPM protocol's

r = design(x -> -cnrefficiency(x).cnr, [1e3, 50.0, 0.010, 0.010, 2.0, 10.0], [10e3, 1000.0, 0.050, 0.050, 12.0, 30.0];
           start = mpm, constraints = x -> [sar(x)], round = [50, 5, 0.0005, 0.0005, 0.5, 0.5], rng = MersenneTwister(1))
show(stdout, MIME("text/plain"), r); println()

for (name, x) in (("MPM", mpm), ("found", r.rounded))
    for M in (QMTYarnykh, QMTMAMT)
        e = cnrefficiency(x; M)
        @printf("%-6s %-10s offset %5.0f Hz, MT %4.0f°, PDw/MTw %4.1f° TR %4.1f ms, T1w %4.1f° TR %4.1f ms: C %.2f; MTsat WM %.4f ± %.4f, lesion %.4f ± %.4f; CNR per √s %.2f\n",
                name, nameof(M), x[1], x[2], x[5], 1e3 * x[3], x[6], 1e3 * x[4], e.C, e.wm.truth, e.sa, e.lesion.truth, e.sb, e.cnr)
    end
end
