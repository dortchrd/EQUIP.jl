# =================================================================================================
# mamtsegments with its merge rule swapped in this process only (EQUIP's files untouched):
#   area   EQUIP's: each new segment the area of the samples it covers; B1e rescaled to keep each
#          image's flip angle
#   energy each new segment the root mean square of its samples (sign: the area's); B1e kept,
#          so the pulse's energy is kept, segment by segment
#   mid    each new segment the samples' value at its centre (linear between sample centres);
#          B1e rescaled to keep the flip angle, as EQUIP's
#
#   julia -t 4 --project=test bench/magnetizationtransfer/magnus/merge.jl area   (or energy, mid;
#   about 10 s each)
#
# Measured 2026-12-14 on e3fa780: the 25-ms Gaussian (5-µs raster, 1-16 kHz) in 71 segments by
# all three rules; the 12-ms Gaussian (25-µs raster, 0.5-8 kHz) in 59 by area and mid, 105 by
# energy (at 500 Hz the area matters). The spectral copies set the count, not the merge rule.
# =================================================================================================

using EQUIP, Printf
using EQUIP: RFPulse, mamtsegments
const E = EQUIP
rule = Symbol(ARGS[1])

if rule === :energy
    @eval E function _resegmented(p::RFPulse, K)
        K0 = length(p.flip)
        K == K0 && return p
        a = p.flip .* cosd.(p.phase)
        area, sq = zeros(K), zeros(K)
        for k in 1:K
            lo, hi = (k - 1) * K0 / K, k * K0 / K
            for i in floor(Int, lo)+1:min(K0, ceil(Int, hi))
                o = min(hi, i) - max(lo, i - 1)
                area[k] += a[i] * o
                sq[k] += a[i]^2 * o
            end
        end
        b = sign.(area) .* sqrt.((K0 / K) .* sq)
        if _symmetricpulse(p)
            for k in 1:K÷2
                b[K+1-k] = b[k]
            end
        end
        return RFPulse(abs.(b), [x < 0 ? 180.0 : 0.0 for x in b], sum(p.duration))
    end
    @eval E _withmtpulse(m::QMTMAMT, p::RFPulse) =
        QMTMAMT(m.offset, m.B1e, m.tm, m.ts, m.TR, m.FA, p, m.lineshape, m.excitation, m.graham,
                m.rf, m.tol)
elseif rule === :mid
    @eval E function _resegmented(p::RFPulse, K)
        K0 = length(p.flip)
        K == K0 && return p
        a = p.flip .* cosd.(p.phase)
        function at(c)                       # c in old-segment units; sample i centred at i − ½
            x = clamp(c + 0.5, 1.0, Float64(K0))
            i = min(floor(Int, x), K0 - 1)
            return a[i] + (x - i) * (a[i+1] - a[i])
        end
        b = [at((k - 0.5) * K0 / K) * K0 / K for k in 1:K]
        if _symmetricpulse(p)
            for k in 1:K÷2
                b[K+1-k] = b[k]
            end
        end
        return RFPulse(abs.(b), [x < 0 ? 180.0 : 0.0 for x in b], sum(p.duration))
    end
end

# the mamtsegments docstring's protocol, and a 12-ms Gaussian at the stock 25-µs raster
protocols = (
    ("25-ms Gaussian, 5-µs raster, 1-16 kHz",
     QMTMAMT(; offset = [1e3, 2e3, 4e3, 8e3, 16e3, 0.0], mtflip = [fill(500, 5); 0],
             mtpulse = gaussianpulse(500, 25e-3; raster = 5e-6), ts = 0.003, TR = 0.050,
             FA = 10)),
    ("12-ms Gaussian, 25-µs raster, 0.5-8 kHz",
     QMTMAMT(; offset = [500.0, 1e3, 2e3, 4e3, 8e3, 0.0], mtflip = [fill(700, 5); 0],
             mtpulse = gaussianpulse(700, 12e-3), ts = 0.003, TR = 0.040, FA = 8)),
)
for (name, fine) in protocols
    t = @elapsed m = mamtsegments(fine)
    @printf("%-7s %-42s %4d segments (%.1f s)\n", rule, name, length(m.mtpulse.flip), t)
end
