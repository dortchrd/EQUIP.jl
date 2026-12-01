# =================================================================================================
# The design problems of the optimizer benchmark (bench/design/suite.jl), as (name, ProtocolDesign)
#
# Six problems, so no optimizer is judged on one model (the owner, 2026-12-01: "You can't test on a
# single model"): SIR 4- and 8-point (Dortch 2018 Table 2's setting), T1 by inversion recovery with
# a TD per point (Li et al., MRM 2010) at 4 and 6 points, myelin water's biexponential T2 (8
# echoes), pulsed MT by Yarnykh's model (6 images, each its offset and power, under SAR). What
# they test: SIR, a mostly infinite objective (77-91% of random protocols: undetermined) and
# optima on bounds; T1 and T2, smooth and feasible everywhere; MT, a constraint broken by 93.5%
# of random protocols.
# =================================================================================================
using EQUIP
const _SIRT = [:SIR_WM_I, :SIR_WM_II, :SIR_GM, :SIR_lesion]
_sir(m) = ProtocolDesign(m, scenarios(QMTSIR, _SIRT; kmf = 12.5); snr = 200, acquisition = (TI = (0.01, 10.0), TD = (0.01, 10.0)),
                         constraints = m -> m.TI .+ m.TD .- 0.5, scantime = m -> sum(m.TI .+ m.TD .+ 0.3))
# T1 by inversion recovery with a TD per point (Li et al., MRM 2010: TD shortened, its incomplete
# recovery modeled): T1 over 0.6-2 s, T1's error the objective, the FSE readout 0.3 s
_t1(n) = ProtocolDesign(T1IRTD(TI = collect(range(0.05, 2.0, n)), TD = fill(1.0, n)),
                        scenarios(T1IRTD, nominal(T1IRTD; T1 = 1.0); vary = (T1 = [0.6, 1.0, 1.5, 2.0],)); snr = 200,
                        acquisition = (TI = (0.01, 5.0), TD = (0.01, 5.0)), scantime = m -> sum(m.TI .+ m.TD .+ 0.3),
                        weights = (M0 = 0, Sf = 0, T1 = 1))
# myelin water: biexponential T2, 8 echo times, short fraction 0.05-0.25 (one echo train: time fixed)
_t2 = ProtocolDesign(T2BiexpDecay(TE = collect(range(0.01, 0.2, 8))),
                     scenarios(T2BiexpDecay, (S0 = 1.0, fshort = 0.15, T2short = 0.02, T2long = 0.08); vary = (fshort = [0.05, 0.25],));
                     snr = 200, acquisition = (TE = (0.005, 0.3),), scantime = m -> 1.0)
# pulsed MT (Yarnykh's model): 6 MT images, each its offset and power, SAR (B1e²·tm/TR ≤ 25.6 µT²),
# white matter and a lesion (examples/mtr_design.jl), PSR, kmf, T2f, T2m, M0f fitted
const _WM = (PSR = 0.15, kmf = 20.0, T2f = 0.040, T2m = 12e-6, M0f = 1.0, R1m = 1.0, R1obs = 1.1, B1 = 1.0, B0 = 0.0)
const _LES = merge(_WM, (PSR = 0.08, T2f = 0.070, R1obs = 0.85))
_mt = ProtocolDesign(QMTYarnykh(offset = [1e3, 2e3, 4e3, 8e3, 16e3, 32e3], B1e = fill(6.0, 6), tm = 0.012, ts = 0.002, TR = 0.030, FA = 10),
                     scenarios(QMTYarnykh, [_WM, _LES]); snr = 100, acquisition = (offset = (1e3, 50e3), B1e = (1.0, 12.0)),
                     constraints = m -> 25.6 .- m.B1e .^ 2 .* m.tm ./ m.TR, scantime = m -> 1.0)
PROBLEMS = [("SIR 4-point (D = 8, Dortch 2018 Table 2)", _sir(QMTSIR(; SIR_4POINT..., magnitude = false))),
            ("SIR 8-point (D = 16)", _sir(QMTSIR(TI = collect(range(0.02, 2.0, 8)), TD = fill(1.0, 8), magnitude = false))),
            ("T1 IR with TD, 4-point (D = 8, Li 2010)", _t1(4)),
            ("T1 IR with TD, 6-point (D = 12)", _t1(6)),
            ("biexponential T2, 8 echoes (D = 8)", _t2),
            ("pulsed MT (Yarnykh), 6 images (D = 12)", _mt)]
