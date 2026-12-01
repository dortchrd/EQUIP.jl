# =================================================================================================
# Held-out design problems: none used in tuning design's search (bench/design/problems.jl's six
# were), to judge it on problems it was not fitted to (the owner, 2026-12-01: "can we really say
# ours is the best in general?"): Dortch 2018 Table 2's 5-point SIR with kmf fitted (optimum
# 1.6020), IVIM b-values, kurtosis b-values, VFA T1 flip angles, CW qMT (6 offsets and powers), and
# single-exponential T2 as a control.
# =================================================================================================
using EQUIP
const _TISS = (:SIR_WM_I, :SIR_WM_II, :SIR_GM, :SIR_lesion)
_st(m) = sum(m.TI .+ m.TD .+ 0.3)
# Dortch 2018 Table 2's 5-point SIR, kmf fitted (the paper's optimum 1.6020)
_sir5 = ProtocolDesign(QMTSIR(; SIR_5POINT..., magnitude = false), [Scenario(QMTSIR, nominal(QMTSIR, t); kmf = Free()) for t in _TISS];
                       snr = 200, acquisition = (TI = (0.01, 10.0), TD = (0.01, 10.0)), scantime = _st, constraints = m -> m.TI .+ m.TD .- 0.5)
# IVIM: 8 b-values (s/mm²), f 0.05-0.15, D* 10e-3, D 0.8e-3 mm²/s (one acquisition: time fixed)
_ivim = ProtocolDesign(IVIM(b = collect(range(0.0, 800.0, 8))),
                       scenarios(IVIM, (S0 = 1.0, f = 0.1, Dstar = 10e-3, D = 0.8e-3); vary = (f = [0.05, 0.15],));
                       snr = 100, acquisition = (b = (0.0, 1000.0),), scantime = m -> 1.0)
# kurtosis: 6 b-values to 3000 s/mm², ADC 0.8e-3, K 0.5-1.2
_kurt = ProtocolDesign(ADCKurtosis(b = collect(range(0.0, 2500.0, 6))),
                       scenarios(ADCKurtosis, (S0 = 1.0, ADC = 0.8e-3, K = 0.8); vary = (K = [0.5, 1.2],));
                       snr = 100, acquisition = (b = (0.0, 3000.0),), scantime = m -> 1.0)
# VFA T1: 4 flip angles (degrees) at TR 15 ms, T1 0.8-2 s, T1's error the objective
_vfa = ProtocolDesign(T1MFA(FA = [3.0, 8.0, 15.0, 25.0], TR = 0.015),
                      scenarios(T1MFA, (M0 = 1.0, T1 = 1.2, B1 = 1.0); vary = (T1 = [0.8, 2.0],));
                      snr = 100, acquisition = (FA = (1.0, 60.0),), scantime = m -> 1.0, weights = (M0 = 0, T1 = 1))
# CW qMT (Henkelman's model): 6 images, each its offset (Hz) and power (µT), white matter and a lesion
const _WMC = (PSR = 0.15, kmf = 20.0, T2f = 0.040, T2m = 12e-6, M0f = 1.0, R1m = 1.0, R1obs = 1.1, B1 = 1.0, B0 = 0.0)
_cw = ProtocolDesign(QMTCW(offset = [1e3, 2e3, 4e3, 8e3, 16e3, 32e3], B1cw = fill(3.0, 6)),
                     scenarios(QMTCW, [_WMC, merge(_WMC, (PSR = 0.08, T2f = 0.070, R1obs = 0.85))]);
                     snr = 100, acquisition = (offset = (500.0, 50e3), B1cw = (0.5, 10.0)), scantime = m -> 1.0)
# single-exponential T2, 6 echo times, white and gray matter (a control: easy)
_t2s = ProtocolDesign(T2Decay(TE = collect(range(0.01, 0.2, 6))), scenarios(T2Decay, [:WM, :GM]); snr = 100,
                      acquisition = (TE = (0.005, 0.3),), scantime = m -> 1.0)
HELDOUT = [("SIR 5-point, kmf fitted (D = 10, Table 2)", _sir5), ("IVIM, 8 b-values (D = 8)", _ivim),
           ("kurtosis, 6 b-values (D = 6)", _kurt), ("VFA T1, 4 flip angles (D = 4)", _vfa),
           ("CW qMT, 6 images (D = 12)", _cw), ("T2, 6 echoes (D = 6, control)", _t2s)]
