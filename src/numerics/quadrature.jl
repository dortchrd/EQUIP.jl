# =================================================================================================
# Quadrature: the Gauss–Legendre rule on [0, 1]
#
#   _gausslegendre01(n)   n nodes and weights on [0, 1], as tuples (ascending), made once when EQUIP
#                         is precompiled: constants of the models that integrate (the dispersed
#                         stick's z integral and the Watson series' tables, diffusion/dispersion.jl;
#                         the super-Lorentzian's G(x), magnetizationtransfer/lineshapes.jl; Graham's
#                         rate, magnetizationtransfer/rfpulses.jl). Each says why its n.
#
# From FastGaussQuadrature's `gausslegendre` (its nodes on [−1, 1], mapped by x = (z + 1)/2, the
# weights halved): a package's, not EQUIP's own, since the nodes are made once and not inside a
# signal, where a package could fail on dual numbers, allocations or speed (CLAUDE.md, Style; the
# owner, 2026-12-03: "move and use the package"). Until then EQUIP's own Newton iteration on Pₙ,
# in dispersion.jl. Against the same rule in 256-bit arithmetic (docs/design.md item 30): the
# package's weights within 1.4e-15, 1.2e-13, 1.1e-15 and 4.2e-16 at n = 16, 40, 64 and 128, ours
# then 1.9e-15, 2.0e-14, 9.3e-14 and 3.4e-13; the nodes the same in both.
# =================================================================================================

function _gausslegendre01(n)
    z, w = gausslegendre(n)
    return Tuple((z .+ 1) ./ 2), Tuple(w ./ 2)
end
