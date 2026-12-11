# =================================================================================================
# Quadrature: the Gauss–Legendre rule on [0, 1], and Simpson's weights
#
#   _gausslegendre01(n)   n nodes and weights on [0, 1], as tuples (ascending), made once when EQUIP
#                         is precompiled: constants of the models that integrate (the dispersed
#                         stick's z integral and the Watson series' tables, diffusion/dispersion.jl;
#                         the super-Lorentzian's G(x) and Graham's rate,
#                         magnetizationtransfer/rf.jl). Each says why its n.
#   _simpsonweight(i, n)  Simpson's rule's weight of the i-th of n equally spaced points (the
#                         Rician quadratures over the magnitude, models/rician.jl)
#
# The Gauss–Legendre rule from FastGaussQuadrature's `gausslegendre` (its nodes on [−1, 1], mapped
# by x = (z + 1)/2, the weights halved): a package's, not EQUIP's own, since the nodes are made
# once and not inside a signal, where a package could fail on dual numbers, allocations or speed
# (CONTRIBUTING.md). Its weights within 1.2e-13 of the same rule in 256-bit arithmetic, n up to
# 128 (docs/design.md, item 30).
# =================================================================================================

# n nodes and weights on [0, 1]
function _gausslegendre01(n)
    z, w = gausslegendre(n)
    return Tuple((z .+ 1) ./ 2), Tuple(w ./ 2)
end

# Simpson's weight of point i of n (n odd): 1 at the two ends, then 4 and 2 in turn; the weighted
# sum times h/3, h the spacing, is the integral
function _simpsonweight(i, n)
    if i == 1 || i == n
        return 1
    elseif iseven(i)
        return 4
    else
        return 2
    end
end
