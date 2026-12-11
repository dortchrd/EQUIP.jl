# =================================================================================================
# Dual numbers: what the models and numerical tools need of ForwardDiff's beyond its arithmetic
#
#   _plain(x)    a number's value through any layers of dual numbers (a fit's, crlb's nested
#                ones), for the branches a dual number takes by its value (a table's range, a
#                series near 0); ForwardDiff's `value` peels one layer, so a nested dual (crlb's)
#                needs it repeated
# =================================================================================================

# one layer peeled, then the rest; a plain number as it is
@inline _plain(x::Dual) = _plain(value(x))
@inline _plain(x::Real) = x
