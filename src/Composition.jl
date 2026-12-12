"""Network layout and primordial abundances shared by initial conditions and kinetics."""
module Composition

# Cooke et al. 2018
const D_OVER_H = 2.527e-5
const SPECIES = (
    :p, :d, :he3, :he4,
    :c12, :n14, :o16, :ne20, :mg24, :si28,
    :s32, :ar36, :ca40, :ti44, :cr48, :fe52, :ni56,
    :fe54, :n,
)
const NS = length(SPECIES)
const IDX = Dict{Symbol,Int}(s => i for (i, s) in enumerate(SPECIES))

const ZZ = Float64[1, 1, 2, 2,  6,  7,  8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 26, 0]
const AA = Float64[1, 2, 3, 4, 12, 14, 16, 20, 24, 28, 32, 36, 40, 44, 48, 52, 56, 54, 1]

function primordial!(Y, X, Yhe, deuterium)
    size(Y, 1) == NS || throw(DimensionMismatch("Expected $NS nuclear species"))
    fill!(Y, 1e-30)
    p = deuterium ? X / (1.0 + 2.0 * D_OVER_H) : X
    Y[IDX[:p], :] .= max(p, 1e-30)
    deuterium && (Y[IDX[:d], :] .= max(D_OVER_H * p, 1e-30))
    Y[IDX[:he4], :] .= max(Yhe / 4.0, 1e-30)
    return Y
end
end
