# Offline local response of the scalar-minus-ray energy discrepancy.
# The time coordinate is in [0,1], t = (chi - sigma_s) * c * dt.
# F is the integrated extra convergence of power divided by shell volume.
# Keep F independent of t. No mutation of either radiation field.
include("ir_weights.jl")

@inline function ir_difference_mean(t,initial,terminal)
    value(t)>=0 || throw(DomainError(t,"Expected nonnegative true absorption depth"))
    w,v,_=ray_weights(t)
    # Eliminate F between d1=exp(-t)*d0+w*F and dbar=w*d0+v*F.
    # The initial weight is small for a stiff shell. Avoid 1 - v/w.
    a=w-exp(-t)*(v/w)
    a*initial+(v/w)*terminal
end

@inline function ir_difference_row(t,initial,terminal,forcing)
    terminal-initial+t*ir_difference_mean(t,initial,terminal)-forcing
end
