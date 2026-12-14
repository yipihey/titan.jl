# Alternative numerical reconstruction on the same angular mesh.
include("ir_history_shape.jl")

function inferred_emission(M,Q,L,x,upstream,bath)
    upwind,length_factor = upstream
    w,v,_ = ray_weights(x)
    e = exp(-x)
    # For mean M and integrated emission B the incident intensity is
    # (M-vB)/w. The exit is e M/w + H B.
    H = x<0.5 ? (w-v)/w : (w-e)/(x*w)
    # Match the two intensities at the interface. Assume only that
    # both cells have the same unknown local temporal derivative.
    rate = (w*upwind+v*Q-M)/(L*v+w*length_factor)
    B = Q-L*rate
    # Require nonnegative reconstructed intensities at BOTH ends.
    # The mean is unchanged. A negative fictitious BDF mean cannot
    # satisfy these inequalities. Leave the slope unbounded there.
    if M+bath>=0
        B = clamp(B,-e*(M+bath)/(w*H)-x*bath,(M+w*bath)/v)
    end
    B,(e*M/w+H*Q,L*H)
end

fit_sweep!(out,old,g,χ,q,h,boundary,bath=0.) =
    shaped_sweep!(out,old,g,χ,q,h,boundary,bath,inferred_emission)

comparison_sweeps() = ((:constant,Rays.advance!),(:shape,shaped(0.)),(:fit,fit_sweep!))

if abspath(PROGRAM_FILE)==(@__FILE__)
    prescribed(ARGS[1:5]...,parse.(Int,ARGS[6:end])...;
               make_sweep=bath->(args...)->fit_sweep!(args...,bath))
end
