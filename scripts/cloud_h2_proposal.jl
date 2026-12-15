# Offline H₂ proposal. Use the same shifted log and quadratic scale as
# ErrorControl.jl, without changing the solver's weighted acceptance test.
function molecular_proposal(before,mid,after,gamma,rtol)
    all(x -> 0 <= x <= 1, (before,mid,after)) || throw(DomainError((before,mid,after),"Invalid H₂ fraction"))
    # h² times the magnitude of half the second derivative of log(x+c)
    # for x continuing at the last secant rate. Abundances are fractions.
    c = 0.05
    affine = 0.5*((after-before)/(after+c))^2
    a,b,d = log(before+c),log(mid+c),log(after+c)
    left = (b-a)/gamma
    right = (d-b)/(1-gamma)
    # For a quadratic through the three log values at 0, gamma and 1,
    # right-left is its quadratic coefficient and the final derivative
    # is (d-a)+(right-left). In monotone, accelerating regions extrapolate
    # curvature at fixed fractional change per local variation time.
    accelerating = (left>0 && right>left) || (left<0 && right<left)
    trend = if accelerating
        abs(right-left)*(1+(right-left)/(d-a))^2
    else
        0.0
    end
    (;affine,trend,indicator=(1-gamma)/3*max(affine,trend)/rtol)
end

function molecular_predictor(cfg,out)
    function predict(prev,stage,s,res)
        res.mode==:trbdf2 || error("Expected TR-BDF2 in this experiment")
        save_checkpoint(joinpath(out,"midpoint-$(s.step).h5"),stage,cfg)
        best = nothing
        for shell in 1:s.nz
            before,mid,after = prev.x_chem[I_H2,shell],stage.x_chem[I_H2,shell],s.x_chem[I_H2,shell]
            e = molecular_proposal(before,mid,after,GAMMA,cfg.solver.dterr_rtol)
            isfinite(e.indicator) || error("Nonfinite predictor at shell $shell")
            if isnothing(best) || e.indicator>best.indicator
                best = (;shell,before,mid,after,e...)
            end
        end
        limit = best.indicator>0 ? max(cfg.solver.dt_min,s.dt*(0.9/sqrt(best.indicator))) : Inf
        Experiment.append_row(joinpath(out,"molecular.csv"),(;step=s.step,best...,limit))
        limit
    end
end
