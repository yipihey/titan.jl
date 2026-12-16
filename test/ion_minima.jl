# Look for competing minima of F along the H₂⁺ reaction coordinate.
# Work at fixed T and volume. Integrate no gas state.
include("pimc_ions.jl")

function conditional(r,model,volumes,y,fraction)
    initial=copy(y.x)
    initial[1:3].*=(1-fraction)/(1-2initial[4])
    initial[4]=fraction/2
    z=IE.solve(r,model;volumes,initial,fixed_T=true,fixed_mp=true)
    f=x->IE.potential(x,r,model,volumes)
    # At the constrained solution the envelope derivative equals the
    # derivative at fixed free species. f is per nucleus in kT units.
    slope=IE.ForwardDiff.gradient(f,z.x)[4]/2
    (;fraction,slope,value=f(z.x),z.err,z.p)
end

function minima(ref,levels,out)
    mkdir(out)
    models=spectra(levels)
    for line in readlines(ref)[2:end]
        rs,T,_,_,e,de=parse.(Float64,split(line,','))
        rs==2.6 && T==15625 || continue
        r=pure_input(3*M_H/(4π*(rs*A_BOHR)^3),T,e*EV_ERG/M_H)
        for model in models[4:5],volumes in (nothing,ion_volumes())
            id=(;case=model.name,dissolve=!isnothing(volumes))
            a=IE.solve(r,model;volumes,fixed_T=true)
            val=IE.potential(a.x,r,model,volumes)
            evaluate(x)=conditional(r,model,volumes,a,x)
            # Sample the open interval away from logarithmic endpoints.
            for n in (128,256)
                prev=evaluate(1/n)
                for i in 1:n-1
                    z=evaluate(i/n)
                    if n==256
                        Experiment.append_row(joinpath(out,"curve.csv"),(;id...,z...,delta=z.value-val))
                    end
                    if signbit(z.slope)!=signbit(prev.slope)
                        left,right=prev,z
                        while true
                            mid=(left.fraction+right.fraction)/2
                            mid in (left.fraction,right.fraction) && break
                            c=evaluate(mid)
                            if signbit(c.slope)==signbit(left.slope)
                                left=c
                            else
                                right=c
                            end
                        end
                        root=abs(left.slope)<abs(right.slope) ? left : right
                        Experiment.append_row(joinpath(out,"stationary.csv"),
                            (;id...,n,kind=z.slope>0 ? :min : :max,root...,delta=root.value-val,
                              unconstrained=2a.gas.mp))
                    end
                    prev=z
                end
            end
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && minima(ARGS...)
