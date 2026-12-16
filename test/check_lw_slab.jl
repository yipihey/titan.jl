# Offline v1 rate/energy benchmark for a flat incident spectrum in the
# current LW bin. No gas evolution, photosphere assumption or new opacity.
using SHA
using ForwardDiff: derivative
using Titan.Constants: K_BOLTZ, EV_ERG, H_PLANCK
using Titan.AtomicData: h2_lw_shield
const CNn=(kB=K_BOLTZ,)
const EVERG=EV_ERG
const MGLWDNU=Ref((13.58993546844375-11.2)*EV_ERG/H_PLANCK)

# Evaluate the archived integral and gas split without loading the
# global stellar calculation. The digest fixes the exact source text.
let file=joinpath(@__DIR__,"..","archive","julia","MGOpac.jl")
    src=read(file,String)
    @assert bytes2hex(sha256(src))=="5fa6d0972d38ac026298101aeeb29e0b5c74890112b62e33cd24b3fe36161a66"
    for signature in ("function mg_fshJ(","mg_fgas(J0) =")
        @assert count(signature,src)==1
        expr,_=Meta.parse(src,first(findfirst(signature,src)))
        Core.eval(@__MODULE__,expr)
    end
end

function slab(out)
    ispath(out) && error("Expected a new file")
    open(out,"w") do file
        println(file,"T,column,shield,remaining,sigma_cm2,eV_removed,eV_gas,eV_fluorescence,derivative_error")
        for T in (100.,1000.,4862.750294794414,8000.)
            for N in (0.,5e14,5e20,1e24,1e26,1.7817867192490484e30)
                f,J,J0=mg_fshJ(N,T)
                @assert 0<J<=J0 && 0<f<=1
                sigma=f/J
                # Compare the pointwise shielding and independently
                # differentiate the integrated fit from v1. Allow roundoff
                # in the short Float64 products, powers and exponential.
                check(x,y)=@assert isapprox(x,y;rtol=32eps())
                if iszero(N)
                    # The unattenuated branch in v2 returns exactly one.
                    # The published fit itself has a small offset at zero.
                    @assert h2_lw_shield(N,T)==1
                    check(f,0.965+0.035*exp(-8.5e-4))
                else
                    check(f,h2_lw_shield(N,T))
                end
                d=-derivative(x->mg_fshJ(x,T)[2],N)
                check(d,f)
                # A flat unit incident cE gives cE(N) = J/J0. Compare the
                # direct incident rate and the attenuated group expression.
                flux=J/J0
                rate=1.1e8*flux/MGLWDNU[]*(f*J0/J)
                check(rate,1.1e8/MGLWDNU[]*f)
                removed=flux*sigma/rate/EV_ERG
                check(removed,MGLWDNU[]/(1.1e8*J0)/EV_ERG)
                gas=removed*mg_fgas(J0)
                fluorescence=removed*(1-mg_fgas(J0))
                check(gas,min(4.88,removed))
                check(gas+fluorescence,removed)
                println(file,join((T,N,f,flux,sigma,removed,gas,fluorescence,(d-f)/f),','))
            end
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && slab(only(ARGS))
