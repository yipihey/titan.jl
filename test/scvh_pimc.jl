include("scvh_nodes.jl")
using Titan.Constants: A_BOHR,EV_ERG

# End when the two bracketing temperatures round to adjacent Float64s.
# Keep the better of the two endpoint residuals. The same interval is
# required to bracket the published energy and both error perturbations.
function energy_root(rho,T,energy)
    target=energy*EV_ERG/M_H
    function sample(t)
        state=eos_lte(rho,t;X=1.,Y=0.)
        @assert state.ok && state.cV>0
        (;t,p=state.P,err=(state.e-target)*M_H/EV_ERG)
    end
    a,b=sample(T/2),sample(2T)
    @assert a.err<0<b.err
    while true
        mid=(a.t+b.t)/2
        if mid==a.t || mid==b.t
            return abs(a.err)<abs(b.err) ? a : b
        end
        c=sample(mid)
        if c.err<0
            a=c
        else
            b=c
        end
    end
end

function compare_pimc(file,out)
    @assert !ispath(out)
    header,lines...=readlines(file)
    @assert header=="rs,T,P,sP,E,sE" && length(lines)==44
    for line in lines
        rs,T,_,_,e,de=parse.(Float64,split(line,','))
        rho=M_H*3/(4π*(rs*A_BOHR)^3)
        y=response(rho,T,1.)
        lo,root,hi=map(v->energy_root(rho,T,v),(e-de,e,e+de))
        Experiment.append_row(out,(;rs,T,rho,y...,fixed_T=root.t,fixed_P=root.p,
            p_low=lo.p,p_high=hi.p,energy_error=maximum(z->abs(z.err),(lo,root,hi))))
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && compare_pimc(ARGS...)
