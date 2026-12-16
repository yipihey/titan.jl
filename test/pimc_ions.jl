# Offline pure-H check of the molecular inventory at the PIMC states.
include("compare_ion_equilibrium.jl")
using Titan.Constants: M_H, A_BOHR, EV_ERG, K_BOLTZ
using Titan.FreeEnergyEOS: eos_lte

function pure_input(rho,T,u)
    n=rho/M_H
    a=eos_lte(rho,T;X=1.,Y=0.)
    @assert a.ok
    (;rho,T,u,nH_tot=n,nHp=n*a.xHp,nH2=n*a.fH2/2,nH=n*(1-a.xHp-a.fH2),nHe=0.,nHep=0.,nHepp=0.,
      nD=0.,nHD=0.,nDp=0.,nn=0.)
end

function pure_runs(ref,levels,out)
    @assert !ispath(out)
    models=spectra(levels)
    header,lines...=readlines(ref)
    @assert header=="rs,T,P,sP,E,sE" && length(lines)==44
    for line in lines
        rs,T,_,_,e,de=parse.(Float64,split(line,','))
        rho=3*M_H/(4π*(rs*A_BOHR)^3)
        r=pure_input(rho,T,e*EV_ERG/M_H)
        for model in models, volumes in (nothing,ion_volumes())
            model.name===:omitted && !isnothing(volumes) && continue
            id=(;rs,T,case=model.name,dissolve=!isnothing(volumes))
            try
                a=IE.solve(r,model;volumes,fixed_T=true)
                for phase in (:temperature,:energy,:low,:high)
                    target=phase===:low ? e-de : phase===:high ? e+de : e
                    s=merge(r,(;u=target*EV_ERG/M_H))
                    y=phase===:temperature ? a : IE.solve(s,model;volumes,initial=a.x)
                    Experiment.append_row(out,(;id...,phase,Tfit=y.T,P=y.p/1e10,E=y.u*M_H/EV_ERG,
                        y.gas...,y.cv,y.chi_T,y.chi_rho,y.gamma,y.iter,y.err,y.pressure_error,y.energy_error))
                end
            catch ex
                @error "Failed pure-H state" id
                rethrow()
            end
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && pure_runs(ARGS...)
