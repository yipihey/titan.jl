# Independent compression / heating checks. No perturbation of the
# original material is ever fed back into a simulation.
include("pimc_ions.jl")

function shifted(r,T,rho,u)
    scale=rho/r.rho
    (;rho,T,u,nH_tot=r.nH_tot*scale,nHp=r.nHp*scale,nH2=r.nH2*scale,
        nH=r.nH*scale,nHe=r.nHe*scale,nHep=r.nHep*scale,nHepp=r.nHepp*scale,
        nD=r.nD*scale,nHD=r.nHD*scale,nDp=r.nDp*scale,nn=r.nn*scale)
end

function differences(r,model,volumes,a,h)
    init=copy(a.x)
    init[7]=0.
    # At constant entropy du = P dln(rho)/rho, to first order.
    function sample(q,axis)
        T=axis===:T ? a.T*exp(q) : a.T
        rho=axis===:T ? r.rho : r.rho*exp(q)
        u=axis===:s ? a.u+q*a.p/r.rho : a.u
        trial=shifted(r,T,rho,u)
        IE.solve(trial,model;volumes,fixed_T=axis!==:s,initial=init,tol=1e-12)
    end
    function diff(axis)
        b=sample(-h,axis)
        c=sample(h,axis)
        (dp=(c.p-b.p)/(2h*a.p),du=(c.u-b.u)*r.rho/(2h*r.nH_tot*K_BOLTZ*a.T))
    end
    t=diff(:T)
    compression=diff(:rho)
    s=diff(:s)
    (;h,cv_fd=t.du,chi_T_fd=t.dp,chi_rho_fd=compression.dp,gamma_fd=s.dp,
      maxwell=compression.du*r.nH_tot*K_BOLTZ*a.T/a.p+t.dp-1)
end

function check_sound(ref,levels,targets,out)
    mkdir(out)
    models=spectra(levels)
    function record(id,r,model,volumes,y,check)
        name=(;id...,case=model.name,dissolve=!isnothing(volumes))
        Experiment.append_row(joinpath(out,"states.csv"),
            (;name...,rho=r.rho,T=y.T,P=y.p,u=y.u,Hm=y.gas.hm,H2p=2y.gas.mp,
              y.cv,y.chi_T,y.chi_rho,y.gamma,y.err))
        if check
            # Bracket the central difference balance h ~ tol^(1/3).
            for h in (1e-4,5e-5,2.5e-5)
                fd=differences(r,model,volumes,y,h)
                Experiment.append_row(joinpath(out,"differences.csv"),(;name...,fd...))
            end
        end
    end
    for line in readlines(ref)[2:end]
        rs,T,_,_,e,de=parse.(Float64,split(line,','))
        (rs==2.6 && T==15625 || rs in (3,4) && T in (31250,62500)) || continue
        r=pure_input(3*M_H/(4π*(rs*A_BOHR)^3),T,e*EV_ERG/M_H)
        for model in models,volumes in (nothing,ion_volumes())
            model.name===:omitted && !isnothing(volumes) && continue
            a=IE.solve(r,model;volumes,fixed_T=true)
            for phase in (:temperature,:energy,:low,:high)
                phase in (:low,:high) && rs!=2.6 && continue
                target=phase===:low ? e-de : phase===:high ? e+de : e
                s=merge(r,(;u=target*EV_ERG/M_H))
                y=phase===:temperature ? a : IE.solve(s,model;volumes,initial=a.x)
                record((;rs,T0=T,step=0,k=0,phase),s,model,volumes,y,true)
            end
        end
    end
    for line in readlines(targets)[2:end]
        r=target(line)
        r.k<=13 || continue
        for model in models,volumes in (nothing,ion_volumes())
            model.name===:omitted && !isnothing(volumes) && continue
            y=IE.solve(r,model;volumes)
            record((;rs=0.,T0=r.T,step=r.step,k=r.k,phase=:core),r,model,volumes,y,
                   r.k in (1,13) && r.step in (279,292))
        end
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && check_sound(ARGS...)
