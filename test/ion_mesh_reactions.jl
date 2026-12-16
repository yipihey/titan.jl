# Reconstruct the local finite-inventory H2 balance from accepted moving
# checkpoints. No Newton updates or changes to the stored state.
include("ion_mesh.jl")

function h2_channels(a,c,s,E)
    dt=a.dt
    y=SVector{17}(s.z[1:10]...,s.T,E...)
    r=Transport.local_state(a,c,y)
    (;T,d,ions)=r
    @assert TR.inventory(d,ions)==s.z && r.pressure==s.pressure && r.energy==s.energy
    @assert abs(r.defects[3])<=1.e-8
    eq=Cell.Net.equilibrium_constants(T,d.nH2,d.nH,d.nHp,d.nHe,d.nHep,d.nHepp,d.ne)
    pt=a.trial.pt
    width=a.width
    q=Cell.Net._neutral_h2(T,d,d.nH,d.ne,eq,r.E,pt,c[4]+width*d.nH2,ions.Btot,Float64)
    fr,nx=Cell.Net._hd_exchange(T,d.nD,d.nDp,d.nHD,d.nH,d.nHp,d.nH2)
    # Positive contributions form H2. Convert molecular events per cm^3
    # to hydrogen nuclei per hydrogen nucleus over this interval.
    w=2dt/d.nH_tot
    observed=(d.nH2-a.history[3])*w/dt
    molecular=ions.R_H2_Hm+ions.R_H2_H2p+q.R_H2_3b+q.R_H2_lw-fr-nx
    @assert r.raw[3]==(d.nH2-a.history[3])/dt-molecular
    # Ratio of molecular to equilibrium density at the *actual* atomic
    # density and chemical potentials. This is not a new equilibrium solve.
    logratio=eq.lnK_H2+log(d.nH2)-2log(q.nH_mol)
    (;T,s.rho,h2=2d.nH2/d.nH_tot,observed,logratio,
      neutral=q.R_H2_3b_neu*w,electron=q.R_H2_e*w,negative=ions.R_H2_Hm*w,
      positive=ions.R_H2_H2p*w,lw=q.R_H2_lw*w,hd=-(fr+nx)*w,
      lw_forward=q.c_lw_eff*E[pt.g_lw]*d.nH2*w,
      three_forward=q.R_3b_neu*q.nH_mol^2*w,scale=r.scales[3]*w,error=r.raw[3]*w)
end

function reactions(source,boundary,tables,run,out)
    ispath(out) && error("Choose a fresh output file")
    contract=TOML.parsefile(joinpath(run,"step-1/checkpoint/latest.toml"))["contract"]
    grid=contract["grid"]
    @assert grid["band"]==collect(FRONT_BAND)
    @assert contract["driver"]["ion_mesh"]==Experiment.digest(joinpath(@__DIR__,"ion_mesh.jl"))
    base,initial,_,_=clock_seed(source,boundary,tables,260)
    model,old=subdivide(base,initial,grid["parts"],grid["linear"])
    n=length(model.mass)
    step=1
    while isdir(joinpath(run,"step-$step"))
        point=IonCheckpoint.read_checkpoint(joinpath(run,"step-$step/checkpoint"),contract)
        (;state,dt,clock)=point
        @assert point.start==step && point.mass==model.mass
        m=Moving.mesh(model,old,dt,state.u)
        @assert m.r==state.r && m.rho==getproperty.(state.gas,:rho)
        a=Transport.forcing(m,old,dt)
        cols=Flow.columns(state.gas,m.width)
        for k in first(FRONT_BAND):n-(100-last(FRONT_BAND))
            rates=h2_channels(a[k],cols[k],state.gas[k],state.E[:,k])
            Experiment.append_row(out,(;step,k,clock.time,clock.time_lo,dt,rates...))
        end
        old=state
        step+=1
    end
    @assert step>1
    println("Reconstructed ",step-1," steps on ",n," shells")
end

abspath(PROGRAM_FILE)==(@__FILE__) && reactions(ARGS...)
