# Illuminate the same gas as the transfer test, locally. Here the
# radiation and temperature are prescribed throughout the interval.
include("finite_ion_stage.jl")

function expose(path,x,cols,initial,mode,N)
    dt,outer,width=x.interval
    y=merge(x,(;interval=(dt/N,outer,width)))
    prior=initial
    for step in 1:N
        r=Cell.advance(y,cols,prior)
        d=r.d
        err=flux_error(y,prior,r)
        # Instantaneous steady state conditional on the evolving partners.
        eq=MI.evaluate(y.T,d,y.E,y.b,y.pt,true,d.nH,d.ne)
        Experiment.append_row(path,(;mode,N,step,time=step*(dt/N),d.nH,d.ne,d.nH2,d.nHp,
            d.nD,d.nDp,d.nHD,d.nHe,d.nHep,d.nHepp,r.ions.nHm,r.ions.nH2p,
            hm_eq=eq.ions.nHm,mp_eq=eq.ions.nH2p,r.iter,err=maximum(abs,r.defects),err...))
        y=merge(y,(;d))
        prior=Cell.ion_pair(r.ions)
    end
end

function illumination(path)
    mkdir(path)
    base=TOML.parsefile(joinpath(RESTART,"contract.toml"))
    (;st,cfg)=native_trial(joinpath(RESTART,"through170"),170,base)
    pulse,c=load_checkpoint(joinpath(RESTART,"through180/pulse/angular/initial.h5"))
    proof=copy(pulse)
    proof.E[3,:].=st.E[3,:]
    @assert cfg==c && isequal(st,proof) && st.nz==100
    pt=Net.get_photo_table(st.ngroups,cfg.radiation.edges_ev)
    @assert pt.g_lw==3 && pt.g_opt==2
    out=inputs(st,cfg,pt,100,0.)
    height=out.interval[3]
    cols=height .* (out.d.nH,out.d.nHe,out.d.nHep)
    x=inputs(st,cfg,pt,99,height*out.d.nH2)
    (;T,E,b)=x
    # Prepare one common initial state with both molecular intermediates
    # equilibrated at the original field, at fixed H₂ and H⁺.
    original=MI.solve(T,x.d,E,b,pt;include_D=true)
    d=merge(x.d,(nH=original.h,ne=original.e,xH=original.h/x.d.nH_tot))
    prior=Cell.ion_pair(original.ions)
    dt=st.dt_next
    change=pulse.E[3,99]-E[3]
    @assert change>0
    Experiment.append_row(joinpath(path,"initial.csv"),(;T,dt,change,d.nH_tot,d.nHe_tot,
        d.nD_tot,d.nH,d.ne,d.nH2,d.nHp,d.nD,d.nDp,d.nHD,d.nHe,d.nHep,d.nHepp,prior...))
    for mode in (:weak,:lw,:optical)
        field=copy(E)
        mode===:lw && (field[3]=pulse.E[3,99])
        mode===:optical && (field[2]+=change)
        input=merge(x,(;d,E=field,interval=(dt,x.interval[2],x.interval[3])))
        for N in (1,2,4,8,16,32,64,128,256)
            expose(joinpath(path,"results.csv"),input,cols,prior,mode,N)
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    illumination(only(ARGS))
end
