# Illuminate the same gas as the transfer test, locally. Here the
# radiation and temperature are prescribed throughout the interval.
include("finite_ion_stage.jl")
include("dissolution_constants.jl")

function trace_step(y,cols,prior;column=+)
    r=Cell.advance(y,cols,prior;column)
    d=r.d
    eq=MI.evaluate(y.T,d,y.E,y.b,y.pt,true,d.nH,d.ne)
    r,flux_error(y,prior,r;column),eq.ions
end

function shared_step(y,cols,prior;dissolve=false)
    Cell.validate(y,cols,prior,64eps())
    rotor=IE.Spectrum(:original)
    function response(z)
        gas=z[SVector{10}(1:10)]
        if dissolve
            eq=dissolved_constants(rotor,SVector(gas...,y.T,z[11],z[12]))
        else
            h,e,m,p,D,dp,hd,he,i,j=gas
            d=(;nH=h,nH2=m,nHp=p,nD=D,nDp=dp,nHD=hd,nHe=he,nHep=i,nHepp=j)
            eq=Net.helmholtz_constants(y.T,d,e,z[11])
        end
        r=Cell.residual(y,cols,prior,gas,(_...)->eq)
        b=log(last(z)/r.ions.nH2p)
        extra=dissolve ? (log(z[11]/r.ions.nHm),b) : (b,)
        (;r...,raw=SVector(r.raw...,extra...),defects=SVector(r.defects...,extra...),eq)
    end
    ions=dissolve ? (prior.nHm,prior.nH2p) : (prior.nH2p,)
    r=MI.invert(response,SVector(Cell.densities(y.d)...,ions...),64eps())
    d=r.d
    steady=Net._molecular_intermediates(y.T,d,d.nH,d.ne,r.eq,y.E,y.b,y.pt,true,typeof(d.nH))
    r,flux_error(y,prior,r,(_...)->r.eq),steady
end

function expose(path,x,cols,initial,mode,N,advance)
    dt,outer,width=x.interval
    y=merge(x,(;interval=(dt/N,outer,width)))
    prior=initial
    for step in 1:N
        r,err,steady=advance(y,cols,prior)
        d=r.d
        Experiment.append_row(path,(;mode,N,step,time=step*(dt/N),d.nH,d.ne,d.nH2,d.nHp,
            d.nD,d.nDp,d.nHD,d.nHe,d.nHep,d.nHepp,r.ions.nHm,r.ions.nH2p,
            hm_eq=steady.nHm,mp_eq=steady.nH2p,r.iter,err=maximum(abs,r.defects),err...))
        y=merge(y,(;d))
        prior=Cell.ion_pair(r.ions)
    end
end

function illumination_input(path)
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
    (;x,d,prior,dt,cols,tol=cfg.solver.h2_coupling_tol,change,pulse_lw=pulse.E[3,99])
end

function illumination(path,advance=trace_step)
    mkdir(path)
    (;x,d,prior,dt,cols,change,pulse_lw)=illumination_input(path)
    for mode in (:weak,:lw,:optical)
        field=copy(x.E)
        mode===:lw && (field[3]=pulse_lw)
        mode===:optical && (field[2]+=change)
        input=merge(x,(;d,E=field,interval=(dt,x.interval[2],x.interval[3])))
        for N in (1,2,4,8,16,32,64,128,256)
            expose(joinpath(path,"results.csv"),input,cols,prior,mode,N,advance)
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    if length(ARGS)==2 && ARGS[2]=="shared"
        illumination(first(ARGS),shared_step)
    elseif length(ARGS)==2 && ARGS[2]=="dissolution"
        illumination(first(ARGS),(args...)->shared_step(args...;dissolve=true))
    else
        illumination(only(ARGS))
    end
end
