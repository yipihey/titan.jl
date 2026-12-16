# Rebuild the electron balance at the actual accepted endpoints. The D
# exchanges cancel in the sum of the positive-H and D+ equations.
include("ion_chemical_clock.jl")

function sources(initial,path,out,limit)
    model=initial.base
    old=initial.balanced
    mkdir(out)
    count=length(filter(s->startswith(s,"step-"),readdir(path)))
    meta=TOML.parsefile(joinpath(path,"step-1","checkpoint","latest.toml"))
    contract=deepcopy(initial.contract)
    contract["limit"]=limit
    contract["allowance"]=initial.cfg.solver.h2_coupling_tol
    contract["driver"]["ion_chemical_clock"]=Experiment.digest(joinpath(@__DIR__,"ion_chemical_clock.jl"))
    @assert meta["contract"]==contract
    for n in 1:count
        point=IonCheckpoint.read_checkpoint(joinpath(path,"step-$n","checkpoint"),contract)
        @assert point.start==n && point.mass==model.mass
        (;state,dt)=point
        m=Moving.mesh(model,old,dt,state.u)
        forcing=Transport.forcing(m,old,dt)
        cols=Flow.columns(state.gas,m.width)
        for (k,s) in enumerate(state.gas)
            @assert m.rho[k]==s.rho
            y=SVector{17}(s.z[1:10]...,s.T,state.E[:,k]...)
            x=Transport.local_state(forcing[k],cols[k],y)
            @assert TR.inventory(x.d,x.ions)==s.z
            h,e,mol,p,_,_,_,he,i,j=s.z
            eq=Cell.Net.equilibrium_constants(s.T,mol,h,p,he,i,j,e)
            ion=Cell.HI.ion_source(s.T,h,e,p,x.ions,eq)
            factor=dt/x.d.nH_tot
            H=x.atomic.H*factor
            D=x.atomic.D*factor
            He=(x.atomic.He1+x.atomic.He2)*factor
            ions=ion.net*factor
            prior=forcing[k].history
            minus=(prior[11]-s.z[11])/x.d.nH_tot
            # Charge identity and differential equations imply this bound.
            # Sum the solver's kinetic scales with both He++ charges.
            kinetic=x.scales[4]+x.scales[6]+x.scales[9]+2x.scales[10]
            bound=1.e-8*kinetic*factor+256eps()*(e+prior[2])/x.d.nH_tot
            loss=x.gross.H[2]*factor
            gain=x.gross.H[1]*factor
            delta=(e-prior[2])/x.d.nH_tot
            closure=delta-(H+D+He+ions+minus)
            @assert abs(closure)<=bound (n,k,closure,bound)
            Experiment.append_row(joinpath(out,"electron.csv"),
                (;n,k,dt,H,gain,loss,D,He,ions,minus,delta,closure,bound))
        end
        old=state
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==5 || error("Expected ORIGINAL TABLES RUN NEW_OUT LIMIT")
    sources(origin_seed(ARGS[1:2]...),ARGS[3],ARGS[4],parse(Float64,ARGS[5]))
end
