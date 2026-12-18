# Fixed-density relaxation with either prescribed or evolving continuum.
# Each experiment starts from the native material inventory.
include("replay_molecular_ions.jl")
include("../scripts/replay_tables.jl")
include("../scripts/verified_cloud.jl")
include("ion_spectra.jl")
include("molecular_fluxes.jl")
using LinearAlgebra: BLAS
for file in ("molecular_inventory","hydrogen_inventory","primordial_cell","ion_material",
             "primordial_trbdf2","ion_exchange","ion_radiation")
    include(joinpath(pkgdir(Titan),"scripts",file*".jl"))
end
import .PrimordialCell as Cell

function rate_check(a,r,prior)
    d=r.d
    z=(;h=d.nH,e=d.ne,m=d.nH2,r.ions)
    errors=balances(merge(a,(;d,r.T)),z;history=(;a.d,ions=prior,r.atomic,r.gross),
                    equilibrium=(_...)->r.eq)
    # hp_mixed and electron_mixed normalize by a net atomic rate.
    # Use the full gross rates for independent backward errors.
    maximum((errors.minus,errors.plus,errors.h2,errors.hp,errors.electron))
end

function association(r,pt,E)
    # The native kinetic pair in the hot gas. The scaled and unscaled
    # Planck representations are both resolved at these temperatures.
    g=pt.g_opt
    T=r.T
    @assert g==2
    b=planck_group_fracs!(zeros(pt.ng),T,pt.ng,pt.edges_ev)
    ratio=E[g]/(Net.A_RAD*T^4*b[g])
    k=Net.k_h2p_radassoc(T)
    formation=k*r.d.nH*r.d.nHp
    destruction=k*exp(r.eq.lnK_H2p)*ratio*r.ions.nH2p
    (;formation,destruction,ratio)
end

function relax(x,cols,target,par,partition,n,ot)
    prior=(nHm=0.,nH2p=0.)
    dt,outer,width=x.interval
    a=merge(x,(interval=(dt/n,outer,width),))
    err=0.
    rate_err=0.
    iters=0
    local r
    for _ in 1:n
        if isnothing(ot)
            r=IonMaterial.advance(a,cols,prior,target,par;partition)
        else
            r=IonRadiation.advance(a,cols,prior,target,par,ot,Val(6);partition)
            a=merge(a,(E=collect(r.E),))
            target=merge(target,(energy=r.energy,))
        end
        rate_err=max(rate_err,rate_check(a,r,prior))
        prior=Cell.ion_pair(r.ions)
        a=Cell.at_temperature(merge(a,(d=r.d,)),r.T)
        Cell.validate(a,cols,prior,64eps())
        err=max(err,maximum(abs,r.defects))
        iters+=r.iter
    end
    (;r,iters,err,rate_err,association(r,a.pt,a.E)...)
end

function run(lit,root,levels,targets,out,steps;exchange=false)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1 && !ispath(out)
    pin=joinpath(root,"pin","prefix.sha256")
    _,cfg,_=verified_replay_context(root,pin,steps)
    replay_tables(lit,cfg)
    par=Titan.FreeEnergyEOS.eos_parameters(cfg.microphysics)
    @assert par.h2_spectrum===:racppk
    pt=Net.get_photo_table(6,cfg.radiation.edges_ev)
    ot=exchange ? Titan.MultigroupOpacity.get_opacity_table(6,cfg.radiation.edges_ev,
                                                           cfg.microphysics.cia_tables_sha256) : nothing
    models=spectra(levels)[3:5]
    header,data...=readlines(targets)
    fields=Symbol.(split(header,','))
    refs=Dict{Tuple{Int,Int},NamedTuple}()
    for line in data
        row=NamedTuple{Tuple(fields)}(Tuple(parse.(Float64,split(line,','))))
        refs[Int(row.step),Int(row.k)]=row
    end
    for n in steps
        st=archived_cloud_state(root,cfg,n)
        cols=(0.,0.,0.)
        outer=0.
        for k in st.nz:-1:1
            x=inputs(st,cfg,pt,k,outer)
            d=x.d
            width=x.interval[3]
            above=cols
            cols=cols .+ width .* (d.nH,d.nHe,d.nHep)
            outer+=width*d.nH2
            k<=19 || continue
            ref=refs[n,k]
            @assert (x.T,x.rho,d.nH,d.ne,d.nH2)==(ref.T,ref.rho,ref.nH,ref.ne,ref.nH2)
            nn=last(_chem_comp_from_nuc(Float64,x.rho,cfg,view(st.Y_nuc,:,k)))
            target=(;energy=ref.energy,nn)
            for model in models, parts in (1,2,4)
                key=(;step=n,k,model=model.name,parts)
                t=relax(x,above,target,par,T->IE.partition(T,model),parts,ot)
                r=t.r
                rad=exchange ? NamedTuple{(:E1,:E2,:E3,:E4,:E5,:E6)}(Tuple(r.E)) : (;)
                Experiment.append_row(out,(;key...,dt=st.dt,t.iters,t.err,r.T,p=r.pressure,
                    u=r.energy,r.ions.nHm,r.ions.nH2p,r.d.nH,r.d.nHp,r.d.nH2,r.d.ne,
                    r.d.nHe,r.d.nHep,r.d.nHepp,r.d.nD,r.d.nDp,r.d.nHD,rad...,
                    t.rate_err,t.formation,t.destruction,t.ratio))
            end
        end
    end
    verify_cloud_inputs(root,pin,steps)
end

exchange=first(ARGS)=="--exchange"
exchange && popfirst!(ARGS)
run(ARGS[1:5]...,parse.(Int,ARGS[6:end]);exchange)
