# Fully refresh the nonlocal H2 spectrum after each moving-shell solve.
include("ion_dynamics.jl")
include("ion_inventory_checkpoint.jl")
using Titan.Trbdf2: H2Coupling, _line_continuum
using Titan.H2Lines: material_field!
using Titan.MultigroupOpacity: get_opacity_table, eval_multigroup_opacity!

function line_input(model,state,fields,cfg)
    edges=cfg.radiation.edges_ev
    cia_sha=cfg.microphysics.cia_tables_sha256
    ng=first(model.cells).pt.ng
    ot=get_opacity_table(ng,edges,cia_sha)
    widths=diff(state.r)
    above=Flow.columns(state.gas,widths)
    κ=zeros(ng,length(state.gas))
    emiss=similar(κ)
    for (k,s) in enumerate(state.gas)
        x=model.cells[k]
        (;T,rho,z)=s
        E=fields[k]
        w=widths[k]
        c=above[k]
        H,D,He,_=s.totals*rho
        d=TR.material(merge(x.d,(nH_tot=H,nD_tot=D,nHe_tot=He)),z)
        eq=Net.equilibrium_constants(T,d.nH2,d.nH,d.nHp,d.nHe,d.nHep,d.nHepp,d.ne)
        columns=(c[1],c[2]+w*d.nHe,c[3]+w*d.nHep)
        cr=Cell.HI.atom(T,d,E,x.pt,columns,w,d.nH,d.ne,d.nH2,d.nHp,eq,Cell.solve_cr_triplet)
        nc=d.ne+d.nH+d.nH2+d.nHe+d.nHep
        alpha=Net.DEFAULT_HSPAR.α_ub_H^3
        dz=Net.lnZ_atom(Net.HI_DATA,T,nc,alpha)-eq.lnZH_id
        lnK_Hm1=eq.lnK_Hm1_noexp-dz-nc*alpha*Net.HI_DATA[1][3]
        # The line background excludes band-averaged CIA. Titan adds
        # the monochromatic CIA at each line frequency exactly once.
        eval_multigroup_opacity!(zeros(ng),zeros(ng),zeros(ng),zeros(ng),
            rho,T,E,Cell.at_temperature(x,T).b,d.nH,d.nHp,d.nH2,d.nHe,d.nHep,d.nHepp,
            d.ne,z[11],ot;X=s.totals[1]*Net.M_H,Y=s.totals[3]*Net.M_HE,
            N_H2_col=c[4]+w*d.nH2,lnK_Hm1,cr_trip=cr,
            line_background=(view(κ,:,k),view(emiss,:,k)))
    end
    n=map(j->[s.z[j] for s in state.gas],(1,3,8,4,2))
    (;state.r,state.u,ρ=getproperty.(state.gas,:rho),T=getproperty.(state.gas,:T),
      n,κ,emiss,edges,T_cmb=cfg.radiation.t_cmb,cia_sha)
end

function refresh(lines,input)
    (;r,u,ρ,T,n,T_cmb)=input
    ws=lines.ws
    spectrum=_line_continuum(input,lines.tables.model.transitions)
    material_field!(ws,lines.tables,r,ρ,T,n...,spectrum;u,T_cmb,tol=1e-12)
    (ws.Λ_net.-ws.Λ_cont)./ρ
end

function compare_lines(series,root,table_root,out,N,count;resume=nothing)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && 0<count<=11N
    contract=mixed_trial_contract(TOML.parsefile(joinpath(RESTART,"contract.toml")),200)
    samples=[native_trial(series,n,contract) for n in 292:292+cld(count,N)]
    a=first(samples)
    model,initial=model_setup(root,a)
    cfg=a.cfg
    tables=Experiment.H2Inputs.load(table_root)
    @assert cfg.microphysics.include_h2_ali && cfg.microphysics.h2_tables_sha256==tables.source_sha256
    Experiment.CIAInputs.prepare(table_root,cfg,tables)
    lines=H2Coupling(tables,length(model.mass))
    mkdir(out)
    loss=zeros(length(model.mass))
    start=0
    if !isnothing(resume)
        @assert resume.masses==model.mass && 0<resume.start<count
        (;r,u,loss)=resume.moving
        @assert length(r)==length(u)==length(loss)+1==length(model.mass)+1
        initial=(;r,u,gas=resume.state)
        start=resume.start
    end
    for step in start+1:count
        j,i=cld(step,N),mod1(step,N)
        a,b=samples[j].st,samples[j+1].st
        dt=b.dt/N
        fields=[(1-i/N)*a.E[:,k]+(i/N)*b.E[:,k] for k in 1:a.nz]
        key=(;step=292+j,i,N,dt)
        initial,loss=line_step(lines,model,initial,fields,loss,cfg,key,out)
    end
    (;state=initial.gas,masses=model.mass,start=count,moving=(;initial.r,initial.u,loss))
end

function line_step(lines,model,initial,fields,loss,cfg,key,out)
    dt=key.dt
    for pass in 1:cfg.solver.newton_max_iter
        result=Dyn.step(merge(model,(;loss)),initial,fields,dt)
        state=result.state
        profile(out,(;key...,pass),state,result.shells)
        x=line_input(model,state,fields,cfg)
        fresh=refresh(lines,x)
        ws=lines.ws
        power=diff(ws.luminosity)
        change=power.-loss.*model.mass
        thermal=maximum(abs(dt*change[k]/model.mass[k])/(5/3*s.pressure/s.rho)
                        for (k,s) in enumerate(state.gas))
        relative=sum(abs,change)/sum(abs,power)
        closure=sum(abs,power.-fresh.*model.mass)/sum(abs,power)
        tol=cfg.solver.h2_coupling_tol
        row=(;key...,pass,relative,thermal,closure,tol,L=last(ws.luminosity),u=state.u[2],
             central_T=state.gas[1].T,result.error)
        println(row)
        flush(stdout)
        Experiment.append_row(joinpath(out,"iterations.csv"),row)
        for k in eachindex(loss)
            Experiment.append_row(joinpath(out,"power.csv"),(;key...,pass,k,m=model.mass[k],
                held=loss[k],emitted=ws.Λ_net[k],absorbed=ws.Λ_cont[k],
                inner=ws.luminosity[k],outer=ws.luminosity[k+1]))
        end
        # Use the conservative face difference. In the opaque centre the
        # two nearly equal material terms can lose even the sign locally.
        loss=power./model.mass
        closure<=tol || error("Transfer fails the material power budget")
        max(relative,thermal)<=tol && return state,loss
    end
    error("Unresolved line feedback")
end
abspath(PROGRAM_FILE)==(@__FILE__) && compare_lines(ARGS[1:4]...,parse.(Int,ARGS[5:6])...)
