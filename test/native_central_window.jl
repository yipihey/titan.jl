# Reconstruct the mass-weighted central H₂ terms on accepted stages.
# Run with the archived native solver project. No changes to the stage solve.
using Titan
include(joinpath(pkgdir(Titan),"scripts","refine_cloud_step.jl"))

# Evaluate all shells at the same quadrature points as the conservative
# tracer budget. A TR midpoint output state alone is not that quadrature
# point. Reconstruct the weighted material state via the native residual.
function stage_rates(out,info,before,stage,after,cfg,bc,L,dt)
    old=build_old_stage(before,cfg)
    bdf=combine_bdf2_old(before,stage,cfg;bc,old_n=old)
    for (label,s,prior,h,theta) in (("midpoint",stage,old,GAMMA*dt,0.5),
                                    ("endpoint",after,bdf,C2*dt,1.0))
        sink=_line_snapshot(s,prior,cfg,bc,L,h,theta,nothing)
        path=joinpath(out,"rates.csv")
        header=!isfile(path)
        open(path,"a") do stream
            for k in 1:s.nz
                row=(;info...,stage=label,shell=k,dm=sink[:dm][k],nH=sink[:nH_tot][k],
                     dxH2_dt=sink[:dxH2_dt][k],sink[:h2_sources][k]...)
                @assert row.dm>0 && row.nH>0 && all(isfinite,values(sink[:h2_sources][k]))
                header && k==1 && println(stream,join(keys(row),','))
                println(stream,join(values(row),','))
            end
        end
    end
end

function central_window(root,lit,out,first,last;rates=false)
    1<=first<=last || error("Invalid interval")
    path = joinpath(root,"ck","ck_"*lpad(first-1,9,'0')*".h5")
    st,cfg = Experiment.load_checkpoint(path)
    @assert st.step==first-1 && cfg==Experiment.load_config(joinpath(root,"config.toml"))
    @assert cfg.mesh.mode===:eulerian && cfg.microphysics.include_h2_ali
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    tables = replay_tables(lit,root)
    lines = H2Coupling(tables,st.nz)
    L = Experiment.check_layout(st,cfg)
    prob = (;st,cfg,bc)
    mkdir(out)
    mkdir(joinpath(out,"ck"))
    Experiment.initialize(out,prob)
    function observe(before,stage,after,dt)
        budget = convection_budget(before,stage,after,cfg,bc,L,dt)
        info = (;step=after.step,time_s=after.time,time_lo_s=after.time_lo,dt_s=dt)
        Experiment.append_row(joinpath(out,"central.csv"),(;info...,budget.transport...))
        for (label,row) in (("midpoint",budget.tr),("endpoint",budget.endpt))
            Experiment.append_row(joinpath(out,"face.csv"),(;info...,stage=label,row...))
        end
        rates && stage_rates(out,info,before,stage,after,cfg,bc,L,dt)
    end
    Experiment.run(out,prob,last-first+1,5400.,1,1,3.15576e14;lines,stage_observer=observe)
    @assert st.step==last
end

rates = length(ARGS)==6 && last(ARGS)=="--rates"
length(ARGS)==5 || rates || error("Expected RUN LIT OUT FIRST LAST [--rates]")
central_window(ARGS[1:3]...,parse.(Int,ARGS[4:5])...;rates)
