# Project the original cloud once, before taking any steps. Keep the outer
# faces and the origin. No mass is excised or transferred during evolution.
include("ion_chemical_clock.jl")

function centered_cloud(a,count)
    model,initial=a.base,a.balanced
    n=length(model.mass)
    1<count<n || throw(ArgumentError("Expected interior initial cut"))
    inner=1:count
    keep=count:n
    faces=[1;count+1:n+1]
    r,u=initial.r[faces],initial.u[faces]
    cells=model.cells[keep]
    gas=initial.gas[keep]
    @assert all(k->initial.E[:,k]==initial.E[:,1] && initial.ir_lo[k]==initial.ir_lo[1],inner)
    E,F,ir_lo=initial.E[:,keep],initial.F[:,faces],initial.ir_lo[keep]
    mass=sum(model.mass[inner])
    volume=RS.volume(0.,r[2])
    rho=mass/volume
    z=sum(initial.gas[k].z*(model.mass[k]/initial.gas[k].rho) for k in inner)/volume
    totals=sum(initial.gas[k].totals*model.mass[k] for k in inner)/mass
    energy=sum(initial.gas[k].energy*model.mass[k] for k in inner)/mass
    gas[1]=merge(gas[1],(;z,rho,totals))
    cols=Flow.columns(gas,diff(r))[1]
    H,D,He,nn=totals*rho
    d=TR.material(merge(cells[1].d,(nH_tot=H,nD_tot=D,nHe_tot=He)),z)
    x=merge(cells[1],(;d,rho,E=view(E,:,1),interval=(0.,cols[4],r[2])))
    g=internal_thermo(x,cols[1:3],z,(;energy,nn);neutral_reference=true)
    gas[1]=merge(gas[1],(;g.T,g.energy,g.pressure))
    cells[1]=Cell.at_temperature(x,g.T)
    grid=Transport.geometry(r,cells,model.ot,model.rad)
    dual=(grid.mass[1:end-1]+grid.mass[2:end])/2
    base=merge(model,grid,(;dual,enclosed=[0.;cumsum(grid.mass)]))
    base,(;gas,r,u,E,F,ir_lo)
end

function center_run(root,tables,out,count,limit,target,prior=nothing)
    a=origin_seed(root,tables)
    base,state=centered_cloud(a,count)
    m=CloudClock(base,base.mass)
    allowance=a.cfg.solver.h2_coupling_tol
    contract=a.contract
    contract["limit"]=limit
    contract["allowance"]=allowance
    contract["center"]=count
    for file in ("ion_chemical_clock","ion_cloud_center")
        contract["driver"][file]=Experiment.digest(joinpath(@__DIR__,file*".jl"))
    end
    attempt(stage,key,model,args...)=moving_attempt(stage,key,model.base,args...;allowance)
    run(dir,stop,point)=evolve_clock(m,state,a.cfg,a.data,contract,dir,stop,point;solve_trial=attempt)
    if isnothing(prior)
        ispath(out) && error("Output exists")
        first=out*".startup"
        run(first,a.dt,nothing)
        run(out,target,joinpath(first,"step-1","checkpoint"))
        for file in readdir(first)
            mv(joinpath(first,file),joinpath(out,file))
        end
        rm(first)
    else
        run(out,target,prior)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS) in (6,7) || error("Expected ORIGINAL TABLES NEW_OUT COUNT LIMIT TARGET [PRIOR]")
    center_run(ARGS[1:3]...,parse(Int,ARGS[4]),parse.(Float64,ARGS[5:6])...,ARGS[7:end]...)
end
