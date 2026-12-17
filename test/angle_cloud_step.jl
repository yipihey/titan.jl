# Independent scientific replays in a solver checkout with native LW response.
# A bare step number caps the proposal at the original accepted duration.
# "free-N" starts at the same checkpoint with the original proposal intact.
using Titan
using LinearAlgebra: BLAS
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))

function compare_cloud(root,lit,out,steps...)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    rows=readlines(joinpath(root,"solver.csv"))
    fields=split(first(rows),",")
    records=[Dict(zip(fields,split(row,","))) for row in rows[2:end]]
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    tables=Experiment.H2Inputs.load(lit)
    Experiment.CIAInputs.prepare(lit,cfg,tables)
    @assert !cfg.solver.precond_lw
    options=Titan.Config.config_to_dict(cfg)
    options["solver"]["precond_lw"]=true
    trial=Titan.Config.config_from_dict(options)
    @assert Titan.Config.config_to_dict(trial)==options
    mkdir(out)
    for (i,label) in enumerate(steps)
        free=startswith(label,"free-")
        k=parse(Int,free ? label[6:end] : label)
        ref=only(r for r in records if r["step"]==string(k))
        dt=free ? Inf : parse(Float64,ref["dt_s"])
        dir=mkdir(joinpath(out,string(i,"-",label)))
        mkdir(joinpath(dir,"ck"))
        st,base=Experiment.load_checkpoint(joinpath(root,"ck","ck_"*lpad(string(k-1),9,'0')*".h5"))
        @assert base==cfg && st.step==k-1
        prob=(;st,cfg=trial,bc)
        lines=Experiment.H2Coupling(tables,st.nz)
        Experiment.initialize(dir,prob)
        Experiment.run(dir,prob,1,5400.,1,1,3.15576e14;lines,dt_cap=dt)
    end
end

compare_cloud(ARGS...)
