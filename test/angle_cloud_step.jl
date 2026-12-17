# Independent scientific replays in a solver checkout with native LW response.
# A bare step number caps the proposal at the original accepted duration.
# "free-N" starts at the same checkpoint with the original proposal intact.
# "split-N-M" caps M consecutive steps at one Mth of the proposal.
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
        parts=split(label,'-')
        split_step=first(parts)=="split"
        free=first(parts)=="free"
        @assert length(parts)==(split_step ? 3 : free ? 2 : 1)
        count=split_step ? parse(Int,parts[3]) : 1
        @assert count>0
        k=parse(Int,parts[free || split_step ? 2 : 1])
        ref=only(r for r in records if r["step"]==string(k))
        dir=mkdir(joinpath(out,string(i,"-",label)))
        mkdir(joinpath(dir,"ck"))
        st,base=Experiment.load_checkpoint(joinpath(root,"ck","ck_"*lpad(string(k-1),9,'0')*".h5"))
        @assert base==cfg && st.step==k-1
        dt=split_step ? st.dt_next/count : free ? Inf : parse(Float64,ref["dt_s"])
        prob=(;st,cfg=trial,bc)
        lines=Experiment.H2Coupling(tables,st.nz)
        Experiment.initialize(dir,prob)
        Experiment.run(dir,prob,count,5400.,1,1,3.15576e14;lines,dt_cap=dt)
        @assert st.step==k-1+count
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && compare_cloud(ARGS...)
