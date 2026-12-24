include(abspath("scripts/graded_line_interval.jl"))
lit,root,out = ARGS
tables = replay_tables(lit,root)
latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
start,c0=load_checkpoint(joinpath(root,"ck","ck_000001091.h5"))
finish,c1=load_checkpoint(joinpath(root,"ck","ck_000001092.h5"))
@assert cfg==c0==c1 && finish.time_lo==0
mkdir(out)
for factor in (0.1,0.01)
    d = Titan.Config.config_to_dict(cfg)
    d["solver"]["newton_tol"] *= factor
    trial = Titan.Config.config_from_dict(d)
    @assert Titan.Config.config_to_dict(trial)==d
    st = evolve_interval(tables,trial,bc,start,finish.time,out,string(factor),nothing)
    @assert st.step==finish.step
    save_checkpoint(joinpath(out,"factor-$factor.h5"),st,trial)
end
