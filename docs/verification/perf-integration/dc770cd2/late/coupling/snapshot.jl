# Compare the first attempted advance after the same scheduled output.
include(abspath("scripts/graded_line_interval.jl"))
function first_check(lit,root,out,limit=nothing)
    path = joinpath(root,"ck","ck_000004463.h5")
    @assert Experiment.digest(path)=="ca29db8555dd7608b0c96695de38d48ee50abe3c03d8e29e0d917b6167455c56"
    st,cfg = load_checkpoint(path)
    input = Experiment.restore(root)
    @assert cfg==input.cfg && st.step==4463
    replay_tables(lit,cfg)
    L = Experiment.check_layout(st,cfg)
    old = Titan.Residuals.build_old_stage(st,cfg)
    dt = (2-sqrt(2.))*st.dt_next
    sink = Titan.Trbdf2._line_snapshot(st,old,cfg,input.bc,L,dt,0.5,nothing)
    println(keys(sink))
    open(out,"w") do io
        println(io,"name,k,g,value")
        for (name,val) in sort!(collect(sink);by=first)
            val isa AbstractArray{Float64} || continue
            if name==:residual
                val=reshape(val,L.neqn,:)
            end
            ndims(val)==1 && (val=reshape(val,1,:))
            ndims(val)==2 && size(val,2)>=st.nz || continue
            for k in 1:st.nz,g in axes(val,1)
                println(io,name,",",k,",",g,",",val[g,k])
            end
        end
    end
end
first_check(ARGS...)
