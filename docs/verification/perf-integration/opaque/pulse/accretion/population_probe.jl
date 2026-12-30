# Read-only endpoint diagnostic. Never use these fields as a restart.
using Titan
using Titan.Trbdf2: H2Coupling, check_h2_mode, _line_snapshot, _transfer!
using Titan.Residuals: build_old_stage
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include(joinpath(pkgdir(Titan),"scripts","replay_tables.jl"))

function compare_populations(root,lit,out)
    @assert Threads.nthreads()==Experiment.BLAS.get_num_threads()==1
    bd=joinpath(root,"boundary.toml")
    @assert Experiment.digest(bd)=="0d9e66f2955b3e83e5295dae60440ca19164aef7201ddc50b7ecae684df9d046"
    bc=Experiment.read_boundary(bd)
    tables=replay_tables(lit,root)
    ispath(out) && error("choose a new CSV file")
    for step in (5309,5319,5325)
        file=joinpath(root,"ck","ck_"*lpad(string(step),9,'0')*".h5")
        st,cfg=load_checkpoint(file)
        L=Experiment.check_layout(st,cfg)
        lines=H2Coupling(tables,st.nz)
        check_h2_mode(st,cfg,lines)
        old=build_old_stage(st,cfg;ir_snapshot=true)
        snapshot=_line_snapshot(st,old,cfg,bc,L,st.dt_next,1.,nothing)
        _transfer!(lines,snapshot,cfg,bc)
        pops=lines.ws.pops
        @assert all(isfinite,pops) && size(pops,2)==st.nz
        delta=abs.(pops.-st.h2_pops)
        largest,idx=findmax(delta)
        level,shell=Tuple(idx)
        row=(;step,sha=Experiment.digest(file),total=length(delta),changed=count(!iszero,delta),
             largest,level,shell,saved=st.h2_pops[idx],recomputed=pops[idx],
             max_shell_l1=maximum(sum(delta;dims=1)))
        Experiment.append_row(out,row)
        println(row);flush(stdout)
    end
end
compare_populations(ARGS...)
