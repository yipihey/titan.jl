# Standalone offline replay of two Run 56 intervals. Add a read-only
# observation before the accepted Newton iterate is copied. The method
# replacement is local to this Julia process, never a solver tree edit.
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use a fresh Julia process")
include("cloud_saved_stages.jl")
using SHA: sha256

const trace_rows = NamedTuple[]
const trace_step = Ref(0)

function observe_update(st,trial,nk,L,dt,theta,it,alpha,tr_ls,scale,weight)
    for shell in (95,96)
        idx = (shell-1)*L.neqn + L.iE0 + 1
        E = st.E[1,shell]
        width = eps(E)
        row = (;step=trace_step[],shell,dt,theta,it,alpha,tr_ls,E,
               raw=nk.gdir[idx]*E/width, mapped=nk.δ[idx]*alpha*E/width,
               actual=(trial.E[1,shell]-E)/width, mask=nk.floor_mask[idx],
               residual=nk.R_try[idx], scale=scale[idx],weight=weight[idx])
        all(isfinite,values(row)) || error("Invalid trace")
        push!(trace_rows,row)
    end
end

function instrument()
    path = joinpath(dirname(pathof(Titan)),"solver","NewtonKrylov.jl")
    source = read(path,String)
    bytes2hex(sha256(source))=="a2e9aec31e5c1e65b390e36818f831e0a4314c5ec0bc4628e7d27340d01f7605" ||
        error("Need the original Run 56 Newton solver")
    body = join(split(source,'\n')[288:1174],"\n")
    before = "copyto!(st, st_try)"
    observe = "Main.observe_update(st,st_try,nk,L,dt,θ,it,α,tr_ls,row_mer,w_row)"
    code = replace(body,before=>observe*"\n                    "*before;count=1)
    code != body || error("Missing observation site")
    Base.include_string(Titan.NewtonKrylov,code,path)
end

function trace_intervals(lit,root,pin,out)
    inputs = [239,240,243,244]
    verify_cloud_inputs(root,pin,inputs)
    tables = replay_tables(lit,root)
    mkdir(out)
    for step in (240,244)
        trace_step[] = step
        refine_cloud_step(tables,root,joinpath(out,string(step)),step,[1];save_stage=true)
    end
    verify_cloud_inputs(root,pin,inputs)
    for row in trace_rows
        Experiment.append_row(joinpath(out,"updates.csv"),row)
    end
end

instrument()
trace_intervals(ARGS...)
