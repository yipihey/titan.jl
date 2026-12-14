# Compare full-row least squares with and without a cost for relative
# energy changes. Each proposal starts at the same archived iterate.
# Neither proposal is used to advance the state.
include("cloud_krylov_projection.jl")

function inspect_directions(st,old,nk,cfg,bc,L,args...)
    folder = dirname(tracefile[])
    for (name,indices) in (("original",nothing),("energy",energy_rows(L,st.nz)))
        probe(st,old,nk,cfg,bc,L,args...;indices,logfile=joinpath(folder,name*".csv"),inspect=true)
    end
    nothing
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)>=6 || error("Expected TABLES RUN PIN OUTPUT TARGET_S ANCHOR...")
    tables,root,pin,out,target = ARGS[1:5]
    BLAS.get_num_threads()==Threads.nthreads()==1 || error("Use one thread")
    hook = """Main.inspect_directions(st,old,nk,cfg,bc,L,sc_it,dt,θ,it,δ_zero,trace_x_weight,
                    underflow_guard,u_grid_prescribed,tpre_it,row_mer,w_row,merit0)"""
    install_probe(root;rescue=hook)
    mkdir(out)
    for k in parse.(Int,ARGS[6:end])
        solve_number[] = 0
        Base.invokelatest(trace_step,tables,root,pin,joinpath(out,string(k)),k,parse(Float64,target),true)
    end
end
