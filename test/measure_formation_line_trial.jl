# Reassemble with the same experimental source arithmetic in a fresh process.
include("measure_formation_controller.jl")
include("line_rate_candidate.jl")

function reassemble(lit,root,trial,out,control)
    mid = Float64[]
    function record(n,i,j,st,L,sink)
        if j==1
            @assert isempty(mid)
            append!(mid,sink[:residual])
        else
            rows = (;midpoint_rows=mid,endpoint_rows=sink[:residual])
            res = (;ok=true,mode=:trbdf2,dt_used=st.dt)
            budget = Experiment.radiation_budget(st,L,rows,res)
            Experiment.append_row(joinpath(out,"radiation$n.csv"),budget)
            empty!(mid)
        end
    end
    measure_controller(lit,root,trial,out;control,record)
    for n in (1,2,4)
        @assert read(joinpath(out,"radiation$n.csv"))==read(joinpath(trial,"n$n","radiation.csv"))
    end
end

@assert Threads.nthreads()==BLAS.get_num_threads()==1
install_products()
observe_energy(extra=[tail_edit()])
Base.invokelatest(reassemble,ARGS...)
