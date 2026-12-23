# Keep the original Run 108 iteration and change only the first ALI sweep.
module Column
include("graded_column_predictor.jl")
end
include("graded_line_interval.jl")
using Titan.H2Lines: H2ALIWorkspace, SpectralContinuum
using Titan.H2Levels: H2Tables
import Titan.H2Lines: material_field!

const cut = Ref(0.)
const calls = NamedTuple{(:full,:skipped,:fallback,:elapsed),Tuple{Int,Int,Bool,Float64}}[]

function material_field!(ws::H2ALIWorkspace,tables::H2Tables,r,ρ,T,nH,nH2,nHe,nHp,ne,
                         spectrum::SpectralContinuum;kwargs...)
    sig = Tuple{H2ALIWorkspace,H2Tables,Vararg{Any,9}}
    solve() = invoke(material_field!,sig,ws,tables,r,ρ,T,nH,nH2,nHe,nHp,ne,spectrum;kwargs...)
    Column.full[] = Column.skipped[] = 0
    Column.threshold[] = cut[]
    Column.elapsed[] = 0.
    fallback = false
    field = try
        solve()
    catch e
        e isa Column.Unchecked || rethrow()
        fallback = true
        solve()
    end
    Column.full[]>0 && Column.threshold[]==0 || error("Missing full verification")
    push!(calls,(;full=Column.full[],skipped=Column.skipped[],fallback,elapsed=Column.elapsed[]))
    field
end

function monitor_column(active,out)
    cut[] = active ? 1e-4 : 0.
    empty!(calls)
    function record(row,bytes)
        length(calls)==row.transfers>0 || error("Untracked transfer")
        for (i,c) in enumerate(calls)
            Experiment.append_row(joinpath(out,"calls.csv"),(;row.label,row.step,i,cut=cut[],c...))
        end
        empty!(calls)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    lit,root,out,start,count = ARGS
    Threads.nthreads()==1 && Experiment.BLAS.get_num_threads()==1 || error("One thread required")
    line_interval(lit,root,out,start,"adaptive",count;backend=monitor_column,original_iteration=true)
end
