# Offline only. Intercept the two views used in 84fb7239's recursive outer solve.
include("check.jl")
import .Reference.H2Lines: _grid, _rays, _Ray

const same_frequency = Ref(false)
const same_angles = Ref(false)

function _grid(T::SubArray,u::SubArray,samples)
    same_frequency[] || return invoke(_grid,Tuple{Any,Any,Any},T,u,samples)
    all = _grid(parent(T),parent(u),samples)
    shells = only(parentindices(T))
    @assert last(shells)==length(parent(T))
    (;all...,widths=all.widths[shells])
end

function _rays(r::SubArray,u::SubArray,order)
    same_angles[] || return invoke(_rays,Tuple{Any,Any,Any},r,u,order)
    edges = only(parentindices(r))
    @assert last(edges)==length(parent(r))
    cut = first(edges)-1
    [_Ray(max(1,ray.first-cut),ray.area,ray.path[cut+1:end],ray.shift[cut+1:end])
     for ray in _rays(parent(r),parent(u),order)]
end

function variants(lines,lit,out,root,steps...)
    Threads.nthreads()==Experiment.BLAS.get_num_threads()==1 || error("Use one thread")
    tables = Experiment.H2Inputs.load(lit)
    mkdir(out)
    for step in parse.(Int,steps)
        src = inputs(root,step,tables,lit)
        fast = runner(Reference.H2Lines,tables,src)
        for (frequency,angles) in ((false,false),(true,false),(false,true),(true,true))
            same_frequency[]=frequency
            same_angles[]=angles
            t = @timed fast.run()
            @assert t.value.converged
            ws = fast.ws
            id = (;step,frequency,angles)
            Experiment.append_row(joinpath(out,"work.csv"),
                (;id...,t.time,t.compile_time,t.bytes,t.value.rays,t.value.bins,t.value.niters,sha=src.sha))
            for k in 1:ws.nz
                Experiment.append_row(joinpath(out,"values.csv"),
                    (;id...,k,net=ws.Λ_net[k],absorbed=ws.Λ_cont[k],L=ws.luminosity[k+1]))
            end
            println((;id...,t.value...))
            flush(stdout)
        end
    end
end
variants(ARGS...)
