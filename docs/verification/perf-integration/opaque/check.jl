# Load only the upstream line operator, with the same input extraction and tables.
include(abspath("scripts/compare_h2_sweeps.jl"))
Base.include(Reference,abspath(ARGS[1],"src","kinetics","H2Lines.jl"))
using Titan.MeshMotion: zone_volume

function audit(lines,lit,out,root,steps...)
    Threads.nthreads()==Experiment.BLAS.get_num_threads()==1 || error("Use one thread")
    tables = Experiment.H2Inputs.load(lit)
    mkdir(out)
    for step in parse.(Int,steps)
        source = inputs(root,step,tables,lit)
        x,s = source.x,source.spectrum
        code = Reference.H2Lines
        continuum = code.SpectralContinuum(s.χ,s.jν)
        preserved = isdefined(code,:_opaque_prefix)
        cut = preserved ? code._opaque_prefix(x.r,code._grid(x.T,x.u,2).widths,x.n[2],continuum,tables.model.transitions) :
                          code._find_opaque_core(x.r,x.T,x.n[2],continuum,tables.model.transitions)
        ref,fast = (runner(m,tables,source) for m in (Titan.H2Lines,code))
        solve = preserved ? () -> code.solve_h2_ali!(fast.ws,x.r,x.T,x.n...,continuum;
            u=x.u,T_cmb=x.T_cmb,tables,tol=1e-12,opaque_core=true) : fast.run
        n = length(x.T)
        volumes = [zone_volume(x.r[k],x.r[k+1],true) for k in 1:n]
        println((;step,cut))
        flush(stdout)
        for rep in 0:2
            if isodd(rep)
                b = @timed solve()
                a = @timed ref.run()
            else
                a = @timed ref.run()
                b = @timed solve()
            end
            @assert a.value.converged && b.value.converged
            for (name,ws,t) in (("full",ref.ws,a),(preserved ? "preserved" : "upstream",fast.ws,b))
                escape = last(ws.luminosity)
                net = sum(volumes .* ws.Λ_net)
                absorbed = sum(volumes .* ws.Λ_cont)
                gap = sum(volumes .* (ws.Λ_net .- ws.Λ_cont))-escape
                Experiment.append_row(joinpath(out,"timings.csv"),
                    (;step,cut,rep,name,t.time,t.bytes,t.value.niters,t.value.rays,t.value.bins,
                      escape,net,absorbed,gap,sha=source.sha))
            end
            if rep==0
                for k in 1:n
                    vals = (;step,cut,k,r=x.r[k+1],T=x.T[k],nH2=x.n[2][k],V=volumes[k],
                        net=ref.ws.Λ_net[k],fast_net=fast.ws.Λ_net[k],
                        absorbed=ref.ws.Λ_cont[k],fast_absorbed=fast.ws.Λ_cont[k],
                        L=ref.ws.luminosity[k+1],fast_L=fast.ws.luminosity[k+1],
                        dp=maximum(abs,ref.ws.pops[:,k]-fast.ws.pops[:,k]),
                        dJ=maximum(abs,ref.ws.Jbar[:,k]-fast.ws.Jbar[:,k]))
                    Experiment.append_row(joinpath(out,"shells.csv"),vals)
                end
            end
        end
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && audit(ARGS...)
