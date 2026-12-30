# Use the original checkpoint and identical input rays for each implementation.
include("frozen_ir.jl")
for (name,path) in zip((:BinaryTie,:ContinuousTie),ARGS[3:4])
    @eval module $name
        using Titan.Residuals: C_LIGHT,TimeRays,value,vefq,flux_tie_weight,
            _radiation_face_energy,_thin_work_pressure,_work_pressure
        include($path)
    end
end

function sample(fn,s,h,seed,exits)
    (;w,geo,bath,chi,edge,cfg)=s
    out=deepcopy(seed)
    Rays.factors!(view(w.f_edd,1,:),geo,out,bath)
    tm=@timed fn(w,geo,out,exits,bath,h,chi,edge,cfg)
    @assert tm.value.valid
    (;out,link=tm.value,time=tm.time,bytes=tm.bytes)
end

function measure(root,lit)
    @assert Threads.nthreads()==Experiment.BLAS.get_num_threads()==1
    s=snapshot(root,lit)
    g=s.geo.disk
    functions=(BinaryTie._match_ir!,ContinuousTie._match_ir!,Res._match_ir!)
    println("dt_s,method,median_s,bytes")
    for dt in (2.5222503537796226,5182.14917544759)
        h=C_LIGHT*(GAMMA/2)*dt
        seed=Rays.field(g,similar(s.start))
        exits=similar(seed.outward)
        Rays.advance!(seed,Rays.field(g,s.start),g,s.chi,s.emit,h,0.;exits,profile_bath=s.bath)
        run(fn)=sample(fn,s,h,seed,exits)
        trials=map(run,functions)
        a,b=trials[2:3]
        @assert isequal(a.link,b.link)
        @assert all(k->isequal(getfield(a.out,k),getfield(b.out,k)),fieldnames(typeof(a.out)))
        times=[Float64[] for f in functions]
        for repeat in 1:51, j in 1:3
            i=mod1(repeat+j,3)
            t=run(functions[i])
            push!(times[i],t.time)
        end
        for (i,label) in enumerate(("binary","continuous","hoisted"))
            println(join((dt,label,sort(times[i])[26],trials[i].bytes),','))
        end
    end
end
measure(ARGS[1:2]...)
