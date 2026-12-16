# Sample allocations separately so stack collection cannot bias the timings.
using Profile
include("ion_origin_lw.jl")

function site(a)
    for frame in a.stacktrace
        path=String(frame.file)
        any(occursin(dir,path) for dir in ("/scripts/","/src/","/test/")) || continue
        occursin("/.julia/",path) && continue
        return string(basename(path),":",frame.line," ",frame.func)
    end
    "outside"
end

function profile_surface(root,tables,out,dt)
    a=origin_seed(root,tables)
    mkdir(out)
    run(key)=test_interval(a,joinpath(out,key),dt,a.cfg.solver.h2_coupling_tol)
    run("warm")
    Profile.Allocs.clear()
    Profile.Allocs.@profile sample_rate=0.002 run("sample")
    data=Profile.Allocs.fetch()
    totals=Dict{String,Tuple{Int,Int}}()
    for allocation in data.allocs
        key=site(allocation)
        n,bytes=get(totals,key,(0,0))
        totals[key]=(n+1,bytes+allocation.size)
    end
    open(joinpath(out,"allocation.tsv"),"w") do f
        println(f,"site\tsamples\tbytes")
        for (where,(n,size)) in sort(collect(totals),by=x->(-last(x)[2],first(x)))
            println(f,where,'\t',n,'\t',size)
        end
    end
    for name in readdir(joinpath(out,"warm"))
        @assert read(joinpath(out,"warm",name))==read(joinpath(out,"sample",name))
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==4 || error("Expected ORIGINAL TABLES NEW_OUT DT")
    profile_surface(ARGS[1:3]...,parse(Float64,ARGS[4]))
end
