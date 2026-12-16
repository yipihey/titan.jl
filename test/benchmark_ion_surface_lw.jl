# Warm the same method once. Reverse order in the second pair to expose
# drift in elapsed time on a shared machine. Writes use a fresh directory.
include("ion_origin_lw.jl")

function benchmark_surface(root,tables,archive,out)
    a=origin_seed(root,tables)
    strict=joinpath(archive,"controls","strict-2")
    guarded=joinpath(archive,"ir2","step-1")
    dt=parse(Float64,split(readlines(joinpath(strict,"input.csv"))[2],',')[1])
    mkdir(out)
    for (key,reference) in (("warm",strict),("strict1",strict),("guarded1",guarded),
                            ("guarded2",guarded),("strict2",strict))
        path=joinpath(out,key)
        allowance=reference==strict ? 0. : a.cfg.solver.h2_coupling_tol
        test_interval(a,path,dt,allowance)
        files=sort(filter(!=("input.csv"),readdir(path)))
        @assert files==sort(filter(x->!(x in ("input.csv","clock.csv","checkpoint")),readdir(reference)))
        @assert all(read(joinpath(path,f))==read(joinpath(reference,f)) for f in files)
        println((;key,output_bytes=sum(f->filesize(joinpath(path,f)),files)))
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==4 || error("Expected ORIGINAL TABLES ARCHIVE NEW_OUT")
    benchmark_surface(ARGS...)
end
