# Compare the updated gas solver with and without the HD fit change.
# Install the older function only in this process. All other solver source
# comes from the same precompiled project and inputs.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
include("../scripts/cloud_error_terms.jl")
using LinearAlgebra: BLAS

function original_hd!()
    root=pkgdir(Titan)
    rev="5cca66b4375fc5eb9ce5d0da346754240602c9fc"
    file="src/kinetics/PrimordialNet.jl"
    before=read(`git -C $root show $(rev*":"*file)`,String)
    current=read(joinpath(root,file),String)
    @assert bytes2hex(sha256(before))=="8776dc9d64be53eba16cf238ca2cc9ebe794b7d1ea94324a20efc04c135a2f12"
    @assert bytes2hex(sha256(current))=="a7f9d9e052770017aef2b87ee177415efe5935efee48eb1b8ead4cff19d07898"
    function body(src)
        k=first(findfirst("@inline function hd_k54(T)",src))
        src[k:last(findnext("\nend\n",src,k))]
    end
    @assert replace(body(current),"pval(T) <= HD_K54_JOIN_K"=>"pval(T) <= 2000.0")==body(before)
    Base.include_string(Titan.PrimordialNet,body(before),rev*":"*file)
end

function trace_step(lit,root,out,number,parts)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    n=parse(Int,number)
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    s=archived_cloud_state(root,cfg,n)
    stop=archived_cloud_state(root,cfg,n+2)
    goals=[Titan.State.clock_after(_clock(s)...,s.dt_next*(j/parts)) for j=1:parts]
    @assert last(goals)==_clock(stop)
    mkdir(out)
    empty!(history)
    advance_window(lit,root,out,s,cfg,bc,goals,j->false;balanced=true)
    @assert _clock(s)==_clock(stop)
    for r in history
        Experiment.append_row(joinpath(out,"errors.csv"),r)
    end
end

@assert Base.isprecompiled(Base.PkgId(Titan))
lit,root,dir,number,mode=ARGS
@assert mode in ("current","original")
if mode=="original"
    original_hd!()
end
install_error_trace()
mkdir(dir)
for parts in (mode=="current" ? (1,) : (1,2))
    Base.invokelatest(trace_step,lit,root,joinpath(dir,string(parts)),number,parts)
end
