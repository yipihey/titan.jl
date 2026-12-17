# Isolated sensitivity test across the branch of the neutral HD exchange
# fit. No branch output or replacement coefficient is used for evolution.
include("native_cloud_lw.jl")
include("../scripts/verified_cloud.jl")
using LinearAlgebra: BLAS
import Titan.PrimordialNet as Net

function join_trial()
    file=joinpath(pkgdir(Titan),"src/kinetics/PrimordialNet.jl")
    @assert Experiment.digest(file)=="8776dc9d64be53eba16cf238ca2cc9ebe794b7d1ea94324a20efc04c135a2f12"
    src=read(file,String)
    firstline=first(findfirst("@inline function hd_k54(T)",src))
    lastline=last(findnext("\nend\n",src,firstline))
    # Hold the low branch fixed. Normalize the high branch at the
    # join solely to distinguish a jump from a change in derivative.
    lo=Net.hd_k54(2000.)
    hi=3.17e-10 * exp(-5207.0 / 2000.)
    scale=lo/hi
    println((;lo,hi,scale))
    marker="return 3.17e-10 * exp(-5207.0 / T)"
    body=src[firstline:lastline]
    @assert count(marker,body)==1
    Base.include_string(Net,replace(body,marker=>"return $scale * (3.17e-10 * exp(-5207.0 / T))"),file)
end

arm,root,lit,out=ARGS
@assert Threads.nthreads()==BLAS.get_num_threads()==1 && arm in ("control","joined")
verify_cloud_inputs(root,joinpath(root,"pin","prefix.sha256"),449,450)
arm=="joined" && join_trial()
Base.invokelatest(replay,root,lit,out,"step","450")
