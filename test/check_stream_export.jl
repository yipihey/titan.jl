# Exercise the analysis reader against the original self-contained bundles.
using Titan, Test, LinearAlgebra
include(joinpath(pkgdir(Titan),"scripts","stream_replay.jl"))
const SR=StreamReplay
const root=joinpath(@__DIR__,"../docs/verification/z19-ion-secant/characteristics/coupled/restart")
const mixed=joinpath(root,"transition/mixed")
const cases=(
    (230,"through230","47f28a4151c9428b01c0122694e808020d78a4ead50fab615e5274dcb7f08611"),
    (234,"leg","4cb401a8a8f0039ac4c707bac44aff85903abaadbdac8e0b0d7b08f96f324823"),
    (260,"early260/leg","52cdc02de09535323993f618cb698393df87c43be85658dc9a315f04ecbfc65a"),
    (292,"early292/leg","8ea244c7378733a3cdc84087522a03793895b628721f4b3175072be65b84be9c"))

function verify(path,step,digest,dir)
    @test_throws ErrorException SR.load(path;expected="unrelated")
    run=SR.load(path;expected=digest)
    @test run.st.step==step
    @test run.metadata["format"]==(step==230 ? SR.STREAM : SR.MIXED)
    for k in (1,14,28,100)
        open(joinpath(dir,"$step-$k.csv"),"w") do output
            SR.shell_csv(output,run,k)
        end
        println(join((step,k,digest,run.st.time,run.st.time_lo,run.slabs,
                      length(run.field.pieces),run.bath,run.field.energy[k],SR.angular_digest(run.field)),','))
    end
end
@assert Threads.nthreads()==BLAS.get_num_threads()==1
output=mkdir(only(ARGS))
open(joinpath(output,"fields.csv"),"w") do io
    redirect_stdout(io) do
        println("step,shell,sha256,time_s,time_lo_s,slabs,pieces,bath,excess,angular")
        for (k,leg,digest) in cases
            folder=joinpath(k==230 ? root : mixed,leg,"checkpoint-$k")
            verify(folder,k,digest,output)
        end
    end
end
