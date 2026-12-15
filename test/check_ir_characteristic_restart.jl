# Test lossless recovery of the prescribed angular state in a new process.
include("../scripts/cloud_ir_characteristics.jl")
using Test

function restart(dir,out)
    ispath(out) && error("Need fresh output")
    open(joinpath(dir,"hashes.csv")) do io
        fields=columns(io)
        for bins in (1,2)
            h5open(joinpath(dir,"sources-$bins.h5"),"r") do f
                @test read(f,"format")=="titan-prescribed-ir-v1"
                r=read(f,"r_cm")
                g=Rays.disk(r)
                bath=read(f,"bath_erg_cm3")
                for _ in 1:2
                    expected=split(readline(io),',')
                    @test parse(Int,expected[fields[:bins]])==bins
                    stage=parse(Int,expected[fields[:stage]])
                    durations=f["cdt_cm"][1:stage]
                    # Only a strict diameter crossing removes all prior
                    # profiles. Steps are whole and ordered, in c*time.
                    start=stage
                    elapsed=BigFloat(durations[start])
                    while start>1 && elapsed<=2*last(r)
                        start-=1
                        elapsed+=durations[start]
                    end
                    old,current=CT.Field(g),CT.Field(g)
                    function sweep!(i)
                        CT.advance!(current,old,g,f["chi_cm_inv"][:,i],
                                    f["emit_erg_cm4"][:,i],durations[i],bath)
                        old,current=current,old
                    end
                    for i in start:stage
                        sweep!(i)
                    end
                    @test state_hash(old)==expected[fields[:state]]
                    # The last interval may still contain light that
                    # exited before the restart clock. Verify powers
                    # and space-time moments on the NEXT interval.
                    bytes=(stage-start+1)*(2length(g.volume)+1)*sizeof(Float64)
                    live=sizeof(old.pieces)+sizeof(old.ends)
                    after=split(readline(io),',')
                    @test parse(Int,after[fields[:bins]])==bins
                    @test parse(Int,after[fields[:stage]])==stage+1
                    push!(durations,f["cdt_cm"][stage+1])
                    sweep!(stage+1)
                    @test state_hash(old)==after[fields[:state]]
                    @test transport_hash(old)==after[fields[:transport]]
                    Experiment.append_row(out,(;bins,stage,start,bytes,live))
                end
            end
        end
        @test eof(io)
    end
end

@testset "Restore the angular profile from emission and extinction" begin
    restart(ARGS...)
end
