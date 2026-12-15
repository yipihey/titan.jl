# Fresh process recovery for a projected history. Merging can couple
# otherwise separate strips. A whole interval longer than the diameter
# flushes all old pieces *before* the next spatial projection.
include("../scripts/cloud_ir_memory.jl")
using Test

function recover(source,dir,out,mode)
    ispath(out) && error("Need a fresh output")
    mode in ("full","restart") || error("Need full or restart")
    data=h5open(read,source)
    baseline=h5open(read,joinpath(dir,"result.h5"))
    capacity=baseline["capacity"]
    @test data["format"]=="titan-endpoint-ir-v1" && capacity==128
    r,h=data["r_cm"],data["cdt_cm"]
    @test baseline["r_cm"]==r && baseline["cdt_cm"]==h
    bath=data["bath_erg_cm3"]
    geo=Rays.geometry(r)
    g=geo.disk
    pressure=CT.Pressure(geo)
    a,b=CT.Field(g),CT.Field(g)
    # Restart at the last accepted step before the drop at step 741.
    target=2*740
    flush=findlast(>(2last(r)),view(h,1:target))
    @test !isnothing(flush) && flush>1
    start=mode=="full" ? 1 : flush
    for i in start:length(h)
        step=cld(i,2)
        χ,q=view(data["chi_cm_inv"],:,step),view(data["emit_erg_cm4"],:,step)
        CT.advance!(b,a,g,χ,q,h[i],bath;pressure,projection=Val(:moment))
        CT.reduce_history!(b,capacity)
        if i>=target
            @test isequal(b.energy,baseline["energy"][:,i])
            @test isequal(pressure.terminal,baseline["pressure"][:,i])
            @test isequal(b.average,baseline["average"][:,i])
            @test isequal(pressure.average,baseline["pressure_average"][:,i])
            @test isequal(b.power_c[2:end],baseline["power_c"][:,i])
            if i in (target,target+1,length(h))
                Experiment.append_row(out,(;i,flush,state=state_hash(b),transport=transport_hash(b),
                    pressure=fingerprint(pressure.terminal,pressure.average)))
            end
        end
        a,b=b,a
    end
end

@testset "Recovered bounded state at 740 and continuation through 759" begin
    recover(ARGS...)
end
