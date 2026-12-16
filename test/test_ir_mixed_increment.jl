using Test, ForwardDiff
import Titan
import Titan.TimeRays as Rays
using Titan.Trbdf2: B_BDF
include("../scripts/ir_characteristics.jl")
const CT=Characteristics
include("../scripts/ir_mixed_increment.jl")

function integrated(f)
    n=length(f.energy)
    out=zeros(n)
    first=id=0
    for j in 1:n, order in (n:-1:j,j:n), k in order
        id+=1
        last=CT.origin
        for l in first+1:f.ends[id]
            p=f.pieces[l]
            out[k]+=f.grid.area[j]*p.mean*CT.span(p.stop,last)
            last=p.stop
        end
        first=f.ends[id]
    end
    out./f.grid.volume
end

@testset "Mixed endpoint redistribution" begin
    disk=Rays.disk([0.,0.1,0.5,1.,2.])
    original,raw=CT.Field(disk),CT.Field(disk)
    bath=1.
    CT.advance!(raw,original,disk,[1.,3.,1.,0.],[1.,0.5,0.,0.],0.25,bath;projection=Val(:moment))
    @test integrated(raw)≈raw.energy rtol=32eps()
    @test project_increment!(raw,zeros(4),bath)
    for shifts in ([0.05,-0.12,0.,0.1],[0.,0.,0.,-0.99])
        new=deepcopy(raw)
        @test project_increment!(new,shifts,bath)
        @test new.energy==raw.energy.+shifts
        @test integrated(new)≈new.energy rtol=32eps()
        @test new.average==raw.average && new.power_c==raw.power_c && new.ends==raw.ends
        first=id=0
        for j in 1:4, order in (4:-1:j,j:4), k in order
            id+=1
            for l in first+1:raw.ends[id]
                p,q=raw.pieces[l],new.pieces[l]
                @test p.stop==q.stop
                for s in (-1,1)
                    @test bath+q.mean+s*q.half>=0
                    @test (bath+p.mean+s*p.half)/(bath+raw.energy[k])≈
                          (bath+q.mean+s*q.half)/(bath+new.energy[k]) atol=128eps()
                end
            end
            first=raw.ends[id]
        end
    end
    invalid=deepcopy(raw)
    @test !project_increment!(invalid,[0.1,0.,0.,-2.],bath)
    @test invalid.energy==raw.energy && invalid.pieces==raw.pieces
    @test_throws DimensionMismatch project_increment!(invalid,[0.],bath)
end

@testset "Implicit mean responds only to this interval" begin
    for t in (0.,0.01,0.5,1.,30.,1e4), forcing in (-1.,0.,1.), scatter in (-1e-5,0.,1e-5)
        w,v,_=ray_weights(t)
        dr=0.125
        residual(x)=x-dr+scatter+t*interval_increment(t,x,dr,scatter)-forcing
        slope=ForwardDiff.derivative(residual,0.)
        ds=-residual(0.)/slope
        @test slope≈1/w rtol=16eps()
        @test ds-dr+scatter≈w*forcing atol=8eps()
        @test interval_increment(t,ds,dr,scatter)≈v*forcing atol=8eps()
    end
end
