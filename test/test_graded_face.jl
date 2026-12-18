using Test, Titan, ForwardDiff
using Titan.MeshMotion: vanleer_face
include("graded_face.jl")

@testset "Graded van Leer flux" begin
    for r in ([0.,1.,2.,3.,4.,5.],[0.,1.,1.125,5.,6.,9.],[0.,2.,4.,8.,16.,32.])
        rc = (r[1:end-1]+r[2:end])/2
        n = length(rc)
        for v in (-1.,1.), j in 2:n
            k = v>0 ? j-1 : j
            for scale in (1e-250,1.,1e225)
                for profile in ([1.,1.,1.,1.,1.],[1.,4.,2.,0.,1.],[8.,6.,5.,3.,1.],
                                [0.,1e-11,1.,100.,200.],[-1.,-0.9,0.,8.,20.])
                    q = scale.*profile
                    face(x) = graded_face(x,r,rc,v,j,n)
                    f = face(q)
                    lo,hi = minmax(q[j],q[j-1])
                    @test lo<=f<=hi
                    @test all(isfinite,ForwardDiff.gradient(face,q))
                    if k in (1,n)
                        @test f==q[k]
                    end
                    if r[3]==2.
                        # Same harmonic mean on equal cells. Compare on
                        # the local stencil scale for near-zero faces.
                        @test abs(f-vanleer_face(q,r,rc,v,j,n))<=8eps(max(abs(lo),abs(hi)))
                    end
                end
            end
            k in (1,n) && continue
            # Linear interpolation and derivative along linear states.
            line(m) = graded_face(m.*rc .+ 1,r,rc,v,j,n)
            for m in (-2.,2.)
                @test abs(line(m)-(m*r[j]+1))<=8eps(abs(m)*r[j]+1)
                @test abs(ForwardDiff.derivative(line,m)-r[j])<=8eps(r[j])
            end
        end
    end
    # A steep rising profile on a mesh expanding outwards. For
    # inward velocity the old slope gives a negative face abundance.
    r = [0.,1.,3.,7.]
    rc = [0.5,2.,5.]
    q = [1.e-18,1.e-7,7.e-6]
    @test vanleer_face(q,r,rc,-1.,2,3)<0
    @test q[1]<graded_face(q,r,rc,-1.,2,3)<q[2]
    @test graded_face(reverse(q),-reverse(r),-reverse(rc),1.,3,3)==graded_face(q,r,rc,-1.,2,3)
end
