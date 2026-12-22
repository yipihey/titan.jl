module IsotopeFluxTests
using Test, Titan, ForwardDiff, LinearAlgebra
using Titan.Composition: AA
using Titan.MeshMotion: vanleer_face
using Titan.Residuals: balanced_faces!, graded_face, EqLayout, idx_Y, build_old_stage
using Titan.NewtonKrylov: NKWorkspace, _row_weights, _apply_active_floor_projection!, _augment_active_floor_mask!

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

@testset "Residual and trial isotope rows use bounded material transport" begin
    r = [0.,1.,3.,7.]
    rc = [0.5,2.,5.]
    ws = (;rθ=r,rcθ=rc,ur=[0.,-1.,-1.,-1.],C_mix=[0.,2.,1.,0.])
    bc = Titan.Residuals.BoundarySpec(outer_kind=:inflow,Y_outer=[0.25])
    function row(q; balanced=nothing,lagrangian=false,mixing=true)
        face,mix = similar(q,4),similar(q,4)
        Titan.Residuals._isotope_row!(similar(q),face,mix,reshape(q,1,3),1,
                                      balanced,ws,bc,3,lagrangian,mixing)
        face,mix
    end
    q = [1.e-18,1.e-7,7.e-6]
    face,mix = row(q)
    @test face == [q[1],graded_face(q,r,rc,-1.,2,3),q[3],0.25]
    @test q[1] < face[2] < q[2]
    @test mix == [0.,-2*(q[2]-q[1]),-(q[3]-q[2]),0.]
    @test first(row(q;balanced=[0. 0.1 0.2])) == [q[1],0.1,0.2,0.25]
    @test first(row(q;lagrangian=true))[2:3] == [0.,0.]
    @test all(iszero,last(row(q;mixing=false)))
    @test ForwardDiff.gradient(x->first(row(x))[2],q) ==
          ForwardDiff.gradient(x->graded_face(x,r,rc,-1.,2,3),q)
end

@testset "Infall across the molecular maximum in Run 104" begin
    # Shells 32:34 of the last admissible state before step 2333.
    r = [3746756476434.5151,4851390489500.2031,6281697203873.3154,8133692772526.1338]
    rc = (r[1:end-1]+r[2:end])/2
    x = [0.99997397260092191,0.998013503168107,0.96298053094598002]
    @test vanleer_face(x,r,rc,-1.,2,3)>1
    face(q) = graded_face(q,r,rc,-1.,2,3)
    @test x[2]<face(x)<x[1]
    @test face(1 .- x) ≈ 1-face(x) atol=eps()
    @test face(x) == graded_face(reverse(x),-reverse(r),-reverse(rc),1.,3,3)
    @test all(isfinite,ForwardDiff.gradient(face,x))
end

@testset "Material advection across unequal shells during infall" begin
    # Inward flow, radius in cm. Reconstruct from the middle cell.
    # The EOS permits both signs of specific energy (step 998, face 15).
    r = [35798240552.326385,46352423716.009674,60018234170.13937,77713054552.90594]
    rc = (r[1:end-1]+r[2:end])/2
    energy = [1.555573997762727e10,-1.6994081404035784e10,-1.788764782676401e12]
    @test vanleer_face(energy,r,rc,-1.,2,3)>energy[1]
    face(q) = graded_face(q,r,rc,-1.,2,3)
    @test energy[2]<face(energy)<energy[1]
    @test face(energy) ≈ 1.4968543379974146e10
    @test all(isfinite,ForwardDiff.gradient(face,energy))

    # Trace helium-3 (step 1944, face 8). The weighted increment underflows,
    # so the representable face value equals the downstream abundance.
    r = [5866597885.009305,7596212180.872832,9835758411.921436,12735576789.347569]
    rc = (r[1:end-1]+r[2:end])/2
    he3 = [1.e-250,1.9200004010368923e-221,1.0000000082696295e-30]
    @test vanleer_face(he3,r,rc,-1.,2,3)<0
    @test face(he3)==he3[1]
    @test all(isfinite,ForwardDiff.gradient(face,he3))
end

@testset "Mass in the multicomponent isotope flux" begin
    r = [0.,1.,2.,4.,8.,16.]
    rc = (r[1:end-1].+r[2:end])./2
    n = length(rc)
    function evaluate(y,u)
        F = similar(y, length(AA), n)
        balanced_faces!(F,y,r,rc,u,n)[:,2:n]
    end
    for v in (-1.,1.)
        u = fill(v,n+1)
        # A varying composition with exactly constant total mass.
        P = zeros(length(AA),n)
        P[2,:] = [1.e-18,1.e-7,7.e-6,1.e-5,1.e-5]
        P[3,:] = [1.e-5,9.e-6,4.e-6,0.,3.e-6]
        P[4,:] .= 0.06
        P[1,:] = 1 .- vec(AA'*P)
        for Y in (P, P.*[1. 1.0003 1. 0.999 1.], reverse(P,dims=2),
                  fill(1.e-250,size(P)), P.*1.e-200, zeros(size(P)))
            F = evaluate(Y,u)
            for j in 2:n
                k = v>=0 ? j-1 : j
                for i in eachindex(AA)
                    lo,hi = minmax(Y[i,j-1],Y[i,j])
                    @test lo<=F[i,j-1]<=hi
                end
                # One spacing per isotope in each of the two sums.
                @test abs(dot(AA,F[:,j-1])-dot(AA,Y[:,k]))<=2length(AA)*eps(dot(AA,Y[:,k]))
            end
            @test all(isfinite,ForwardDiff.jacobian(y->evaluate(y,u),Y))
        end
        # Linear composition exchange, moving equal mass between p and d.
        function line(m)
            Y = zeros(typeof(m),length(AA),n)
            Y[1,:] = 1 .- m.*rc
            Y[2,:] = m.*rc./2
            evaluate(Y,u)
        end
        for j in 3:n-1
            @test line(1/32)[1,j-1]≈1-r[j]/32
            @test ForwardDiff.derivative(m->line(m)[1,j-1],1/32)≈-r[j]
        end
        # Exercise cross-species derivatives away from switching points.
        # The first two species both grow outwards and the third declines.
        # A change in the third gradient must reach the first two faces.
        function exchange(t)
            Y = zeros(typeof(t),length(AA),n)
            Y[1,:] = [0.1,0.2,0.33,0.5,0.7]
            Y[2,:] = [0.001,0.025,0.04,0.09,0.16]
            Y[3,:] = [0.1,0.09,0.08+t,0.04,0.01]
            evaluate(Y,u)[:,2]
        end
        # Centered differences have truncation O(h²) and rounding O(eps/h).
        h = cbrt(eps())*0.01
        analytic = ForwardDiff.derivative(exchange,0.)
        numeric = (exchange(h)-exchange(-h))/(2h)
        @test abs(analytic[1])>0
        @test analytic≈numeric rtol=sqrt(eps())
        @test dot(AA,analytic)≈(v<0 ? AA[3] : 0.) atol=length(AA)*eps()
    end
end

@testset "Trace isotope projection above the guard" begin
    (;st,cfg) = Titan.ABN02.production(:eulerian;nz=12)
    d = Titan.Config.config_to_dict(cfg)
    @test !haskey(d["hydro"],"balanced_isotope_flux")
    @test !haskey(d["solver"],"isotope_projection")
    d["hydro"]["balanced_isotope_flux"] = true
    d["solver"]["isotope_projection"] = "underflow"
    enabled = Titan.Config.config_from_dict(d)
    @test enabled != cfg
    @test config_from_toml(config_to_toml(enabled))==enabled
    d["solver"]["isotope_projection"] = "unknown"
    @test_throws ArgumentError Titan.Config.config_from_dict(d)
    d["solver"]["isotope_projection"] = "extended"
    d["microphysics"]["include_nucnet"] = false
    @test_throws ArgumentError Titan.Config.config_from_dict(d)
    L = EqLayout(enabled)
    idx = 2*L.neqn+idx_Y(L,2)
    for extended in (true,false), y in (1e-20,1e-250)
        st.Y_nuc[2,3] = y
        old = build_old_stage(st,enabled)
        w = _row_weights(st,L,1e-8)
        opts = (;old, w_row=w, row_mer=ones(length(w)), tol=1e-6,extended_isotopes=extended)
        nk = NKWorkspace(L.neqn,st.nz+1)
        for k in 1:nk.nb, i in 1:nk.neqn
            nk.E[3][i,i,k] = 1.
        end
        nk.R0[idx] = 100.
        @test Titan.BlockSolver.factorize!(nk.penta,nk.E)
        _apply_active_floor_projection!(nk,st,L,1e-250;opts...)
        @test nk.floor_mask[idx]==(extended || y==1e-250)
        fill!(nk.floor_mask,false)
        nk.δ[idx] = -100.
        _augment_active_floor_mask!(nk,st,L,1e-250;opts...)
        @test nk.floor_mask[idx]==(extended || y==1e-250)
    end
end
end
