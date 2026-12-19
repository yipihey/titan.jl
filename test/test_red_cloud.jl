using Titan, Test
using Titan.Constants: M_SUN, PC_CM, A_RAD

@testset "Red dotted ABN02 inflow" begin
    make(m; nz=200) = Titan.ABN02.production(:eulerian;nz,cloud_msun=m)
    for m in (NaN,Inf,0.01,43000.0)
        @test_throws ArgumentError make(m)
    end
    @test_throws ArgumentError Titan.ABN02.build_abn02_state(;cloud_msun=2e4,R_out_pc=22.55)
    raw = Titan.ABN02.load_abn02_csv()
    @test length(raw["vr_M"][2]) == 47 && all(<(0.0),raw["vr_M"][2])
    for m in (2e4,10.0^4.63247)
        st,cfg,bc = make(m)
        @test st.r[1]==st.m[1]==st.u[1]==0
        @test all(<(0),st.u[2:end])
        @test all(>(0),diff(st.m)) && all(>(0),diff(st.r))
        @test st.m[end]/M_SUN ≈ m rtol=32eps()
        @test bc.u_outer == st.u[end] == -1.71286e5
        @test bc.T_outer ≈ 10.0^2.94093
        @test st.T[end]<maximum(st.T) && maximum(st.T)>1100
        @test cfg.convection.enabled && bc.ext_halo !== nothing
        # B's plateau edge, with the D and C samples on that plateau.
        k = searchsortedlast(st.r,PC_CM*10.0^(-2.03419))-1
        @test all(==(10.0^2.40507),st.T[1:k])
        @test all(==(st.rho[1]),st.rho[1:k])
        @test all(==(10.0^(-2.85360)/cfg.microphysics.x_primordial),st.x_chem[Titan.PrimordialNet.I_H2,1:k])
        @test st.x_chem[:,1] == st.x_chem[:,k]
        @test st.u[2]/st.r[2] ≈ st.u[k+1]/st.r[k+1]
        @test vec(sum(st.F,dims=1)) ≈ (-4/3*A_RAD*cfg.radiation.t_cmb^4).*st.u rtol=32eps()
        if m==2e4
            fraction=(log10(m)-4.28663)/(4.36217-4.28663)
            @test log10(st.r[end]/PC_CM) ≈ 1.80636+fraction*(1.90407-1.80636)
        else
            @test st.r[end]/PC_CM ≈ 10.0^2.30268
        end
    end
end

@testset "Integrated red density" begin
    A = Titan.ABN02
    raw = A.load_abn02_csv()
    mc = M_SUN*10.0^(-1.04340)
    anchors = A._red_anchors(raw)
    @test anchors == (2.34273,2.96513,3.52458,3.84614)
    @test_throws ArgumentError A.production(:z19;red_density=true,cloud_msun=2e4)
    @test_throws ArgumentError A.production(:eulerian;red_density=true)
    @test_throws ArgumentError A.production(:eulerian;red_density=true,cloud_msun=7159)
    @test_throws ArgumentError A.production(:abn02;red_density=true)
    @test_throws ArgumentError A.production(:eulerian;cloud_msun=5000,red_density=true)
    @test_throws ArgumentError A.production(:eulerian;cloud_msun=10.0^4.63247,red_density=true)
    @test A._red_shell(1.,2.,1.,-3log(2.)) ≈ 4π*log(2.)
    @test A._red_shell(1.,2.,1.,0.) ≈ 4π*7/3
    model = A._red_density(raw,66.83226895531028,mc)
    @test all(>(0),model.powers) && all(>(0),model.rho)
    @test all(<=(0),diff(model.rho))
    @test all(>(0),diff(model.mass))
    for x in anchors
        r = PC_CM*10.0^A._lininterp(reverse(raw["M_r"])...,x)
        @test A._red_mass(model,r)/M_SUN ≈ 10.0^x rtol=64eps()
    end
    base = A.production(:eulerian;nz=200,cloud_msun=2e4).st
    for nz in (200,399,797)
        st,cfg,bc = A.production(:eulerian;nz,cloud_msun=2e4,red_density=true)
        @test st.m[1] == st.r[1] == st.u[1] == 0
        @test st.r[end] == base.r[end]
        @test st.m[end]/M_SUN ≈ 2e4 rtol=32eps()
        @test bc.rho_outer ≈ last(model.rho) rtol=64eps()
        @test st.rho[1] == base.rho[1]
        @test all(<(0),st.u[2:end])
        @test all(>(0),diff(st.m))
        # Allow subtraction of neighboring cumulative masses on the
        # constant-density intervals. The amplification is M_outer/ΔM.
        for k in 2:nz
            amp = st.m[k+1]/(st.m[k+1]-st.m[k])
            @test st.rho[k]-st.rho[k-1] <= 32eps(st.rho[k-1])*amp
        end
    end
end
