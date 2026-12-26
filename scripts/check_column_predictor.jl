# Run in a separate process because the predictor installs an offline method.
using Test
include("graded_column_predictor.jl")

function check_column_predictor(lit)
    tables = Experiment.H2Inputs.load(lit)
    model = tables.model
    nt = length(model.transitions)
    n = 3
    r = [0.,1.,2.,4.]
    T = [300.,700.,400.]
    u = [0.,-2e4,1e5,2e4]
    grid = HL._grid(T,u,2)
    rays = HL._rays(r,u,1)
    volume = [HL.zone_volume(r[k],r[k+1],true) for k in 1:n]
    nb = length(grid.v)
    scratch = (;I=zeros(nb,nt),D=zeros(nb,nt),Ic=zeros(nt),profile=zeros(nb))
    coeff = HL._coefficients(model,T,225.;spectral=true)
    # Odd rows contain only an emitting continuum plus incident CMB.
    # Even rows have finite line opacity and emission. Both rows see
    # continuum absorption, zero extinction and gain in different shells.
    coeff.α[2:2:end,:] .= 1e6
    coeff.η[2:2:end,:] .= 1e-6
    spectrum = HL.SpectralContinuum(repeat([1e-6 0. -1e-6],nt,1),fill(2e-12,nt,n))
    a,b = HL.H2ALIWorkspace(n,model),HL.H2ALIWorkspace(n,model)
    run() = HL._formal!(a,coeff,model,rays,grid,spectrum,volume,scratch,false)
    run()
    @testset "Mixed line selection on moving rays" begin
        @test predict!(b,coeff,model,rays,grid,spectrum,volume,scratch,0.)==0
        @test a.β_eff==b.β_eff && a.J_eff==b.J_eff
        @test predict!(b,coeff,model,rays,grid,spectrum,volume,scratch,1e-4)==n*cld(nt,2)
        @test a.J_eff[2:2:end,:]==b.J_eff[2:2:end,:]
        @test a.β_eff[2:2:end,:]==b.β_eff[2:2:end,:]
        # Unit Gaussian quadrature and angular sums differ by rounding.
        @test all(isapprox.(a.J_eff,b.J_eff;rtol=64eps()))
        @test all(isapprox.(a.β_eff,b.β_eff;rtol=64eps()))
    end
    @testset "Premature predictor convergence must retry" begin
        gas = fill(1e6,n)
        # An intentionally vacuous test tolerance forces a stop on sweep one.
        solve(ws) = HL.solve_h2_ali!(ws,r,T,gas,gas,gas,gas,gas,spectrum;tables,u,tol=2.)
        sample_column(()->solve(a),0.)
        stats = sample_column(()->solve(b),1e-4)
        @test stats.fallback && stats.full==1
        @test a.pops==b.pops && a.luminosity==b.luminosity
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && check_column_predictor(only(ARGS))
