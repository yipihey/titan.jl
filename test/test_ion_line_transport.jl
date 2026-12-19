include("test_ion_transport.jl")
include("../scripts/ion_line_transport.jl")
import .IonLineTransport as Lines

@testset "One-step H₂ transfer reuse requires identical input" begin
    x=(κ=ones(2,2),emiss=ones(2,2),n=ntuple(_->ones(2),5),ρ=ones(2),T=ones(2),
       edges=[1.,2.,3.],cia_sha="table")
    input=(;r=[0.,1.,2.],u=zeros(3),x,T_cmb=54.5)
    previous=(input=deepcopy(input),stats=(converged=true,))
    @test !Lines.same_input(input,nothing)
    @test Lines.transfer!(nothing,input,previous)==(previous.stats,true)
    @test !Lines.same_input(merge(input,(T_cmb=nextfloat(54.5),)),previous)
    @test !Lines.same_input(merge(input,(x=merge(x,(cia_sha="new",)),)),previous)
    for field in (input.r,input.u,x.κ,x.emiss,x.n...,x.ρ,x.T,x.edges)
        a=field[end]
        field[end]=nextfloat(a)
        @test !Lines.same_input(input,previous)
        field[end]=a
    end
    @test Lines.same_input(input,previous)
end

@testset "H₂ excess power, signs, and energy rows" begin
    volume=[2.,3.]
    gas=[(pressure=3.,),(pressure=6.,)]
    ws=(luminosity=[0.,-2.,4.],Λ_net=[1.,3.],Λ_cont=[2.,1.])
    check=Lines.balance(volume,gas,0.5,zeros(2),ws)
    @test check.power==[-2.,6.]
    @test check.relative==1 && check.closure==0 && check.L==4
    @test check.thermal≈0.1
    converged=Lines.balance(volume,gas,0.5,check.power,ws)
    @test iszero(converged.thermal) && iszero(converged.relative)
    @test Lines.balance(volume,gas,0.5,check.power,merge(ws,(Λ_cont=zeros(2),))).closure>0
    dark=map(zero,ws)
    @test iszero(Lines.balance(volume,gas,0.5,zeros(2),dark).relative)
    @test isinf(Lines.balance(volume,gas,0.5,check.power,dark).relative)

    rho=1.e-6
    cells=[merge(example(T,rho,1.e-4,0.15,1.e-9,1.e-20,1.),(;rho)) for T in (6000.,5500.)]
    m=RT.geometry([0.,1.e9,2.e9],cells,get_opacity_table(6,cells[1].pt.edges_ev),RadiationConfig())
    gas=map(cells) do x
        d=x.d
        z=TR.inventory(d,(nHm=0.,nH2p=0.))
        totals=SVector(d.nH_tot,d.nD_tot,d.nHe_tot,0.)/rho
        g=Cell.thermo(x,(0.,0.,0.),d,TR.ion_pair(z),0.;neutral_reference=true)
        (;rho,x.T,g...,z,totals)
    end
    old=(;gas,E=hcat(getproperty.(cells,:E)...),F=zeros(6,3),ir_lo=zeros(2))
    a=RT.forcing(m,old,1.)
    y=[SVector{17}(Cell.densities(x.d)...,x.T,x.E...) for x in cells]
    base=RT.evaluate(m,old,1.,a,y)
    linepower=[-1.,2.].*m.volume.*base.thermal
    trial=RT.evaluate(merge(m,(;linepower)),old,1.,a,y)
    @test trial.raw[11,:]-base.raw[11,:]≈[-1.,2.]
    @test trial.raw[12:end,:]==base.raw[12:end,:]
    @test trial.F==base.F
end
