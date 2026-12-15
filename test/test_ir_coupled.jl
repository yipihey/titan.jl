# Run in a fresh process via scripts/cloud_ir_coupled.jl --test.
using Test, ForwardDiff

function material(s,x;capture=nothing,freeze=false,dt=0.1/C_LIGHT,θ=0.5)
    n=length(s.geometry.disk.volume)
    z=zero(eltype(x))
    E=reshape(x[1:n],1,n)
    bath=1.
    α=fill(z+0.03,n)
    σ=fill(z+0.001,1,n)
    κ=fill(z+0.02,1,n)
    j=x[n+1:2n]
    mol=[(C_LIGHT*j[k],α[k]) for k in 1:n]
    v=s.geometry.disk.volume
    field=(;Eθ=copy(E),dθ=ones(eltype(x),n),dmθ=v,dVθ=v,uθ=zeros(n+1),
        sig_s_m=σ,kap_E=κ,emiss=C_LIGHT*κ,mol_ir=mol,
        Λ_line=reshape(C_LIGHT.*(j.-α.*vec(E)),1,n),f_edd=similar(E),
        Fθ=zeros(1,n+1),chi_mom=zeros(1,n+1))
    stage=Rays.Stage(s.geometry,zeros(length(s.geometry.disk.length),4),false,zeros(n))
    power=Titan.Residuals._ir_sweep!(field,stage,(;outer_kind=:inflow),bath,dt,θ,true,freeze,capture)
    (;power=copy(power),field,stage)
end

@testset "Coupling to material" begin
    s=runtime[]=Stream([0.,0.17,0.41,1.],8)
    x=[1.2,0.9,1.01,0.05,0.06,0.02]
    sink=Dict{Symbol,Any}()
    t=material(s,x;capture=sink)
    a=sink[:characteristics]
    @test t.field.Eθ[1,:] == 1 .+ a.out.average
    @test t.power==a.out.power_c
    @test t.field.Λ_line[1,:]./C_LIGHT ≈ x[4:6].-0.03.*t.field.Eθ[1,:]
    @test vec(t.field.f_edd).*vec(t.field.Eθ) ≈ 1/3 .+ a.pressure.average
    @test a.q ≈ x[4:6].-0.03.+0.001.*a.first
    @test all(iszero,s.old.energy)
    @test material(s,x;freeze=true).power==t.power
    function response(x)
        y=material(s,x)
        vcat(y.power,vec(y.field.Eθ),vec(y.field.f_edd),vec(y.field.Λ_line)./C_LIGHT)
    end
    dx=[-1.,-0.1,0.5,-0.4,0.7,0.8]
    h=cbrt(eps())
    diff=(response(x.+h.*dx).-response(x.-h.*dx))./(2h)
    @test isapprox(ForwardDiff.jacobian(response,x)*dx,diff;rtol=64h^2)
    # Isotropy and zero net loss at the bath, including scattering.
    y=material(s,[1.,1.,1.,0.03,0.03,0.03])
    @test maximum(abs,y.power)<eps()
    @test all(isone,y.field.Eθ)
    @test all(iszero,y.field.Λ_line)

    # Only a converged stage may write the two temporary histories.
    # A new TR trial from the same old field must ignore both of them.
    @test_throws ErrorException material(s,x;θ=1.)
    st=(;ir_history=similar(t.stage.old))
    function accept(m,record,θ)
        record[:lab]=m.power
        record[:depth]=0.05
        record[:residual]=zeros(3)
        Titan.Trbdf2._accept_ir!(st,(;ir=m.stage),record,θ)
    end
    @test accept(t,sink,0.5)
    b=Dict{Symbol,Any}()
    second=material(s,x;capture=b,θ=1.,dt=a.dt*(C2/GAMMA))
    @test accept(second,b,1.)
    @test all(iszero,s.old.energy)
    @test material(s,x).power==t.power
    @test a.out.energy!=s.endpoint.energy
    @test Rays.moments!(Rays.field(s.geometry.disk,st.ir_history),s.geometry.disk) ≈ s.endpoint.energy
    @test material(s,x;dt=0.03/C_LIGHT).power != t.power
    @test material(s,x).power==t.power
end

# Homogeneous one-zone material on a single annulus with chord length
# two. Until the first incoming ray reaches the outlet, the excess
# exit intensity H satisfies H' = λU - κH. The exact equations for
# the material U and volume mean E are U' = -λU + κE, E' = -U' - H/2.
# Time is measured as ct. Compare independent matrix exponentiation
# with implicit gas stages that use the actual streaming adapter.
function exchange(n,capacity)
    s=runtime[]=Stream([0.,1.5],capacity)
    geo=s.geometry
    v=geo.disk.volume
    stage=Rays.Stage(geo,zeros(1,4),false,zeros(1))
    st=(;ir_history=zeros(1,4))
    κ=0.04
    λ=1.5
    finish=1.5
    h=finish/n
    u=1.
    escaped=0.
    for i in 1:n
        start=u
        for (d,θ) in ((GAMMA*h,0.5),(C2*h,1.))
            initial=θ==0.5 ? start : u+B_BDF*(u-start)
            function evaluate(trial)
                j=λ*(initial+θ*(trial-initial))
                w=(;dθ=ones(1),Eθ=ones(1,1),dmθ=v,dVθ=v,uθ=zeros(2),
                    sig_s_m=zeros(1,1),kap_E=fill(κ,1,1),emiss=fill(C_LIGHT*(j+κ),1,1),
                    mol_ir=[(0.,0.)],Λ_line=zeros(1,1),f_edd=zeros(1,1),
                    Fθ=zeros(1,2),chi_mom=zeros(1,2))
                sink=Dict{Symbol,Any}()
                power=Titan.Residuals._ir_sweep!(w,stage,(;outer_kind=:inflow),1.,d/C_LIGHT,
                                                 θ,true,false,sink)
                sink[:lab]=power
                sink[:residual]=zeros(1)
                sink[:depth]=0.
                trial-initial+d*(j-κ*(only(w.Eθ)-1)),sink
            end
            # Solve the affine scalar equation exactly by interpolation.
            a,_=evaluate(0.)
            b,_=evaluate(1.)
            u=-a/(b-a)
            defect,sink=evaluate(u)
            @test abs(defect)<8eps()
            @test Titan.Trbdf2._accept_ir!(st,(;ir=stage),sink,θ)
            escaped+=sink[:characteristics].h*last(sink[:lab])/only(v)
        end
        s.old=s.endpoint
        s.source=nothing
        copyto!(stage.old,st.ir_history)
    end
    exact=exp(finish*[-λ κ 0.; λ -κ -0.5; λ 0. -κ])*[1.,0.,0.]
    energy=only(s.old.energy)
    @test abs(u+energy+escaped-1)<n*eps()
    (;n,capacity,material=u-exact[1],radiation=energy-exact[2],escape=escaped-(1-exact[1]-exact[2]))
end

@testset "Implicit exchange before one crossing" begin
    for capacity in (0,128)
        errors=[exchange(n,capacity) for n in (4,8,16,32,64,128)]
        for result in errors
            println(result)
        end
        for field in (:material,:radiation,:escape)
            err=abs.(getproperty.(errors,field))
            @test all(diff(err).<0)
            @test 3.8<err[end-1]/err[end]<4.2
        end
    end
end

module StreamFixture
include("../scripts/background_balance.jl")
end

@testset "Restart from accepted light sources" begin
    (;st,cfg,E,radius)=StreamFixture.bath_state(4,0.01,0.,true;transient_ir=true)
    initial=copy(st)
    s=Stream(st.r,8)
    history=LightSlab[]
    mktempdir() do root
        for file in ("config.toml","boundary.toml","pin","schedule")
            write(joinpath(root,file),file)
        end
        contract=stream_contract(root,joinpath(root,"pin"),joinpath(root,"schedule"),8,true)
        # Retain the entire history until the first single slab longer
        # than the sphere diameter. The test state is a storage fixture.
        for (step,h) in enumerate((0.1,0.2,0.3,3.,0.4))
            empty!(s.stages)
            for i in 1:2
                old=s.old
                out=CT.Field(old.grid)
                a=(;h=(i==1 ? h : 0.1)*radius,χ=fill(1e-20,4),
                   q=[1.,0.5,0.2,0.1].*(step*E/radius),bath=E)
                CT.advance!(out,old,old.grid,a.χ,a.q,a.h,E;projection=Val(:moment))
                CT.reduce_history!(out,s.capacity)
                s.old=out
                push!(s.stages,a)
            end
            st.step=step
            project!(st.ir_history,s.old)
            remember!(history,s.stages,radius)
            @test length(history)==2*(step<4 ? step : step-3)
            path=joinpath(root,string(step))
            write_stream(path,st,cfg,s,history,contract)
            @test_throws ErrorException write_stream(path,st,cfg,s,history,contract)
            a,b,x=read_stream(path,cfg,initial,contract)
            @test isequal(a,st) && isequal(s.old.pieces,b.old.pieces)
            @test isequal(s.old.ends,b.old.ends) && isequal(s.old.energy,b.old.energy)
            @test length(x)==length(history)
            file=joinpath(path,"stream.h5")
            @test_throws ErrorException load_checkpoint(file)
            @test_throws ErrorException read_stream(path,cfg,initial,merge(contract,Dict("capacity"=>7)))
            @test_throws ErrorException read_stream(path,cfg,initial,merge(contract,Dict("ray_rows"=>false)))
            h5open(file,"r+") do f
                f["q"][1,1]=0.
            end
            @test_throws ErrorException read_stream(path,cfg,initial,contract)
            # A recomputed outer checksum must not mask a changed field.
            write(joinpath(path,"sha256"),Experiment.digest(file))
            @test_throws ErrorException read_stream(path,cfg,initial,contract)
        end
    end
end
