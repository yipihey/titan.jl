# Run in a separate Julia process with the Run 63 solver project.
using Test, Titan, ForwardDiff
include("../scripts/experiment.jl")
include("../scripts/cloud_gas_rows.jl")
include("../scripts/cloud_ir_match.jl")

function prescribed(x;speed=0.,opaque=true,cutoff=8.,warm=false,distributed=false)
    S = eltype(x)
    r = [0.,1.,2.,3.,4.]
    geo = Rays.geometry(r)
    g = geo.disk
    stage = (;grid=geo)
    old = Rays.isotropic(g,zeros(4))
    out = Rays.field(g,zeros(S,length(g.length),4))
    chi = S[opaque ? cutoff : .1,.15,.12,.06]
    chi[2] += x[2]
    emit = zeros(S,4)
    emit[1] = warm ? chi[1] : zero(S)
    emit[3] = x[3]
    f = zeros(S,1,4)
    velocity = fill(S(speed),5)
    F = zeros(S,1,5)
    F[1,2] = x[1]*C_LIGHT/4
    w = (;dθ=ones(S,4),chi_m=reshape(chi,1,:),rθ=r,rcθ=[.5,1.5,2.5,3.5],
          Eθ=ones(S,1,4),Aθ=4π.*r.^2,dmθ=g.volume,uθ=velocity,ur=velocity,Fθ=F,f_edd=f)
    h = 10.
    link = illuminate!(w,stage,old,out,1.,h,chi,emit;distributed)
    (;link,w,g,chi,emit,h,out,f)
end

function derivative_probe(x,distributed)
    m = prescribed(x;speed=-1.e-4*C_LIGHT,warm=true,distributed)
    vcat(m.link.gain,m.out.energy,m.out.power_c[3:end],vec(m.f))
end

function check_match()
    @testset "Fixed medium, illuminated sphere" begin
        a = prescribed(zeros(3))
        @test a.link.j==2
        @test a.link.gain==1.
        @test all(iszero,a.out.energy) && all(iszero,a.out.power_c)
        @test all(==(1/3),a.f)
        thin = prescribed([.3,0.,0.];opaque=false)
        @test thin.link.j==1 && all(iszero,thin.out.energy)
        for fraction in (-.5,.25), opacity in (8.,1.e6)
            m = prescribed([fraction,0.,0.];cutoff=opacity)
            (;link,w,g,chi,emit,h,out,f) = m
            # Only the central annulus crosses the interface. At the
            # first face the bath's outgoing hemisphere carries π.
            @test link.gain ≈ 1+fraction
            @test link.increment ≈ π*fraction
            @test out.energy[1]==0 && f[1]==1/3
            delta = π*fraction
            for k in 2:4
                extinction = chi[k]+1/h
                emitted = delta*exp(-extinction*g.length[k])
                @test out.power_c[k+1] ≈ emitted
                @test out.energy[k] ≈ (delta-emitted)/(extinction*g.volume[k])
                delta = emitted
            end
            lab = copy(out.power_c)
            lab[2] += link.increment
            shift = Rays.matched_split!(out,g,chi,h,lab,1.,link)
            @test shift[1] ≈ -link.increment/(chi[1]+1/h)/g.volume[1]
            @test all(iszero,shift[2:end])
            @test all(k->abs(Rays.balance(g,out,chi,emit,h,k)) < 256eps()*h*π,1:4)
            @test minimum(out.outward)>-1.
            before = copy(out.energy)
            @test Rays.moments!(out,g) ≈ before
        end
    end
    @testset "Pressure work and derivatives" begin
        x = [.2,.05,.12]
        p = prescribed(x;speed=-1.e-4*C_LIGHT,warm=true)
        @test abs(p.out.power_c[2]+p.link.increment-inner_power(p.w,2,p.f[2]))<16eps()*π
        for distributed in (false,true)
            probe(y) = derivative_probe(y,distributed)
            tangent = ForwardDiff.jacobian(probe,x)
            # Central differences balance O(h²) truncation and O(eps/h)
            # evaluation error at h = cbrt(eps) on these order-one inputs.
            h = cbrt(eps())
            for i in eachindex(x)
                d = zero(x)
                d[i] = h
                fd = (probe(x+d)-probe(x-d))/(2h)
                @test maximum(abs,fd-tangent[:,i]) < 64h^2
            end
        end
    end
    @testset "Opacity crossing" begin
        # Optical depth across face 3 is (0.15+x[2]+0.12)/2.
        crossing = 2match_hi[]-.27
        for distributed in (false,true), h in (1e-3,1e-6,1e-9)
            a,b = (prescribed([.2,crossing+d,0.];distributed) for d in (-h,h))
            @test (a.link.j,b.link.j)==(2,3)
            jump = maximum(abs,a.out.energy-b.out.energy)
            df = maximum(abs,a.f-b.f)
            surface = abs(a.out.power_c[end]-b.out.power_c[end])
            @test distributed ? jump<h : jump>.001
            for s in (a,b)
                lab = copy(s.out.power_c)
                lab[2:4] .= 0.
                lab[2] = π*.2
                @test Rays.matched_split!(s.out,s.g,s.chi,s.h,lab,1.,s.link)!==nothing
                @test all(k->abs(Rays.balance(s.g,s.out,s.chi,s.emit,s.h,k))<256eps()*s.h*π,1:4)
            end
            direction = maximum(abs,a.out.outward-b.out.outward)
            energy = maximum(abs,a.out.energy-b.out.energy)
            println((;distributed,h,jump,df,surface,direction,energy))
            @test distributed ? max(df,surface,direction,energy)<h : min(df,surface,direction,energy)>h
        end
    end
end

root = only(ARGS)
cfg = Titan.load_config(joinpath(root,"config.toml"))
install_match(root,cfg,(;T_rad_outer=cfg.radiation.t_cmb,rad_outer=:cmb))
for kind in (:constant,:shape,:fit)
    profile_match[] = kind
    @testset "History $kind" begin
        Base.invokelatest(check_match)
    end
end
