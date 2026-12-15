# Isolate the angular closure from the gas, with a known moment flux in
# the core. Use the same shell geometry and transfer operators as Run 63.
using Test, LinearAlgebra, Titan
include("../scripts/experiment.jl")
include("../scripts/cloud_gas_rows.jl")
include("../scripts/cloud_ir_match.jl")
include("../scripts/cloud_ir_reconstruction.jl")

# Unit core, transparent exterior out to radius 2. Intensities are in
# excess of the uniform bath. In the core the stage source function is
# a*(1-r^p)/p, p = 2 or 4, a = extinction + 1/h. For p=2, the exact solution at z
# along a chord whose entrance is z=-b has excess intensity
# S(r)+z-1/a + (b+1/a) exp(-a*(z+b)).
function quadrature(n)
    # Gauss-Legendre on [0,1] by the symmetric Jacobi matrix.
    x,U = eigen(SymTridiagonal(zeros(n),[k/sqrt(4k^2-1) for k in 1:n-1]))
    collect(zip((x.+1)./2,U[1,:].^2))
end

# For p=4, applying (1 + d/dz / a)^-1 to the source terminates
# after its fourth derivative. Subtract the incoming boundary value.
function correction(z,a,p)
    p==2 && return z-1/a
    z-(1+2z^2)/a+6z/a^2-6/a^3
end

function core_power(r,a,quad,degree)
    integral = 0.
    for (mu,w) in quad
        z = r*mu
        b = sqrt((1-r)*(1+r)+z^2)
        distance = (1-r)*(1+r)/(b+z)
        odd = degree==2 ? z : z*r^2+6z/a^2
        integral += w*mu*(2odd-correction(-b,a,degree)*exp(-a*distance)*expm1(-2a*z))
    end
    2π*r^2*integral
end

function outside(R,a,h,quad,degree)
    # Positive z measured from closest approach, impact area 2π μ dμ
    # where μ is the direction cosine at the core edge. Only outgoing
    # rays through the core carry excess intensity in the envelope.
    P = E = K = 0.
    for (mu,w) in quad
        I = correction(mu,a,degree)-correction(-mu,a,degree)*exp(-2a*mu)
        length = sqrt((R-1)*(R+1)+mu^2)-mu
        area = 2π*w*mu
        P += area*I*exp(-length/h)
        for (s,v) in quad
            z = mu+s*length
            dE = area*v*length*I*exp(-s*length/h)
            E += dE
            K += dE*z^2/(1-mu^2+z^2)
        end
    end
    (;P,E,K)
end

# Hold total emerging power fixed. Propagate alternative angular shapes through
# the very same exterior half paths to isolate the source-gradient effect.
# No change to any coupled or checkpointed state is made here.
function shape_trial(r,excess,n,a,h,bath,quad,model,degree)
    geo = Rays.geometry(r)
    g = geo.disk
    edge,_ = radial_source(r[1:n+1],excess[1:n])
    values = zeros(n)
    response = zeros(n)
    xbar = (3/5)*(1-r[n]^5)/(1-r[n]^3)
    for j in 1:n
        left,right = r[j],r[j+1]
        u,v = Rays.height(1.,left),Rays.height(1.,right)
        # Projected-area mean direction cosine of the annulus.
        mu = (2/3)*(u+v-u*v/(u+v))
        p = sqrt((1-mu)*(1+mu))
        I = 0.
        for direction in (-1,1)
            for k in (direction<0 ? (n:-1:j) : (j:n))
                hi = Rays.height(r[k+1],p)
                lo = k==j ? 0. : Rays.height(r[k],p)
                L = hi-lo
                z = direction>0 ? hi : -lo
                # Constant or linear in radius squared. The gradient
                # is estimated from shell means, never fitted to flux.
                S = excess[k]
                slope = 0.
                if model==:gradient
                    face,slope = edge[k+1]
                    S = direction>0 ? face : face+slope*((lo-hi)*(lo+hi))
                end
                d = a*L
                m1,m2,_,_ = moments4(d)
                I = exp(-d)*I-expm1(-d)*S+slope*L*(L*m2-2z*m1)
            end
        end
        if model==:gradient && degree==2
            # For this quadratic source the reconstructed characteristic
            # is exact apart from summation and divided differences.
            exact = mu-1/a+(mu+1/a)*exp(-2a*mu)
            @test abs(I-exact) < 128eps()*max(1.,a)
        end
        values[j] = I
        # Change only the source along the outermost segment, including
        # the turn if the ray is tangent inside that shell.
        L = j==n ? 2mu : mu-Rays.height(r[n],p)
        m1,m2,_,_ = moments4(a*L)
        response[j] = -(1-xbar)*expm1(-a*L)+L*(L*m2-2mu*m1)
    end
    reference = core_power(1.,a,quad,degree)
    A = view(g.area,1:n)
    ratio = dot(A,values)/reference
    gain = 1.
    slope = 0.
    edge_min = NaN
    if model in (:constrained,:bounded)
        slope = (reference-dot(A,values))/dot(A,response)
        if model==:bounded
            # The cell mean is fixed. The strongest admissible linear
            # reconstruction can reach zero at one end of the shell.
            # Limit the slope there, then match the residual power by
            # a common gain as in the original distributed experiment.
            average = bath+excess[n]
            slope = clamp(slope,-average/(1-xbar),average/(xbar-r[n]^2))
        end
        values .+= slope.*response
        edge_min = bath+excess[n]+min(slope*(1-xbar),slope*(r[n]^2-xbar))
    end
    if model!=:constrained
        gain = (reference+bath*sum(A))/dot(A,values.+bath)
    end
    incoming = gain.*(values.+bath).-bath
    ray_min = minimum(incoming)+bath
    if model==:bounded
        # Allow roundoff in evaluating a linear profile at its zero.
        @test edge_min >= -2eps(bath+excess[n])
        @test gain>=0 && ray_min>=0
    end
    @test abs(dot(A,incoming)/reference-1)<1.e-12
    shell_energy = zeros(n)
    shell_pressure = zeros(n)
    surface = 0.
    for j in 1:n
        I = incoming[j]
        for k in n+1:2n
            idx = (j-1)*2n-(j-1)*(j-2)÷2+k-j+1
            L = g.length[idx]
            I,m,_,_,_,_ = Rays.segment(I,0.,L/h)
            shell_energy[k-n] += g.area[j]*L*m
            shell_pressure[k-n] += geo.weight[k,j]*m
        end
        surface += g.area[j]*I
    end
    near = outside(r[n+2],a,h,quad,degree)
    t = outside(2.,a,h,quad,degree)
    factor(K,E) = (K+bath*g.volume[n+1]/3)/(E+bath*g.volume[n+1])
    kgap = factor(shell_pressure[1],shell_energy[1])-factor(near.K,near.E)
    balance = (surface+sum(shell_energy)/h)/reference-1
    @test abs(balance)<1.e-12
    (;degree,model,n,opacity=a-1/h,unmatched=ratio-1,gain,slope,edge_min,ray_min,relative_power=surface/t.P-1,
        energy=sum(shell_energy)/t.E-1,krel=sum(shell_pressure)/t.K-1,kgap,balance)
end

function sphere(n,opacity,h,bath,quad,mode,shape_file,degree)
    a = opacity+1/h
    r = collect(range(0.,2.;length=2n+1))
    N = 2n
    geo = Rays.geometry(r)
    g = geo.disk
    # Exact volume average of the source in each shell. The old field
    # and material source are identical, so the time term is included.
    function average(k)
        x,y = r[k:k+1]
        q = degree+3
        (a/degree)*(1-(3/q)*(y^q-x^q)/(y^3-x^3))
    end
    excess = [k<=n ? average(k) : 0. for k in 1:N]
    if mode==:distributed
        for model in (:constant,:gradient,:constrained,:bounded)
            Experiment.append_row(shape_file,shape_trial(r,excess,n,a,h,bath,quad,model,degree))
        end
    end
    chi = [k<=n ? opacity : 0. for k in 1:N]
    emit = chi.*excess
    old = Rays.isotropic(g,excess)
    out = Rays.field(g,zeros(length(g.length),4))
    f = zeros(1,N)
    F = zeros(1,N+1)
    lab = zeros(N+1)
    for j in 2:n+1
        lab[j] = core_power(r[j],a,quad,degree)
        F[1,j] = C_LIGHT*lab[j]/(4π*r[j]^2)
    end
    w = (;dθ=ones(N),chi_m=reshape(chi,1,:),rθ=r,rcθ=(r[1:end-1]+r[2:end])/2,
         Eθ=reshape(excess.+bath,1,:),Aθ=4π.*r.^2,dmθ=g.volume,uθ=zeros(N+1),
         ur=zeros(N+1),Fθ=F,f_edd=f)
    if mode==:native
        Rays.advance!(out,old,g,chi,emit,h,0.)
        Rays.factors!(view(f,1,:),geo,out,bath)
        gain = 1.
    else
        link = illuminate!(w,(;grid=geo),old,out,bath,h,chi,emit;distributed=true)
        @test minimum(link.gains)>=0 && minimum(link.minima)>=0
        gain = link.gains[n+1]
    end
    # Prescribe only the exact interior lab power. In the exterior,
    # keep the power predicted by transport, including the surface.
    lab[n+2:end] .= out.power_c[n+2:end]
    surface = out.power_c[end]
    shift = mode==:native ? Rays.split_streaming!(out,g,chi,h,lab,bath) :
        Rays.matched_split!(out,g,chi,h,lab,bath,link)
    physical = !isnothing(shift)
    t = outside(2.,a,h,quad,degree)
    near = outside(r[n+2],a,h,quad,degree)
    @test abs(t.P+t.E/h-lab[n+1])<1.e-12
    kgap = f[n+1]-(near.K+bath*g.volume[n+1]/3)/(near.E+bath*g.volume[n+1])
    balance = NaN
    energy = NaN
    krel = NaN
    if physical
        @test min(minimum(out.outward),minimum(out.inward))>=-bath
        cells = n+1:N
        E = sum(g.volume[k]*out.energy[k] for k in cells)
        K = sum(Rays.pressure_integral(g,out,geo.weight,k) for k in cells)
        energy = E/t.E-1
        krel = K/t.K-1
        balance = (surface+E/h)/lab[n+1]-1
        @test abs(balance)<1.e-12
    end
    (;degree,n,opacity,depth=opacity/n,h,bath,mode,physical,gain,reference_power=t.P,
      surface,relative_power=surface/t.P-1,energy,krel,kgap,balance)
end

function run_spheres(out)
    low = quadrature(64)
    high = quadrature(128)
    @testset "Surface intensities by direct integration" begin
        for degree in (2,4), a in (4.25,32.25,512.25), mu in (.001,.1,.5,1.)
            # Directly integrate the source along the entire chord.
            # Use 1-r²=s(2μ-s) to avoid subtracting near-unity radii.
            integral = 0.
            for (x,w) in high
                s = 2mu*x
                u = s*(2mu-s)
                source = degree==2 ? a*u/2 : a*u*(2-u)/4
                integral += 2mu*w*a*exp(-a*s)*source
            end
            exact = correction(mu,a,degree)-correction(-mu,a,degree)*exp(-2a*mu)
            @test abs(exact-integral)<1.e-12
        end
    end
    @testset "Known angular source through an opaque core" begin
        for degree in (2,4), opacity in (4.,32.,512.), n in (4,8,16,32,64,128)
            for R in (1+1/n,2.)
                a = opacity+1/4
                ref = outside(R,a,4.,high,degree)
                check = outside(R,a,4.,low,degree)
                for key in keys(ref)
                    @test isapprox(ref[key],check[key];rtol=1.e-8)
                end
            end
            for mode in (:native,:distributed)
                row = sphere(n,opacity,4.,.01,high,mode,out*".shape",degree)
                Experiment.append_row(out,row)
            end
        end
    end
end

root,out = ARGS
any(ispath,(out,out*".shape")) && error("Choose a new destination")
cfg = Titan.load_config(joinpath(root,"config.toml"))
install_match(root,cfg,(;T_rad_outer=cfg.radiation.t_cmb,rad_outer=:cmb))
Base.invokelatest(run_spheres,out)
