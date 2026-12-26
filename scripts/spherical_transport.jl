"""Offline spherical transport of mass, signed internal energy and two passive fractions."""
module SphericalTransport
include("spherical_inflow.jl")
using .SphericalInflow: profile, WIDTH, estimate, quadratic
using TitanBase.MeshMotion: graded_face

# Units omit the common 4π. A steady mass flux ±1 translates specific
# quantities at constant speed in the exact initial enclosed mass m.
function exact(m,t,dir; contact=false)
    a,b = m[1:end-1].-dir*t,m[2:end].-dir*t
    if contact
        # Exact mass to either side of a discontinuity at m=dir*t.
        left = min.(b,0.)-min.(a,0.)
        right = max.(b,0.)-max.(a,0.)
        return hcat(diff(m),right-left,left,right)
    end
    x = (a+b)/2
    y = (a.^2+a.*b+b.^2)/3
    e = @. x+0.2y-0.25
    X = @. 0.4+0.1x+0.01y
    diff(m).*hcat(ones(length(x)),e,X,1 .- X)
end

function rates(U,r,v,vol,method)
    n = length(vol)
    rc = (r[1:end-1]+r[2:end])/2
    mass = U[:,1]
    all(>(0),mass) || error("Nonpositive mass")
    rho = mass./vol
    q = U[:,2:4]./mass
    m = vcat(0.,cumsum(mass))
    F = zeros(n+1,4)
    for j in 3:n-1
        u = v[j]
        density = estimate(rho,r,rc,u,j,method==:native ? :native : :quadratic)
        F[j,1] = r[j]^2*u*density
        for i in 1:3
            field = view(q,:,i)
            d = graded_face(field,r,rc,u,j,n)
            if method==:volume
                d = quadratic(field,r,u,j,d)
            elseif method in (:mass,:limited)
                fit = quadratic(field,m,u,j,d;spherical=false)
                donor,upstream = u>=0 ? (j-1,j-2) : (j,j+1)
                # Reflect the face about the donor mean. Use the original
                # reconstruction if this would pass the upstream mean.
                if method==:mass || abs(fit-field[donor])<=abs(field[donor]-field[upstream])
                    d = fit
                end
            end
            min(field[j-1],field[j])<=d<=max(field[j-1],field[j]) || error("Unbounded face")
            F[j,i+1] = F[j,1]*d
        end
    end
    -diff(F;dims=1),F[3,:]-F[n-1,:]
end

function run(case,n,dir,method; courant=0.25,contact=false)
    method in (:native,:volume,:mass,:limited) && n>0 && abs(dir)==1 && 0<courant<=1 ||
        throw(ArgumentError("Invalid transport setup"))
    density,primitive = profile(case)
    r = exp.((-2n-2:2n+2).*(WIDTH/n))
    m = (primitive.(r.^3).-primitive(1.))/3
    vol = diff(r.^3)/3
    v = [dir/(x*x*density(x)) for x in r]
    active = 3:length(vol)-2
    U = exact(m,0.,dir;contact)
    initial = copy(U)
    excess = 0.
    function probe(state)
        X = state[active,3:4]./state[active,1]
        excess = max(excess,-minimum(X),maximum(X)-1)
    end
    function rhs(state,t)
        probe(state)
        # Supply analytic ghost averages at each Runge–Kutta stage.
        full = exact(m,t,dir;contact)
        full[active,:] = state[active,:]
        rates(full,r,v,vol,method)
    end
    duration = WIDTH/2
    steps = ceil(Int,duration/(courant*minimum(diff(m)[active])))
    dt = duration/steps
    net = zeros(4)
    for i in 1:steps
        t = (i-1)*dt
        a,f = rhs(U,t)
        b,g = rhs(U+dt*a,t+dt)
        c,h = rhs(U+(dt/4)*(a+b),t+dt/2)
        U += (dt/6)*(a+b+4c)
        net += (dt/6)*(f+g+4h)
    end
    truth = exact(m,duration,dir;contact)
    V = U[active,:]
    delta = V-initial[active,:]
    defect = maximum(abs,vec(sum(delta;dims=1))-net)
    err = vec(sum(abs,V-truth[active,:];dims=1))/sum(truth[active,1])
    X = V[:,3:4]./V[:,1]
    probe(U)
    closure = maximum(abs,sum(X;dims=2).-1)
    specific = V[:,2:3]./V[:,1]-truth[active,2:3]./truth[active,1]
    weighted = vec(sum(abs.(specific).*truth[active,1];dims=1))/sum(truth[active,1])
    (;case,n,dir,method,contact,courant,steps,mass=err[1],energy=err[2],species=err[3],
      specific_energy=weighted[1],fraction=weighted[2],defect,closure,excess)
end

function report(io)
    println(io,"case,n,dir,method,contact,courant,steps,mass,energy,species,specific_energy,fraction,defect,closure,excess")
    for case in (:wind,:front), dir in (-1,1), method in (:native,:volume,:mass,:limited), n in (1,2,4,8,16,32)
        for courant in (0.25,0.125)
            println(io,join(values(run(case,n,dir,method;courant)),','))
            if case==:wind && method!=:volume
                println(io,join(values(run(case,n,dir,method;contact=true,courant)),','))
            end
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && report(stdout)
end
