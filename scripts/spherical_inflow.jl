"""Manufactured steady spherical mass flux on a logarithmic annulus."""
module SphericalInflow
using TitanBase.MeshMotion: face_area, graded_face
using TitanBase.Gravity: grav_accel, potential_jump
using TitanBase.Constants: G_NEWTON

# Parent faces 15 and 16 in Runs 106–108. Only their ratio matters.
const WIDTH = log(1.117048362123127/0.8627028053778838)

function profile(case)
    # Return density and a primitive with respect to x = r³. Shell averages
    # are exact divided differences in x, including on a graded grid.
    case == :freefall && return (r -> r^(-1.5), x -> 2sqrt(x))
    case == :wind && return (r -> inv(r*r), x -> 3cbrt(x))
    case == :front && return (r -> 16/(1+r^3)^4, x -> -16/(3*(1+x)^3))
    throw(ArgumentError("Unknown profile"))
end

# Local coordinate x=(r-R)/h, with R the face and h the donor width.
# Integrate each basis function against (1+h*x/R)^2 exactly.
function moments(a,b,R,h; spherical=true)
    l,u = (a-R)/h,(b-R)/h
    λ = spherical ? h/R : 0.
    integral(k) = (u^(k+1)-l^(k+1))/(k+1)
    moment(k) = integral(k)+2λ*integral(k+1)+λ^2*integral(k+2)
    m = moment(0)
    moment(1)/m,moment(2)/m
end

# Offline candidate only. Use the existing bounded value if the donor
# is at a boundary or a smooth three-cell fit would overshoot.
function quadratic(q,r,u,j,native; spherical=true)
    k = u>=0 ? j-1 : j
    (k==1 || k==length(q)) && return native
    a,b,c = q[k-1],q[k],q[k+1]
    (a<b<c || a>b>c) || return native
    h = r[k+1]-r[k]
    cell(i) = moments(r[i],r[i+1],r[j],h;spherical)
    x,y = cell(k)
    xl,yl = cell(k-1)
    xr,yr = cell(k+1)
    det = (xl-x)*(yr-y)-(xr-x)*(yl-y)
    slope = ((a-b)*(yr-y)-(c-b)*(yl-y))/det
    curve = ((xl-x)*(c-b)-(xr-x)*(a-b))/det
    d = b-slope*x-curve*y
    min(q[j-1],q[j])<=d<=max(q[j-1],q[j]) ? d : native
end

function estimate(q,r,rc,u,j,method)
    if method==:centered
        w = (r[j]-rc[j-1])/(rc[j]-rc[j-1])
        return (1-w)*q[j-1]+w*q[j]
    end
    d = graded_face(q,r,rc,u,j,length(q))
    method==:quadratic ? quadratic(q,r,u,j,d) : d
end

function sample(case,n,direction;method=:native)
    n>0 && abs(direction)==1 || throw(ArgumentError("Invalid spacing or direction"))
    density,primitive = profile(case)
    r = exp.((-2n-2:2n+2).*(WIDTH/n))
    x = r.^3
    q = diff(primitive.(x))./diff(x)
    method in (:native,:centroid,:quadratic,:centered) || throw(ArgumentError("Unknown method"))
    rc = [method==:centroid ? 0.75*(a+b)*(a*a+b*b)/(a*a+a*b+b*b) : (a+b)/2
          for (a,b) in zip(r,@view r[2:end])]
    # The two extra cells on each side keep the donor stencil entirely
    # inside the annulus. In units of 4π, the exact signed flux is ±1.
    errors = map(3:length(r)-2) do j
        u = direction/(r[j]^2*density(r[j]))
        d = estimate(q,r,rc,u,j,method)
        min(q[j-1],q[j])<=d<=max(q[j-1],q[j]) || error("Unbounded face")
        face_area(r[j],true)*u*d/(4π*direction)-1
    end
    # Positive means excess mass accumulating between 1 and exp(WIDTH).
    gain = direction*(errors[2n+1]-errors[3n+1])
    (;case,n,direction,method,at_one=errors[2n+1],peak=maximum(abs,errors),gain)
end

# Exact shell averages for rho=r^(-p) and dP/dr=-rho*G*m/r².
# At r=1 probe an infinitesimal flow in either direction. Normalization
# cancels its magnitude. Static pressure support is independent of flow.
function balance(p,n,direction,method)
    p in (0,1.5,2) && n>0 && abs(direction)==1 || throw(ArgumentError("Invalid sphere"))
    method in (:native,:centered,:quadratic,:exact) || throw(ArgumentError("Unknown method"))
    r = exp.((-2:2).*(WIDTH/n))
    rc = (r[1:end-1]+r[2:end])/2
    j = 3
    average(a) = (3/(3+a))*diff(r.^(3+a))./diff(r.^3)
    q = average(-p)
    m = (4π/(3-p))*r.^(3-p)
    g = grav_accel(r[j],m[j],0.,0.,0.,:newtonian,true)
    β = 2-2p
    # An arbitrary pressure offset cancels across the face.
    pressure = -(G_NEWTON*m[j]/β)*average(β)
    M = (m[j+1]-m[j-1])/2
    area = face_area(r[j],true)
    support = area*(pressure[j-1]-pressure[j])/(M*g)-1
    jump = potential_jump(r,m,j,M,nothing)
    density = method==:exact ? 1. : estimate(q,r,rc,direction,j,method)
    correction = area*density*jump/(M*g)-1
    (;p,n,direction,method,flux_error=density-1,support,correction)
end

function gravity_report(io)
    println(io,"p,n,direction,method,flux_error,support,correction")
    for p in (0,1.5,2), dir in (-1,1), method in (:native,:centered,:quadratic,:exact), n in (1,2,4,8,16,32)
        println(io,join(values(balance(p,n,dir,method)),','))
    end
end

function report(io)
    println(io,"case,n,direction,method,at_one,peak,gain")
    for case in (:freefall,:wind,:front), dir in (-1,1), method in (:native,:centroid,:quadratic), n in (1,2,4,8,16,32)
        println(io,join(values(sample(case,n,dir;method)),','))
    end
end

function replay(input,output)
    for line in eachline(input)
        fields = split(line,',')
        j = parse(Int,fields[1])
        u = parse(Float64,fields[2])
        r = parse.(Float64,fields[3:6])
        q = parse.(Float64,fields[7:9])
        rc = [(r[i]+r[i+1])/2 for i in 1:3]
        d = graded_face(q,r,rc,u,j,3)
        println(output,d,',',quadratic(q,r,u,j,d))
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    if isempty(ARGS)
        report(stdout)
    elseif ARGS==["replay"]
        replay(stdin,stdout)
    elseif ARGS==["gravity"]
        gravity_report(stdout)
    else
        error("Expected replay or gravity")
    end
end
end
