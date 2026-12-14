# Frozen acoustic response of the original Eulerian mesh. Read only.
include("../../../../../scripts/experiment.jl")
include("../../../../../scripts/verified_cloud.jl")
using Titan, LinearAlgebra
using Titan.Trbdf2: GAMMA, C2, B_BDF
using Titan.MeshMotion: face_area
using Titan.Gravity: halo_mass
using Titan.Constants: G_NEWTON
using Titan.Residuals: build_old_stage

# For a mode with phase h*frequency, use Titan's two-stage formula
# on the complex scalar equation. No steps are taken in Titan here.
function amplification(phase)
    z = im*phase
    tr = (1+GAMMA*z/2)/(1-GAMMA*z/2)
    ((1+B_BDF)*tr-B_BDF)/(1-C2*z)
end

# Eliminate the last row of the tall lower bidiagonal divergence
# by consecutive plane rotations. Keep the transformed boundary drive.
function spectrum(diag,sub,dense)
    n = length(diag)
    if dense
        A = diagm(n+1,n,0=>diag,-1=>sub)
        f = svd(A)
        return f.S,f.V,f.U[end,:]
    end
    d = copy(diag)
    e = similar(d,n-1)
    edge = 0.
    for k in 1:n
        h = hypot(d[k],sub[k])
        c,s = d[k]/h,sub[k]/h
        d[k] = h
        if k<n
            e[k] = s*d[k+1]
            d[k+1] *= c
        else
            edge = s
        end
    end
    f = svd(Bidiagonal(d,e,:U))
    f.S,f.V,edge*f.U[end,:]
end

function modes(s,cfg,bc;dense=false)
    old = build_old_stage(s,cfg)
    n = s.nz
    area = face_area.(s.r[2:end],true)
    m = sqrt.((old.dm[1:end-1]+old.dm[2:end])/2)
    bulk = sqrt.((5/3).*old.p_gas./old.dV)
    # The scaled divergence maps n-1 face velocities into n shell rates.
    # The bidiagonal form avoids squaring the large condition number.
    a = area[1:n-1]./m
    diag,sub = bulk[1:n-1].*a,-bulk[2:n].*a
    omega,W,boundary = spectrum(diag,sub,dense)
    @assert all(>(0),omega)
    p = -diff(old.p_gas).*a
    @assert all(iszero,old.P_turb)
    @assert cfg.hydro.gravity==:newtonian && bc.ext_halo!==nothing
    gravity = [-m[i]*G_NEWTON*(s.m[i+1]+halo_mass(bc.ext_halo,s.r[i+1]))/
               s.r[i+1]^2 for i in 1:n-1]
    # The nested grid bisects each interval beyond the first sphere.
    @assert n in (200,399)
    shared(k) = n==200 ? k : 2k-1
    first,last = shared(130),shared(132)
    u = m.*s.u[2:n]
    outer = bulk[n]*area[n]*s.u[n+1]
    (;m,omega,W,boundary,u,p,gravity,outer,first,last,diag,sub)
end

# Independent TR-BDF2 integration of the real-space oscillator. Eliminate
# acceleration from the implicit stages. Form both shifts separately
# because C2 and GAMMA/2 can differ by rounding.
function direct(model,dts)
    (;diag,sub,outer) = model
    d,e = diag.^2+sub.^2,sub[1:end-1].*diag[2:end]
    x = copy(model.u)
    v = model.p+model.gravity
    for h in dts
        a = (GAMMA/2)*h
        M = SymTridiagonal(1 .+ a^2 .*d,a^2 .*e)
        rhs = x+a*v
        rhs[end] -= a^2*sub[end]*outer
        mid = 2*(M\rhs)-x
        vmid = (mid-x)/a-v
        history = mid+B_BDF*(mid-x)
        speed = vmid+B_BDF*(vmid-v)
        a = C2*h
        M = SymTridiagonal(1 .+ a^2 .*d,a^2 .*e)
        rhs = history+a*speed
        rhs[end] -= a^2*sub[end]*outer
        x = M\rhs
        v = (x-history)/a
    end
    x./model.m
end

function response(model,k,z)
    (;m,omega,W,boundary,u,p,gravity,outer) = model
    row = W[k,:]./m[k]
    start = W*(real.(z).*row)
    drive = W*(imag.(z).*row./omega)
    edge = -outer*dot(boundary,(1 .-real.(z)).*row./omega)
    infall = dot(start,u)
    grav = dot(drive,gravity)
    (;first,last) = model
    plateau = dot(drive[1:first-1],p[1:first-1])
    shoulder = dot(drive[first:last],p[first:last])
    envelope = dot(drive[last+1:end],p[last+1:end])
    total = infall+grav+plateau+shoulder+envelope+edge
    (;total,infall,grav,plateau,shoulder,envelope,edge)
end

function survey(parent,child,out)
    pin = "docs/verification/continuum/angular"
    verify_cloud_inputs(parent,joinpath(pin,"transient/prefix.sha256"),0:27)
    verify_cloud_inputs(child,joinpath(pin,"continued/prefix.sha256"),27:41)
    cfg = Titan.load_config(joinpath(parent,"config.toml"))
    bc = Experiment.read_boundary(joinpath(parent,"boundary.toml"))
    s = archived_cloud_state(parent,cfg,0)
    @assert s.u[1]==s.r[1]==0 && bc.u_outer==s.u[end]
    model = modes(s,cfg,bc)
    alternative = modes(s,cfg,bc; dense=true)
    mkdir(out)
    tracks = [(parts,ones(ComplexF64,s.nz-1)) for parts in (1,2,4,8)]
    dts = Float64[]
    for step in 0:41
        st = archived_cloud_state(step<=27 ? parent : child,cfg,step)
        @assert st.r==s.r
        t = st.time+st.time_lo
        step>0 && push!(dts,st.dt)
        check = direct(model,dts)
        for (parts,z) in tracks
            if step>0
                z .*= amplification.(model.omega.*(st.dt/parts)).^parts
            end
        end
        for k in (119,130,131,132)
            exact = response(model,k,cis.(model.omega.*t))
            other = response(alternative,k,cis.(alternative.omega.*t))
            scheduled = [response(model,k,z) for (_,z) in tracks]
            row = (;step,face=k,t,measured=st.u[k+1],exact=exact.total,direct=check[k],
                    dense=other.total,twice=scheduled[2].total,four=scheduled[3].total,
                    eight=scheduled[4].total,scheduled[1]...)
            Experiment.append_row(joinpath(out,"response.csv"),row)
            if step in (27,39) && k==119
                z = last(first(tracks))
                weights = model.W*(imag.(z).*(model.W[k,:]./model.m[k])./model.omega)
                for i in eachindex(weights)
                    item = (;step,face=i,r_cm=s.r[i+1],accel=model.p[i]/model.m[i],
                            contribution=weights[i]*model.p[i])
                    Experiment.append_row(joinpath(out,"sources.csv"),item)
                end
            end
        end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    survey(ARGS...)
end
