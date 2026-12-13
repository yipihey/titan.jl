# Frozen-background timing experiment on verified Eulerian states.
# Only one face speed varies at a time. No state is advanced or written.
include("cloud_eddy_diffusion.jl")

# Positive part of the exact solution of w' = a - b*w - c*w².
# At zero with a ≤ 0 the complementarity condition holds the speed at
# zero. For negative discriminant stop at first contact, before the pole.
function exact_speed(w,dt,a,b,c)
    w >= 0 && b >= 0 && c > 0 && dt > 0 || error("Invalid eddy scales")
    disc = b*b+4a*c
    if disc < 0
        d = sqrt(-disc)
        angle = atan(2c*w+b,d) - d*dt/2
        return angle <= atan(b,d) ? zero(w) : (d*tan(angle)-b)/(2c)
    end
    d = sqrt(disc)
    root = iszero(a) ? zero(a) : 2a/(b+d)
    z = w-root
    integral = iszero(d) ? dt : -expm1(-d*dt)/d
    max(zero(w),root+z*exp(-d*dt)/(1+c*z*integral))
end

# Solve x = history + h*f(θ*x+(1-θ)*history) analytically, using
# the constrained solution x = 0 if the residual at zero is nonnegative.
function stage_speed(history,h,θ,a,b,c)
    v = (1-θ)*history
    rhs = history + h*(a-v*(b+c*v))
    rhs <= 0 && return zero(rhs)
    linear = 1+h*θ*(b+2c*v)
    2rhs/(linear+sqrt(linear^2+4h*c*θ^2*rhs))
end

function forecast(w,dt,a,b,c,θ)
    t = Titan.Trbdf2
    mid = stage_speed(w,t.GAMMA*dt,θ,a,b,c)
    final = stage_speed(t._cb(mid,w),t.C2*dt,1.,a,b,c)
    (;mid,final)
end

function timing_row(s,ws,dt,par,j)
    M = (ws.dmn[j-1]+ws.dmn[j])/2
    w = s.w[j]
    # At fixed neighbours, the conservative diffusion stencil gives
    # K*w_neighbour*(w_neighbour-w)/M. Upwind transport contributes
    # only incoming mass fluxes after the continuity subtraction.
    function rates(k,side)
        K = par.α_t*ws.Azθ[k]*s.rho[k]*ws.ell_z[k]/(s.r[k+1]-s.r[k])
        incoming = max(0.,side*(ws.dmdt[k]+ws.dmdt[k+1])/2)
        v = s.w[j-side]
        (;v,diff=K*v/M,adv=incoming/M)
    end
    l,r = rates(j-1,1),rates(j,-1)
    diff = l.diff*(l.v-w) + r.diff*(r.v-w)
    adv = l.adv*(l.v-w) + r.adv*(r.v-w)
    ell = ws.ell_if[j]
    a0 = ws.a_if[j]^2*ws.sup_if[j]/ell
    b0 = 2ws.U_if[j]*ws.a_if[j]/ell
    c = 1/ell
    a = a0 + (l.diff+l.adv)*l.v + (r.diff+r.adv)*r.v
    b = b0 + (l.diff+l.adv) + (r.diff+r.adv)
    exact = Float64(exact_speed(BigFloat.((w,dt,a,b,c))...))
    old = forecast(w,dt,a,b,c,1.)
    trial = forecast(w,dt,a,b,c,0.5)
    row = (;step=s.step,zone=j-1,time_s=s.time,dt,w,adv,diff,a,b,c,exact,
           endpoint_mid=old.mid,endpoint=old.final,midpoint_mid=trial.mid,midpoint=trial.final)
    all(isfinite,values(row)) || error("Nonfinite timing diagnostic")
    row
end

# Substitute each predicted root into the solver's actual speed equation.
# Freeze every other speed. The dual mass and mass flux are instantaneous
# inputs here, so retain the solver's continuity subtraction.
function check_stages(s,ws,par,x)
    j = x.zone+1
    G = TDCGeom(s.nz,s.r,ws.Azθ,ws.dmn,ws.dmn,ws.dmdt,ws.dVdt_tdc)
    B = TDCBack(ws.a_if,ws.U_if,ws.sup_if,ws.ell_if,s.rho,ws.ell_z)
    old,w,stage,F = copy(s.w),copy(s.w),copy(s.w),similar(s.w)
    function residual(history,root,h,θ)
        old[j],w[j] = history,root
        stage[j] = v = θ*root+(1-θ)*history
        tdc_F!(F,w,old,G,B,h,par;wθ=stage)
        # Account for cancellation between velocity advection and
        # the continuity correction, including outgoing flows.
        scale = abs(history)+root+h*(abs(x.a)+x.b*v+x.c*v^2)
        M = (ws.dmn[j-1]+ws.dmn[j])/2
        for k in (j-1,j)
            flow = abs(ws.dmdt[k]+ws.dmdt[k+1])/2
            scale += h*flow*(stage[k]+stage[k+1]+v)/M
        end
        err = root > 0 ? abs(F[j]) : max(0.,-F[j])
        iszero(scale) && iszero(err) ? 0. : err/scale
    end
    t = Titan.Trbdf2
    function pair(mid,final,θ)
        first = residual(x.w,mid,t.GAMMA*x.dt,θ)
        second = residual(t._cb(mid,x.w),final,t.C2*x.dt,1.)
        max(first,second)
    end
    max(pair(x.endpoint_mid,x.endpoint,1.),pair(x.midpoint_mid,x.midpoint,0.5))
end

function timing(root,manifest,out,first,last,n)
    history = readlines(joinpath(root,"solver.csv"))
    split(history[1],',')[1:4] == ["step","time_s","dt_s","mode"] || error("Unknown solver columns")
    trial_replay(root,manifest,out,first,last,n) do s,cfg,bc,L,sink
        ws = _resid_ws(Float64,s.nz,L.ng,L.ns,s.nnuc)
        ws.F_conv == sink[:F_conv] && ws.wθ == s.w && ws.dθ == s.rho &&
            ws.rθ == s.r && all(ws.has_g_tdc[2:end-1]) && minimum(s.w) >= 0 &&
            cfg.convection.fb_eps == 0 || error("Inconsistent convection snapshot")
        step,t,duration,mode = split(history[s.step+2],',')[1:4]
        dt = parse(Float64,duration)
        parse(Int,step) == s.step+1 && parse(Float64,t) == s.time+dt && mode == "trbdf2" ||
            error("Missing following TR-BDF2 step")
        par = Titan.TDC._tdc_par(cfg)
        par.A_s == par.A_d == 1 || error("Unexpected source coefficients")
        errors = map(2:n+1) do j
            row = timing_row(s,ws,dt,par,j)
            Experiment.append_row(joinpath(out,"timing.csv"),row)
            check_stages(s,ws,par,row)
        end
        peak,zone = findmax(errors)
        # The analytic and solver forms evaluate the two transports,
        # buoyancy and drag in different orders. Allow roundoff in the
        # products, sums, root and residual relative to the gross scale.
        peak <= 64eps() || error("Stage mismatch at step $(s.step), zone $zone, $peak")
        Experiment.append_row(joinpath(out,"residuals.csv"),(;step=s.step,zone,peak))
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==6 || error("Expected RUN MANIFEST NEW_OUT FIRST LAST SHELL_COUNT")
    timing(ARGS[1:3]...,parse.(Int,ARGS[4:end])...)
end
