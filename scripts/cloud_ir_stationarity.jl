# Prescribed sources only. Use the same formal disk and constant material
# within each shell as the solver, but initialize its stationary solution
# by independent integration along the chords, without a time term.
include("refine_cloud_step.jl")
include("verified_cloud.jl")
using Titan.Constants: C_LIGHT
using Titan.Residuals: _ir_coefficients!
import Titan.TimeRays as Rays

function steady_segment(I,χ,q,L)
    d = χ*L
    if iszero(d)
        return I+q*L, I+q*L/2
    end
    change = (q/χ-I)*(-expm1(-d))
    I+change, q/χ-change/d
end

function steady_disk(grid,χ,q)
    n = length(χ)
    history = zeros(length(grid.length),4)
    power = zeros(BigFloat,n+1)
    incoming = zeros(BigFloat,n)
    top = 0
    for j in 1:n
        top += n-j+1
        I = BigFloat(0)
        for (d,order) in ((1,n:-1:j),(2,j:n)), k in order
            idx = top-(n-k)
            d==1 && (incoming[k]=I)
            I,avg = steady_segment(I,BigFloat(χ[k]),BigFloat(q[k]),BigFloat(grid.length[idx]))
            history[idx,d] = avg
            history[idx,d+2] = avg-history[idx,d]
            d==2 && (power[k+1] += grid.area[j]*(I-incoming[k]))
        end
    end
    hist = Rays.field(grid,history)
    energy = Rays.moments!(hist,grid)
    # Net emission equals luminosity divergence in every stationary shell.
    loss = grid.volume .* (q .- χ .* energy)
    scale = grid.volume .* (abs.(q) .+ χ .* abs.(energy)) .+
            abs.(power[1:n]) .+ abs.(power[2:n+1])
    # A dark transparent shell can have an identically zero budget.
    defect = maximum(zip(abs.(loss .- diff(power)),scale)) do (gap,den)
        iszero(gap) ? zero(gap) : gap/den
    end
    (;history,energy,power=Float64.(power),defect=Float64(defect))
end

function frozen_step(geo,h,χ,q,dt,sweep=Rays.advance!)
    grid = geo.disk
    stage,tr,bdf = similar(h),similar(h),similar(h)
    out = Rays.field(grid,stage)
    sweep(out,Rays.field(grid,h),grid,χ,q,C_LIGHT*(GAMMA*dt/2),0.)
    # Recover the TR endpoint at θ=1/2 without a scalar moment update.
    Rays.extrapolate!(tr,h,stage,1.)
    Rays.extrapolate!(bdf,h,tr,B_BDF)
    sweep(out,Rays.field(grid,bdf),grid,χ,q,C_LIGHT*(C2*dt),0.)
    stage,out
end

function prescribed(lit,root,pin,window,out,start,j;make_sweep=bath->Rays.advance!)
    prescribed_cases(lit,root,pin,window,start,j,((out,make_sweep),))
end

function prescribed_cases(lit,root,pin,window,start,j,cases)
    verify_cloud_inputs(root,pin,[0,start])
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    0 <= start <= latest.step && 1 < j <= latest.nz || error("Need a saved state and interior face")
    replay_tables(lit,cfg)
    s = archived_cloud_state(root,cfg,start)
    L = Experiment.check_layout(s,cfg)
    old = build_old_stage(s,cfg)
    sink = _line_snapshot(s,old,cfg,bc,L,s.dt_next,1.,nothing)
    w = _resid_ws(Float64,s.nz,L.ng,L.ns,s.nnuc)
    w.rθ==s.r && w.ur==w.uθ && bc.rad_outer==:cmb || error("Need a fixed CMB sphere")
    bath = sink[:ir_bath]
    bath == archived_cloud_state(root,cfg,0).E[1,1] || error("Unexpected bath")
    χ,q = similar(s.rho),similar(s.rho)
    _ir_coefficients!(χ,q,w,bc,bath,true)
    χ == sink[:ir_chi] || error("Extinction differs from the solver")
    geo = old.ir.grid
    exact = steady_disk(geo.disk,χ,q)
    depth(i) = w.dθ[i]*w.chi_m[1,i]*(s.r[i+1]-s.r[i])
    tau_pair = (depth(j-1)+depth(j))/2
    tie = Titan.MultigroupRad.flux_tie_weight(tau_pair,cfg.radiation.flux_tie_lo,cfg.radiation.flux_tie_hi)
    println("Stationary shell balance defect ",exact.defect)
    for (out,make_sweep) in cases
        prescribed_history(window,start,j,out,s,geo,χ,q,bath,exact,tau_pair,tie,make_sweep(bath))
    end
    verify_cloud_inputs(root,pin,[0,start])
end

function prescribed_history(window,start,j,out,s,geo,χ,q,bath,exact,tau_pair,tie,sweep)
    ispath(out) && error("Need a new file")
    A = face_area(s.r[j],true)
    for n in (1,0,2,4), (kind,init) in (("stationary",exact.history),("checkpoint",s.ir_history))
        h = init
        lines = readlines(joinpath(window,"b$n","sequence.csv"))
        col = only(findall(==("dt_s"),split(first(lines),',')))
        for (i,line) in enumerate(lines[2:end])
            dt = parse(Float64,split(line,',')[col])
            h,field = frozen_step(geo,h,χ,q,dt,sweep)
            min_I = minimum((bath+h[i,d])+h[i,d+2] for i in axes(h,1), d in 1:2)
            min_I >= 0 || error("Negative intensity")
            record = (;bins=n,initial=kind,step=start+i,dt_s=dt,face=j,radius_cm=s.r[j],
                      stationary_flux=C_LIGHT*exact.power[j]/A,flux=C_LIGHT*field.power_c[j]/A,
                      stationary_inner=bath+exact.energy[j-1],inner=bath+field.energy[j-1],
                      stationary_outer=bath+exact.energy[j],outer=bath+field.energy[j],
                      min_I,defect=exact.defect,tau_pair,tie)
            Experiment.append_row(out,record)
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    prescribed(ARGS[1:5]...,parse.(Int,ARGS[6:end])...)
end
