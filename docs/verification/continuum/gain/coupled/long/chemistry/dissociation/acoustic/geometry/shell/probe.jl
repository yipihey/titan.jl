# Use exactly the initial states in the solver checkout under test.
using Titan, Titan.Constants, Titan.Residuals
include(joinpath(pkgdir(Titan),"test","test_gravity_work.jl"))
using .GravityWorkTests: uniform_sphere, model, ideal_config

for n in (12,24)
    s,cfg = uniform_sphere(n)
    frame = Titan.ExplorerFrame.explorer_frame(s,cfg;bc=BoundarySpec())
    fields = Dict(k=>v for (k,_,v) in frame.fields)
    pressure = fields["mom_pressure"][1:end-1]
    gravity = fields["mom_gravity"][1:end-1]
    P = s.rho .* (K_BOLTZ/M_H) .* s.T
    dm = diff(s.m)
    err = abs.(pressure+gravity)
    scale = [eps()*(P[i]+P[i+1])*8π*s.r[i+1]^2/(dm[i]+dm[i+1]) for i in eachindex(gravity)]
    println("momentum ",n," ",maximum(err./abs.(gravity))," ",maximum(err./scale),
            " ",Float32.(pressure)==-Float32.(gravity))
end

for shape in (:uniform,:smooth), weight in (:node,:shell)
    s,_ = shape===:uniform ? uniform_sphere(24) : model(true)
    cfg = ideal_config(true,weight)
    s.u[2:end-1] .= -1e5 .* sinpi.(s.r[2:end-1]./s.r[end])
    old = build_old_stage(s,cfg)
    s.T .*= 1.001
    L = EqLayout(cfg)
    fixed = [L.ir,L.iu,s.nz*L.neqn+L.ir,s.nz*L.neqn+L.iu]
    for fix_density in (false,true)
        ids = fix_density ? vcat(fixed,collect(L.id:L.neqn:(s.nz*L.neqn))) : fixed
        c = nkcheck(s,old,cfg,BoundarySpec(),10.,0.5;fixed_dofs=ids)
        println("jac ",shape," ",weight," ",fix_density," ",c.max_rel_err,
                " ",c.per_eq_max[L.id]," ",c.worst_eq)
    end
end
