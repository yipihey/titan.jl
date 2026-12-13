# Compare ambient gradients in two initial clouds without advancing time.
# Use the solver with the evolved ambient stress to evaluate both limits.
include("cloud_contrast.jl")
include("parcel_response.jl")
using Titan.Constants: PC_CM

function onset(root,klist)
    s,cfg = load_checkpoint(joinpath(root,"ck","ck_000000000.h5"))
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    s.step==0 && all(iszero,s.w) && all(i->1<=i<s.nz,klist) ||
        error("Expected fresh cloud and interior faces")
    L = Experiment.check_layout(s,cfg)
    (;w) = gas_endpoint(s,cfg,bc,L,maximum(klist)+1)
    par = _tdc_par(cfg)
    for k in klist
        c = contrast_row(s,cfg,bc,w,k)
        function material(i)
            parcel(w,i,cfg,bc.ext_halo,s.ngroups,s.nspecies).full
        end
        a,b = material(k),material(k+1)
        for (kind,pl,pr) in ((:equilibrium,a.P,b.P),(:evolved,w.Pambient_z[k],w.Pambient_z[k+1]))
            face = face_response(w,k,a,b,cfg,bc.ext_halo,par;ambient=(pl,pr))
            if kind==:evolved
                face.local_acc==c.local_acc || error("Incorrect initial acceleration")
            end
            # With w=0 the loss and quadratic drag vanish. Derive the
            # local forcing directly from the density and pressure slopes.
            d = log(s.rho[k+1]/s.rho[k])
            p = log(pr/pl)/((a.gam1+b.gam1)/2)
            dr = w.rcθ[k+1]-w.rcθ[k]
            hp = (pl+pr)/(2*c.rho*c.g)
            ell = cfg.convection.alpha_mlt*(hp*c.r_cm/(hp+c.r_cm))
            accel = c.g*ell/(8dr)*(d-p)
            isapprox(accel,face.local_acc;rtol=16eps()) || error("Drive mismatch")
            row = (;grid=basename(root),face=k,r_pc=c.r_cm/PC_CM,kind,dlnrho=d,
                   dlnp_over_gamma=p,ell_over_dr=ell/dr,deficit=4*accel/c.g,face.local_acc)
            println(join(values(row),','))
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    println("run,face,r_pc,background,dlnrho,dlnp_over_gamma,ell_over_dr,deficit,local_acc")
    for root in ARGS
        onset(root,76:87)
    end
end
