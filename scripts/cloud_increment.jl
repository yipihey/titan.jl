# Resolve the internal exchange hidden by the cloud's integrated energy.
include("experiment.jl")
using Titan
using Titan.EnergyLedger: NNUC_NS, _energy_components, eval_eos, state_lyman_cols, zone_volume

function shell_energies(st, cfg)
    H, He1, He2 = state_lyman_cols(st, cfg)
    map(1:st.nz) do k
        r, R = st.r[k], st.r[k+1]
        # Older checkpoints and solvers have no density remainder.
        tail = hasproperty(st,:rho_lo) && !isempty(st.rho_lo) ? st.rho_lo[k] : 0.
        m = (BigFloat(st.rho[k])+tail)*zone_volume(r,R,true)
        _, e, _ = eval_eos(st.rho[k],st.T[k],cfg;
            Y_nuc=st.nnuc == NNUC_NS ? view(st.Y_nuc,:,k) : nothing,
            x_chem=view(st.x_chem,:,k), E_g=view(st.E,:,k), dr=R-r,
            N_col_H=isnothing(H) ? nothing : H[k],
            N_col_He1=isnothing(He1) ? nothing : He1[k],
            N_col_He2=isnothing(He2) ? nothing : He2[k])
        (;energy=m*e, spacing=m*eps(e))
    end
end

function exchange(root, probe, out)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    a,ca = load_checkpoint(joinpath(root,"ck/ck_000000136.h5"))
    b,cb = load_checkpoint(probe)
    @assert a.step == 136 && b.step == 137 && a.r == b.r && ca == cb == cfg
    @assert a.nnuc == b.nnuc && a.nspecies > 0 && cfg.mesh.geometry == :spherical
    x,y = shell_energies(a,cfg),shell_energies(b,cfg)
    delta = [q.energy-p.energy for (p,q) in zip(x,y)]
    s,t = (_energy_components(st,cfg,bc.ext_halo) for st in (a,b))
    d = map((p,q)->Float64(q-p),s,t)
    @assert isapprox(Float64(sum(delta)),d.E_int;rtol=1e-12)
    @assert !ispath(out)
    row = (;d...,gas83=Float64(delta[83]),gas84=Float64(delta[84]),
           sum_abs=Float64(sum(abs,delta)),changed=count(!iszero,delta),
           spacing83=Float64(x[83].spacing),spacing84=Float64(x[84].spacing),
           dt=b.dt,clock=b.time-a.time)
    Experiment.append_row(out,row)
    println(row)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    exchange(ARGS...)
end
