# A fresh process per probe. Read only complete intervals. Recompute
# instantaneous rates using the same chemistry as the intervening solve.
include("cloud_energy.jl")
include("cloud_colliders.jl")
include("verified_cloud.jl")
include("replay_tables.jl")
include("cloud_hd_probe.jl")
using ForwardDiff
using Titan.Constants: K_BOLTZ, M_H, M_D, D0_HD_ERG, D0_H2_ERG
import Titan.PrimordialNet as Net

function exchange_diagnostic(T,s)
    # Progress q (cm⁻³) converts D + H₂ to HD + H. Charge, nuclei and
    # the number of atoms and molecules are constant on this path.
    (;nH,nH2,nHp,nD,nDp,nHD,nHe,nHep,nHepp) = s
    f(q) = Titan.FreeEnergyEOS.f_total(T,nH2-q,nH+q,nHp,nHe,nHep,nHepp;
                                        nD=nD-q,nDp,nHD=nHD+q)
    affinity = ForwardDiff.derivative(f,0.)/(K_BOLTZ*T)
    quotient = (nHD/nD)*(nH/nH2)
    eos = quotient*exp(-affinity)
    binding = exp((D0_HD_ERG-D0_H2_ERG)/(K_BOLTZ*T))
    analytic = binding*((M_H+M_D)/(2M_D))^1.5
    # Check at the precision of the standard chemistry export.
    Float32(analytic)==Float32(eos) || error("Helmholtz exchange derivative disagrees")
    ion = (Net.hd_k50(T)/Net.hd_k51(T))*(Net.hd_k52(T)/Net.hd_k53(T))
    (;quotient,eos,binding,ion,fit=Net.hd_k54(T)/Net.hd_k55(T))
end

function endpoints(lit,root,pin,out,trial,model,steps)
    verify_cloud_inputs(root,pin,sort!(unique(vcat(steps.-1,steps))))
    ref,cfg,bc = Experiment.restore(root)
    L = Experiment.check_layout(ref,cfg)
    replay_tables(lit,cfg)
    ispath(out) && error("Refusing existing output")
    for k in steps
        expected = archived_cloud_state(root,cfg,k)
        st,c = load_checkpoint(joinpath(trial,string(k),"bins-1.h5"))
        c==cfg && st.r==expected.r && (st.time,st.time_lo)==(expected.time,expected.time_lo) ||
            error("Incompatible endpoint")
        model=="control" && !isequal(st,expected) && error("Control diverged")
        (;w,sink) = gas_endpoint(st,cfg,bc,L,1)
        sp = colliders(st,cfg,1)
        ch = sink[:h2_sources][1]
        total = w.dx_dt[I_H2,1]*sp.nH_tot/2
        hd = w.dx_dt[I_HD,1]*sp.nD_tot
        rel(a,b) = maximum(abs,(a.-b)./b)
        dx(i) = maximum(abs,st.x_chem[i,:]-expected.x_chem[i,:])
        row = (;step=k,model,accepted=st.step-k+1,time_s=st.time,time_lo_s=st.time_lo,
               T=st.T[1],rho=st.rho[1],xH2=st.x_chem[I_H2,1],xHD=st.x_chem[I_HD,1],
               max_dT_rel=rel(st.T,expected.T),max_drho_rel=rel(st.rho,expected.rho),
               max_du_cm_s=maximum(abs,st.u-expected.u),max_dxH2=dx(I_H2),max_dxHD=dx(I_HD),
               h2_three=ch.neutral,h2_exchange=ch.hd,h2_net=total,hd_net=hd,
               exchange_diagnostic(st.T[1],sp)...)
        all(v -> v isa String || isfinite(v),values(row)) || error("Nonfinite diagnostic")
        Experiment.append_row(out,row)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    lit,root,pin,out,trial,model,rest... = ARGS
    steps = parse.(Int,rest)
    sha = hd_probe(model)
    if model!="control"
        meta = Experiment.TOML.parsefile(joinpath(trial,"probe.toml"))
        meta["model"]==model && meta["kinetics_sha256"]==sha &&
            meta["prefix_sha256"]==Experiment.digest(pin) && issubset(steps,meta["steps"]) ||
            error("Mismatched trial")
    end
    Base.invokelatest(endpoints,lit,root,pin,out,trial,model,steps)
end
