# Material test, independent of the managed trajectory's angular update.
# Sample each saved endpoint once. Hold it over both positive quadrature
# intervals to reproduce the storage workload without inventing TR data.
include("cloud_energy.jl")
include("verified_cloud.jl")
include("replay_tables.jl")
using Titan.Residuals: _ir_coefficients!
using Titan.Trbdf2: GAMMA, B_BDF, C2
using HDF5

function endpoints(tables,root,pin,early,path)
    ispath(path) && error("Need fresh output")
    state,cfg,bc=Experiment.restore(root;exact_runtime=true)
    L=Experiment.check_layout(state,cfg)
    last=state.step
    verify_cloud_inputs(root,pin,0,last)
    replay_tables(tables,cfg)
    initial=archived_cloud_state(root,cfg,0)
    bath=initial.E[1,1]
    all(==(bath),initial.E[1,:]) && iszero(initial.ir_history) || error("Need uniform bath")
    lengths=zeros(2last)
    χ=zeros(state.nz,last)
    q=similar(χ)
    for step in 1:last
        s=archived_cloud_state(root,cfg,step)
        initial.r==s.r && s.dt>0 || error("Changed grid or clock")
        w=cloud_snapshot(s,cfg,bc,L).w
        w.Tθ==s.T && w.dθ==s.rho || error("Wrong snapshot")
        _ir_coefficients!(view(χ,:,step),view(q,:,step),w,bc,bath,true)
        lengths[2step-1]=GAMMA*s.dt*(1+B_BDF)*C_LIGHT
        lengths[2step]=C2*s.dt*C_LIGHT
        step%100==0 && println("Sampled ",step)
    end
    all(isfinite,q) && all(x->0<=x<Inf,χ) || error("Invalid sources")
    h5open(early,"r") do f
        read(f,"r_cm")==initial.r && bath==read(f,"bath_erg_cm3") || error("Changed inputs")
        clock=read(f,"cdt_cm")
        clock==lengths[1:length(clock)] || error("Changed quadrature")
        for (key,x) in (("chi_cm_inv",χ),("emit_erg_cm4",q))
            expected=read(f,key)[:,2:2:end]
            observed=x[:,1:size(expected,2)]
            expected==observed || error("Endpoint $key differs from the coupled record")
            println(key," samples verified ",length(expected))
        end
    end
    verify_cloud_inputs(root,pin,0,last)
    h5open(path,"w") do f
        f["format"]="titan-endpoint-ir-v1"
        f["manifest_sha256"]=Experiment.digest(pin)
        f["r_cm"]=initial.r
        f["bath_erg_cm3"]=bath
        f["cdt_cm"]=lengths
        f["chi_cm_inv"]=χ
        f["emit_erg_cm4"]=q
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && endpoints(ARGS...)
