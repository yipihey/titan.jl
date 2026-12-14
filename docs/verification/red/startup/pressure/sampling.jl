# Offline sensitivity to tied vertices of the measured red density curve.
# Rebuild each initial model through Titan. No saved state is modified.
include("acoustic.jl")
include("../../../../../scripts/replay_tables.jl")
using Titan.Constants: R_SUN
using Titan.ABN02: build_abn02_state, load_abn02_csv

function trial_csv(path,variant,out)
    nr,n = load_abn02_csv(path)["n_r"]
    # The first pair defines the flat core. Two further pairs are equal
    # on the declining part. Compare retaining both, one, or neither.
    @assert findall(iszero,diff(n))==[1,3,5]
    skip = variant==:first ? (3,4) : variant==:second ? (5,6) :
           variant==:both ? (3,4,5,6) : ()
    file = joinpath(out,"$variant.csv")
    open(file,"w") do io
        for line in eachline(path)
            if startswith(line,"n_r,")
                r = parse(Float64,split(line,',')[2])
                any(i->nr[i]==r,skip) && continue
            end
            println(io,line)
        end
    end
    file
end

function velocity(model,z)
    (;m,omega,W,boundary,u,p,gravity,outer) = model
    c = real.(z)
    W*(c.*(W'*u)+(imag.(z).*(W'*(p+gravity))-outer*(1 .-c).*boundary)./omega)./m
end

function variation(parent,child,path,out)
    pin = "docs/verification/continuum/angular"
    verify_cloud_inputs(parent,joinpath(pin,"transient/prefix.sha256"),0:27)
    verify_cloud_inputs(child,joinpath(pin,"continued/prefix.sha256"),27:41)
    cfg = Titan.load_config(joinpath(parent,"config.toml"))
    tables = replay_tables(path,cfg)
    first = archived_cloud_state(parent,cfg,0)
    steps = [archived_cloud_state(i<=27 ? parent : child,cfg,i) for i in 1:41]
    mkdir(out)
    original = Titan.ABN02._figure(:red)
    for variant in (:original,:first,:second,:both)
        csv = trial_csv(original,variant,out)
        for nz in (200,399)
            prob = build_abn02_state(;nz,epoch=:red,cloud_msun=20000.,red_density=true,
                transient_ir=true,mesh_mode=:eulerian,solver=cfg.solver,include_dm=true,
                include_convection=true,include_nucnet=true,include_neutrinos=true,
                inner_radius=0.03*R_SUN,h2_tables=tables,csv_path=csv)
            s = prob.st
            if variant==:original && nz==200
                # Population arrays are populated later by initialize_h2!.
                # build_old_stage uses none of those populations.
                for field in fieldnames(typeof(first))
                    field==:h2_pops && continue
                    isequal(getfield(first,field),getfield(s,field)) ||
                        error("Launch mismatch in $field")
                end
            end
            @assert s.r[1]==s.u[1]==0 && all(<(0),s.u[2:end]) && all(>(0),diff(s.m))
            @assert (nz==200 ? s.r : [0.;s.r[2:2:end]])==first.r
            model = modes(s,cfg,prob.bc)
            k = nz==200 ? 119 : 237
            shared = nz==200 ? (2:201) : (2:2:400)
            massdiff = maximum(abs.(s.m[shared]./first.m[2:end].-1))
            for i in model.first:model.first+(nz==200 ? 9 : 18)
                row = (;variant,nz,face=i,r_cm=s.r[i+1],rho=s.rho[i],mass_g=s.m[i+1],
                       relative_mass_max=massdiff,total_mass_g=s.m[end],pressure=model.p[i]/model.m[i])
                Experiment.append_row(joinpath(out,"initial.csv"),row)
            end
            schedule = ones(ComplexF64,nz-1)
            for st in steps
                schedule .*= amplification.(model.omega.*st.dt)
                v = velocity(model,schedule)
                exact = velocity(model,cis.(model.omega.*st.time))
                peak = argmax(view(v,1:model.first))
                row = (;variant,nz,step=st.step,time_s=st.time,k,scheduled=v[k],exact=exact[k],
                        peak_face=peak,peak_cm_s=v[peak],exact_peak_cm_s=maximum(exact[1:model.first]))
                Experiment.append_row(joinpath(out,"trial.csv"),row)
            end
        end
    end
end
variation(ARGS...)
