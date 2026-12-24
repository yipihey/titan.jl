# Difference the actual, equal-clock refinement endpoints before rounding.
include("graded_branch_energy.jl")
import ForwardDiff as FD

# Evaluate the local differential at either endpoint. Separate temperature
# and nuclear composition from the remaining gas and radiation inputs.
function gas_tangent(st,cols,a,b,k,cfg)
    seed(x,l,h) = FD.Dual(x,0.,0.,h-l)
    nuclear(x,l,h) = FD.Dual(x,0.,h-l,0.)
    field(key,f=seed) = f.(view(getproperty(st,key),:,k),view(getproperty(a.st,key),:,k),
                       view(getproperty(b.st,key),:,k))
    H,He1,He2 = map(cols,a.cols,b.cols) do x,l,h
        isnothing(x) ? nothing : seed(x[k],l[k],h[k])
    end
    rho = seed(st.rho[k],a.st.rho[k],b.st.rho[k])
    T = FD.Dual(st.T[k],b.st.T[k]-a.st.T[k],0.,0.)
    _,u,_,_ = R._eval_eos_cr(rho,T,cfg;Y_nuc=field(:Y_nuc,nuclear),x_chem=field(:x_chem),
        E_g=field(:E),dr=st.r[k+1]-st.r[k],N_col_H=H,N_col_He1=He1,N_col_He2=He2)
    FD.partials(u)
end

function front_storage(lit,root,replay,out,trial=nothing)
    replay_tables(lit,root)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    cfg.mesh.mode==:eulerian && cfg.convection.enabled && cfg.hydro.gravity==:newtonian ||
        error("Expected a fixed spherical cloud")
    rows = readlines(joinpath(replay,"resolution.csv"))
    header = split(first(rows),',')
    step = parse(Int,split(rows[2],',')[1])
    ref,c = load_checkpoint(joinpath(root,"ck",@sprintf("ck_%09d.h5",step)))
    c==cfg && ref.step==step && ref.r[1]==0 || error("Invalid reference")
    control = ref
    if !isnothing(trial)
        # Bind the independent trial to the same archived start and clock.
        initial = joinpath(root,"ck",@sprintf("ck_%09d.h5",step-1))
        hashes = only(readlines(joinpath(replay,"trial.csv"))[2:end])
        hashes==join((step,Experiment.digest(initial),Experiment.digest(trial)),',') ||
            error("Wrong trial or initial checkpoint")
        control,cc = load_checkpoint(trial)
        cc==cfg && control.step==step || error("Invalid trial reference")
    end
    mkdir(out)
    previous = nothing
    for line in rows[2:end]
        record = Dict(zip(header,split(line,',')))
        bins = parse(Int,record["bins"])
        st,config = load_checkpoint(joinpath(replay,"bins-$bins.h5"))
        config==cfg && st.r==ref.r && refinement_clock(st)==refinement_clock(ref) &&
            st.step==step-1+parse(Int,record["accepted"]) || error("Incompatible endpoint")
        if previous===nothing
            bins==1 && isequal(st,control) || error("Control differs from reference")
        end
        current = (;st,cols=state_lyman_cols(st,cfg),shells=shell_energies(st,cfg,bc.ext_halo))
        if previous!==nothing
            for k in 1:st.nz
                row = storage_increment(previous.shells[k],current.shells[k],step,k,st.T[k])
                row.ordinary==row.thermal || error("Standalone EOS mismatch")
                Experiment.append_row(joinpath(out,"increments.csv"),(;bins,row...))
                if k>st.nz-10
                    left,right = map((previous,current)) do endpoint
                        gas_tangent(endpoint.st,endpoint.cols,previous,current,k,cfg)
                    end
                    all(isfinite,left) && all(isfinite,right) || error("Invalid EOS derivative")
                    dt = st.T[k]-previous.st.T[k]
                    Experiment.append_row(joinpath(out,"outer.csv"),(;bins,k,dT=dt,
                        temperature=row.mass*left[1],nuclear=row.mass*left[2],other=row.mass*left[3],
                        end_temperature=row.mass*right[1],end_nuclear=row.mass*right[2],end_other=row.mass*right[3]))
                end
            end
        end
        previous = current
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    setprecision(256) do
        front_storage(ARGS...)
    end
end
