# Standalone Run 108 experiment. Never include in a worker or test suite.
include("graded_line_options.jl")
import Titan.PrimordialNet as P

function install_reverse_trial(cfg)
    par = Titan.Residuals.eos_parameters(cfg.microphysics)
    file = joinpath(pkgdir(Titan),"src","kinetics","PrimordialNet.jl")
    Experiment.digest(file)=="a7f9d9e052770017aef2b87ee177415efe5935efee48eb1b8ead4cff19d07898" ||
        error("Expected Run 108 kinetics")
    @eval P begin
        @inline function trial_reverse(T,eq,energy,lnK,x)
            # Outside normal products keep the archived underflow semantics.
            pval(x)>0 && abs(pval(lnK))<680 || return _xexp(lnK,x)
            l = _lam3(M_H,T)
            ratio = _lam3(2.0*M_H,T)/(l*l)
            z = lnZ_H2(T,zero(T);par=$par)
            shift = eq.dμ[1]-2.0*eq.dμ[2]
            binding = energy/(K_BOLTZ*T)
            reconstructed = log(ratio)+2.0*eq.lnZH_id-z+shift-binding
            pval(reconstructed)==pval(lnK) || error("Unexpected partition function")
            v = x*(ratio*exp(2.0*eq.lnZH_id-z+shift-binding))
            floatmin(Float64)<=pval(v)<=floatmax(Float64) ? v : _xexp(lnK,x)
        end
    end
    raw = read(file,String)
    for (name,old,new) in (
        ("_neutral_h2","_xexp(eqk.lnK_H2, nH2)","trial_reverse(T,eqk,D0_H2_ERG,eqk.lnK_H2,nH2)"),
        ("_deuterium_rates","_xexp(lnK_HD, nHD)","trial_reverse(T,eqk,D0_HD_ERG,lnK_HD,nHD)"))
        start = first(findfirst("@inline function "*name*"(",raw))
        stop = last(findnext("\nend\n",raw,start))
        body = raw[start:stop]
        count(old,body)==1 || error("Changed neutral channel")
        Base.include_string(P,replace(body,old=>new),file)
    end
end

function run_reverse_step(lit,root,out,mode)
    mode in ("control","factored") || error("Expected control or factored")
    tables = replay_tables(lit,root)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    latest.step>=640 || error("Missing reference")
    mkdir(out)
    function checkpoint(i)
        file = joinpath(root,"ck",@sprintf("ck_%09d.h5",i))
        s,c = load_checkpoint(file)
        s.step==i && c==cfg || error("Invalid checkpoint")
        Experiment.append_row(joinpath(out,"inputs.csv"),(;step=i,sha=Experiment.digest(file)))
        s
    end
    initial,ref = checkpoint(639),checkpoint(640)
    mode=="factored" && install_reverse_trial(cfg)
    first_state = nothing
    for label in (mode=="control" ? ("cold","control") : ("warmup","factored"))
        result = Base.invokelatest(line_trial,tables,initial,ref,cfg,bc,out,label)
        isnothing(result) && error("Changed physical interval")
        st = result.st
        if isnothing(first_state)
            first_state = st
            save_checkpoint(joinpath(out,"trial.h5"),st,cfg)
        else
            isequal(first_state,st) || error("Nonrepeatable endpoint")
        end
        Experiment.append_row(joinpath(out,"controller.csv"),
            (;label,st.dt_next,max_HD=maximum(abs,st.x_chem[P.I_HD,:].-ref.x_chem[P.I_HD,:]),
              rejected_newton=st.ctrl.n_reject_newton-initial.ctrl.n_reject_newton,
              rejected_error=st.ctrl.n_reject_err-initial.ctrl.n_reject_err))
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && run_reverse_step(ARGS...)
