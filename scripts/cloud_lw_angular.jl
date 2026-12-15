# Fixed-state experiment, never used by advance_step!. Observe separate
# terms of the existing non-LTE atomic rates and repeat the angular sweep.
include("cloud_energy.jl")
include("verified_cloud.jl")
include("replay_tables.jl")
using Titan.BezierVEF: bezier_eddfac!
using Titan.MultigroupOpacity: vef_source
using Titan.MultigroupRad: planck_group_fracs!
using LinearAlgebra: BLAS

const atomic_terms=Dict{NTuple{3,Float64},NTuple{4,Float64}}()

function record_atom(T,E,net,terms)
    key=(T,E,net)
    t=Tuple(terms)
    get!(atomic_terms,key,t)==t || error("Ambiguous atomic source")
end

function install_observer(root)
    path="src/kinetics/AtomSolve.jl"
    file=joinpath(pkgdir(Titan),path)
    Experiment.digest(joinpath(root,"source",path))==Experiment.digest(file)==
        "8c29409460ac2a922a3dbdbf506076c9dcc54940d78dcc164a4d4424336d74ae" ||
        error("Unrecognized atomic solver")
    body=join(readlines(file)[335:750],"\n")
    # Count each term alongside its original contribution. Skip the
    # no-opacity path. Include both directions of two-photon processes.
    for (key,insert) in (
        "# 9. Exact per-group"=>"audit = (S===Float64 && ng==6) ? zeros(4) : nothing\n        # 9. Exact per-group",
        "dL = ln.ΔE * bA *"=>"if g==3 && audit!==nothing
                    audit[1] += ln.ΔE*bA*n_lev[ln.u]
                    audit[2] += ln.ΔE*bA*(n_lev[ln.l]*ln.g_ratio*w_ul-n_lev[ln.u])*nbar
                end
                dL = ln.ΔE * bA *",
        "dL = tp.ΔE * tp.A2 *"=>"if g==3 && audit!==nothing
                    audit[3] += tp.ΔE*tp.A2*n_lev[tp.u]
                    audit[4] += tp.ΔE*tp.A2*n_lev[tp.l]*rev
                end
                dL = tp.ΔE * tp.A2 *",
        "# 10. Exact per-group"=>"audit===nothing || Main.record_atom(Ts,E_g[3],Λ_bb_g[3],audit)\n        # 10. Exact per-group")
        count(key,body)==1 || error("Changed atomic rate expression")
        body=replace(body,key=>insert)
    end
    Base.include_string(Titan.ModelAtom,body,file)
end

function angular(st,w,emission,absorption)
    n=st.nz
    chi,S=zeros(n),zeros(n)
    for k in 1:n
        ρ=st.rho[k]
        χ=w.chi_m[3,k]*ρ+absorption[k]
        χ>=0 || error("Net angular gain at shell $k")
        chi[k]=χ
        S[k]=vef_source(w.emiss[3,k]+emission[k]/ρ,w.kap_P[3,k]+absorption[k]/ρ,
                        w.sig_s_m[3,k],st.E[3,k],ρ,st.T[k])
    end
    all(isfinite,chi) && all(isfinite,S) || error("Nonfinite angular coefficients")
    f,h=zeros(n),zeros(n+1)
    res=bezier_eddfac!(f,h,st.r,chi,S;I_in=0.,I_out=0.,inner_reflect=true,
                       outer_reflect=false,spherical=true)
    (;f,h,g=res.g_out,chi,S)
end

function observe(st,cfg,bc,out,label)
    L=Experiment.check_layout(st,cfg)
    g=3
    rad=cfg.radiation
    temp=bc.T_rad_outer>=0 ? bc.T_rad_outer : rad.t_cmb
    L.ng==6 && rad.edges_ev[2]<11.3<rad.edges_ev[3] &&
        bc.rad_inner===:reflect && bc.rad_outer===:cmb &&
        planck_group_fracs!(zeros(L.ng),temp,L.ng,rad.edges_ev)[g]==0 ||
        error("Expected a zero LW bath")
    w=cloud_snapshot(st,cfg,bc,L).w
    n=st.nz
    zeroes=zeros(n)
    original=angular(st,w,zeroes,zeroes)
    original.h==w.h_edd[g,:] && original.f==w.f_edd[g,:] &&
        original.g==w.g_out[g] || error("Original formal sweep differs")
    emission,absorption=zeros(n),zeros(n)
    parts=map(1:n) do k
        trip=w.cr_trips[k]
        rates=map(a->a.Λ_bb_g[g],(trip.H,trip.He1,trip.He2))
        net=rates[1]+rates[2]+rates[3]
        net==w.Λ_line[g,k] || error("Unidentified line power")
        E=st.E[g,k]
        E>0 || error("Cannot infer extinction at zero energy")
        terms=map(x->atomic_terms[(st.T[k],E,x)],rates)
        sp,ind,two,rev=ntuple(i->sum(t[i] for t in terms),4)
        emission[k]=sp+two
        absorption[k]=(ind+rev)/(C_LIGHT*E)
        (;net,sp,ind,two,rev)
    end
    trial=angular(st,w,emission,absorption)
    for k in 1:n
        j=k+1
        row=(;label,step=st.step,k,r=st.r[j],T=st.T[k],rho=st.rho[k],E=st.E[g,k],
             F=st.F[g,j],parts[k]...,absorption=absorption[k],
             continuum=w.emiss[g,k]*st.rho[k],
             scatter=st.rho[k]*w.sig_s_m[g,k]*C_LIGHT*st.E[g,k],
             chi=original.chi[k],source=original.S[k],f=original.f[k],h=original.h[j],
             changed_chi=trial.chi[k],changed_source=trial.S[k],changed_f=trial.f[k],changed_h=trial.h[j])
        Experiment.append_row(out,row)
    end
    println("Verified original angular moments at ",label," step ",st.step)
    flush(stdout)
end

function run(lit,root,pin,out,inputs)
    cfg=load_config(joinpath(root,"config.toml"))
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    replay_tables(lit,cfg)
    ispath(out) && error("Output exists")
    for (i,path) in enumerate(inputs)
        step=tryparse(Int,path)
        if isnothing(step)
            s,c=load_checkpoint(path)
            c==cfg || error("Different config")
        else
            verify_cloud_inputs(root,pin,[step])
            s=archived_cloud_state(root,cfg,step)
        end
        observe(s,cfg,bc,out,i)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    Threads.nthreads()==BLAS.get_num_threads()==1 || error("Use one thread")
    length(ARGS)>=5 || error("Expected TABLES RUN PIN NEW_CSV STEP_OR_SNAPSHOT...")
    install_observer(ARGS[2])
    Base.invokelatest(run,ARGS[1:4]...,ARGS[5:end])
end
