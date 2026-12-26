# Compare saved kinetic abundances with a separate H/He free-energy solve.
# No radiation, deuterium or metals in the comparison equilibrium.
include("graded_exchange.jl")

function hot_core(st,cfg)
    (;rho,T,d,ne,eq,h) = neutral_inputs(st,cfg,1)
    X,Y,_,_ = R._chem_comp_from_nuc(Float64,rho,cfg,view(st.Y_nuc,:,1))
    par = R.eos_parameters(cfg.microphysics)
    function equilibrium(coulomb,hs)
        sol = Titan.FreeEnergyEOS.equilibrate(rho,T;X,Y,Z=0.,par,coulomb,hs)
        sol.ok || error("Unconverged H/He equilibrium at step $(st.step)")
        K = P.equilibrium_constants(T,sol.nH2,sol.nH,sol.nHp,sol.nHe,sol.nHep,sol.nHepp,
                                    sol.ne;par,coulomb,hs)
        (;xH2=2*sol.nH2/d.nH_tot,xHp=sol.nHp/d.nH_tot,sol.rnorm,
          departure=log(sol.nH^2/sol.nH2)-K.lnK_H2)
    end
    full = equilibrium(true,true)
    reduced = equilibrium(false,false)
    (;step=st.step,rho,T,X,Y,nH_tot=d.nH_tot,xH2=2*d.nH2/d.nH_tot,xHp=d.nHp/d.nH_tot,
      neutral_factor=h.nH_mol/d.nH,departure=log(d.nH^2/d.nH2)-eq.lnK_H2,
      ion_departure=log(d.nHp*ne/d.nH)-eq.lnK_H,
      lte_H2=full.xH2,lte_Hp=full.xHp,lte_norm=full.rnorm,lte_departure=full.departure,
      reduced_H2=reduced.xH2,reduced_Hp=reduced.xHp,reduced_norm=reduced.rnorm,
      reduced_departure=reduced.departure)
end

function audit_hot_core(lit,root,out,steps...)
    replay_tables(lit,root)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    mkdir(out)
    for step in parse.(Int,steps)
        step <= latest.step || error("Unpublished step")
        path = joinpath(root,"ck",@sprintf("ck_%09d.h5",step))
        hash = Experiment.digest(path)
        st,c = load_checkpoint(path)
        c == cfg && step == st.step && hash == Experiment.digest(path) || error("Invalid input")
        L = Experiment.check_layout(st,cfg)
        sink = _line_snapshot(st,build_old_stage(st,cfg),cfg,bc,L,C2*st.dt,1.,nothing)
        core = hot_core(st,cfg)
        core.nH_tot == sink[:nH_tot][1] || error("Different H normalization")
        rates = sink[:h2_sources][1]
        Experiment.append_row(joinpath(out,"core.csv"),
            (;core...,rates...,net=0.5*core.nH_tot*sink[:dxH2_dt][1],sha256=hash))
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && audit_hot_core(ARGS...)
