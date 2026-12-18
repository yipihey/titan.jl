# Offline precision probe on Run 98. Keep the original Float64 atom solve.
include("../scripts/cloud_refined_balance.jl")
include("fixed_reference.jl")
using Titan.EnergyLedger: state_lyman_cols
using LinearAlgebra: BLAS
using Titan.Residuals: _chem_comp_from_nuc, _eval_eos_cr, species_densities, eos_parameters, eos_nonlte_dens,
    I_HP, I_H2, I_HEP, I_HEPP, I_DP, I_HD, _coupled_metal_comp

function populations(S,rho,Y,x,cfg)
    rho,Y,x = S(rho),S.(Y),S.(x)
    X,He,doh,nn = _chem_comp_from_nuc(S,rho,cfg,Y)
    d = species_densities(rho,X,He,x[I_HP],x[I_H2],x[I_HEP],x[I_HEPP];
        xDp=x[I_DP], xHD=x[I_HD], include_D=true, d_over_h=doh)
    d,nn
end

function thermo(S,rho,T,Y,x,cfg,cr,hi)
    d,nn = populations(S,rho,Y,x,cfg)
    rho,T = S(rho),S(T)
    par = eos_parameters(cfg.microphysics)
    first(eos_nonlte_dens(rho,T,d.nH2,d.nH,d.nHp,d.nHe,d.nHep,d.nHepp;
        nD=d.nD,nDp=d.nDp,nHD=d.nHD,n_n=nn,par,hi,
        cr_E_exc=S(cr.H.E_exc)+cr.He1.E_exc+cr.He2.E_exc,
        cr_P_ub=S(cr.H.P_ub)+cr.He1.P_ub+cr.He2.P_ub))
end

function sample(st,cfg,initial,shifted)
    H,He,ion = state_lyman_cols(st,cfg)
    ref = BigFloat(E0_H)*cfg.microphysics.x_primordial/M_H
    map(1:st.nz) do k
        Y,x = view(st.Y_nuc,:,k),view(st.x_chem,:,k)
        rho,T = st.rho[k],st.T[k]
        mc = _coupled_metal_comp(rho,cfg,Y)
        d,_ = populations(Float64,rho,Y,x,cfg)
        hi = isnothing(mc) ? Titan.FreeEnergyEOS.empty_heavy_ions(Float64) :
            Titan.Residuals.metal_ions_fixed_hhe(rho,T,d.nH2,d.nH,d.nHp,d.nHe,d.nHep,
                d.nHepp,d.ne,mc;par=eos_parameters(cfg.microphysics),mode=cfg.microphysics.metal_eos_mode)
        args = (;Y_nuc=Y,x_chem=x,E_g=view(st.E,:,k),dr=st.r[k+1]-st.r[k],
            N_col_H=H[k],N_col_He1=He[k],N_col_He2=ion[k])
        _,e,_,cr = _eval_eos_cr(rho,T,cfg;args...)
        @assert thermo(Float64,rho,T,Y,x,cfg,cr,hi)==e
        reported = shifted ? Titan.Residuals._fixed_zero_probe(rho,T,cfg;args...)[2] : e
        volume = zone_volume(st.r[k],st.r[k+1],true)
        mass = (BigFloat(rho)+st.rho_lo[k])*volume
        wide = thermo(BigFloat,rho,T,Y,x,cfg,cr,hi)
        # Hold CR excitation and other state fixed. This sensitivity
        # includes any real abundance changes relative to the anchor.
        Y0 = view(initial.Y_nuc,:,k)
        frozen = Y==Y0 ? wide : thermo(BigFloat,rho,T,Y0,x,cfg,cr,hi)
        gap = mass*((wide-reported)-(shifted ? ref : 0))
        orig = mass*(wide-e)
        (;gap,orig,isotope=mass*(wide-frozen),mass,T,rho,ulp=eps(e)*mass,
            ychange=maximum(abs,Y-Y0))
    end
end

function measure(mode,lit,root,out,levels)
    early = mode in ("both","late")
    anchor = early ? 706 : 855
    source = early ? joinpath(root,mode) : joinpath(root,"retries","855","storage")
    start,cfg = load_checkpoint(joinpath(source,"initial.h5"))
    @assert start.step==anchor && start.nz==101 && cfg.hydro.compensated_density
    @assert cfg.microphysics.include_deuterium && cfg.microphysics.kinetics==:primordial_coupled
    @assert cfg.radiation.compensated_exchange && cfg.mesh.mode==:eulerian
    replay_tables(lit,cfg)
    function read_state(path)
        st,c = load_checkpoint(path)
        @assert c==cfg && st.r==start.r
        st
    end
    profile(st) = sample(st,cfg,start,mode in ("both","paired"))
    base = profile(start)
    for n in levels
        trial = if early
            joinpath(source,"trial")
        elseif mode=="fine"
            joinpath(root,n>4 ? "fine-$n" : "closure-855")
        else
            joinpath(root,mode)
        end
        dir = joinpath(trial,string(n))
        rows = numeric_table(joinpath(dir,"sequence.csv"))
        @assert length(rows)==n
        a = base
        for (i,row) in enumerate(rows)
            st = read_state(joinpath(dir,"trial-$(anchor+i).h5"))
            @assert st.step==row.step==anchor+i && st.dt==row.dt_s
            @assert _clock(st)==Titan.State.clock_after(_clock(start)...,start.dt_next*(i/n))
            b = profile(st)
            mid = early ? profile(read_state(joinpath(dir,"tr-only-$i.h5"))) : nothing
            for k in eachindex(b)
                delta = b[k].gap-a[k].gap
                tr = early ? (1+B_BDF)*(mid[k].gap-a[k].gap) : missing
                cell = (;mode,n,i,k,imbalance=row.imbalance,T=b[k].T,mass=Float64(b[k].mass),
                    change=Float64(delta),original=Float64(b[k].orig-a[k].orig),
                    isotope=Float64(b[k].isotope-a[k].isotope),b[k].ychange,
                    same_T=Int(b[k].T==a[k].T),same_rho=Int(b[k].rho==a[k].rho),
                    spacing=Float64(b[k].ulp),tr=early ? Float64(tr) : missing,
                    bdf=early ? Float64(delta-tr) : missing)
                Experiment.append_row(out,cell)
            end
            a = b
        end
        println((;mode,n))
        flush(stdout)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1 && length(ARGS)==5
    mode,lit,root,out,bits = ARGS
    @assert mode in ("late","both","fine","factored","paired") && !ispath(out)
    mode in ("both","paired") && define_reference()
    setprecision(BigFloat,parse(Int,bits)) do
        levels = mode=="fine" ? (1,2,4,8,16) : mode in ("late","both") ? (1,2,4) : (1,4,16)
        Base.invokelatest(measure,mode,lit,root,out,levels)
    end
end
