# Evaluate the original energy ledger on both sets of trial states.
# Install only the tracer arithmetic, never the shifted EOS.
include("../scripts/cloud_refined_balance.jl")
include("isotope_arithmetic.jl")
using Titan.EnergyLedger: _radiation_pressure_work, eval_eos, state_lyman_cols
using LinearAlgebra: BLAS

function energy_shift(st,cfg)
    H,He,ion = state_lyman_cols(st,cfg)
    ref = BigFloat(E0_H)*cfg.microphysics.x_primordial/M_H
    net = big"0.0"
    absolute = max_error = 0.
    for k in 1:st.nz
        r,R = st.r[k],st.r[k+1]
        args = (;Y_nuc=view(st.Y_nuc,:,k),x_chem=view(st.x_chem,:,k),E_g=view(st.E,:,k),
            dr=R-r,N_col_H=H[k],N_col_He1=He[k],N_col_He2=ion[k])
        p,e,cs = eval_eos(st.rho[k],st.T[k],cfg;args...)
        q,f,c,_ = Titan.Residuals._fixed_zero_probe(st.rho[k],st.T[k],cfg;args...)
        @assert p==q && cs==c && isfinite(e) && isfinite(f)
        error = BigFloat(f)+ref-e
        density = BigFloat(st.rho[k])
        if hasproperty(st,:rho_lo) && !isempty(st.rho_lo)
            density += st.rho_lo[k]
        end
        delta = density*zone_volume(r,R,true)*error
        net += delta
        absolute += abs(Float64(delta))
        max_error = max(max_error,abs(Float64(error)))
    end
    (;net,absolute,max_error)
end

function audit(lit,root,initial,data,out)
    start,cfg = load_checkpoint(initial)
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    replay_tables(lit,cfg)
    density = hasproperty(start,:rho_lo) && !isempty(start.rho_lo)
    modes = density ? ("both",) : ("factored","both")
    for mode in modes, parts in (1,2,4)
        dir = joinpath(data,density ? "trial" : mode,string(parts))
        first = energy_shift(start,cfg)
        a = start
        records = numeric_table(joinpath(dir,"stage-energy.csv"))
        @assert length(records)==parts
        for (i,r) in enumerate(records)
            mid,c = load_checkpoint(joinpath(dir,"tr-only-$i.h5"))
            b,d = load_checkpoint(joinpath(dir,"trial-$(706+i).h5"))
            @assert c==d==cfg && _clock(b)==Titan.State.clock_after(_clock(a)...,r.dt_used)
            pressure(x,y,dt,θ,z) = (;rad_pressure_erg_s=_radiation_pressure_work(x,y,cfg,bc,dt,θ,z,nothing))
            h2 = (;r.escaped_erg,midpoint=pressure(a,mid,b.dt*GAMMA,0.5,nothing),
                  endpoint=pressure(mid,b,b.dt*C2,1.,a))
            book = check_trbdf2_energy(a,mid,b,cfg,bc,b.dt;h2)
            @assert book.src_net==r.src_net
            if mode=="factored"
                @assert book.dE_tot==r.dE_tot && book.flux_work==r.flux_work && book.imbalance==r.imbalance
            end
            intermediate = energy_shift(mid,cfg)
            last = energy_shift(b,cfg)
            max_specific = max(first.max_error,intermediate.max_error,last.max_error)
            Experiment.append_row(out,(;mode,parts,seq=i,book.dE_tot,book.flux_work,book.src_net,
                book.imbalance,raw=r.imbalance,offset_rounding=Float64(last.net-first.net),
                max_specific,absolute_end=last.absolute))
            first,a = last,b
        end
    end
end

@assert BLAS.get_num_threads()==Threads.nthreads()==1 && length(ARGS)==5 && !ispath(last(ARGS))
install_factored()
define_reference()
Base.invokelatest(audit,ARGS...)
