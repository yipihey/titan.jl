# Run against upstream 82ab0736 with one Julia thread.
using Titan, Titan.Config, Titan.IO, Titan.Residuals, Titan.Trbdf2
using Titan.NewtonKrylov, Titan.EnergyLedger, Titan.Constants
using SHA, TOML, LinearAlgebra
include(joinpath(pkgdir(Titan), "scripts", "h2_inputs.jl"))
include(joinpath(pkgdir(Titan), "scripts", "cia_inputs.jl"))

const target_time = 8037188007095.049 # high word of archived step 1325
const AA = Titan.Composition.AA

function audit(io,st,old,cfg,bc,L,dt,theta,step,stage)
    # Rebuild the isotope rows at the accepted state. The line field is
    # unnecessary for these rows. They include transport, mixing and burning.
    rows = Titan.Trbdf2._line_snapshot(st,old,cfg,bc,L,dt,theta,nothing)[:residual]
    for k in 1:st.nz
        mass = st.rho[k]*Titan.MeshMotion.zone_volume(st.r[k],st.r[k+1],true)
        y = view(st.Y_nuc,:,k)
        idx = (k-1)*L.neqn + L.iy0
        delta = [rows[idx+i]*dt/mass for i in eachindex(AA)]
        defect = sum(i->AA[i]*y[i],eachindex(AA))-1
        balance = dot(AA,delta)
        println(io,join((step,stage,k,dt,mass,st.T[k],defect,balance,old.Y_nuc[2,k],
                         y[1],y[2],y[3],delta[1],delta[2],delta[3],delta[4]),","))
    end
    flush(io)
end

function archived_clock()
    records = readlines(joinpath(@__DIR__,"isotope_clock.csv"))[2:end]
    @assert length(records)==26
    return map(enumerate(records)) do (i,record)
        fields = split(record,",")
        @assert parse(Int,fields[1])==1299+i
        t,lo,dt = parse.(Float64,fields[2:4])
        (t=t,lo=lo,dt=dt)
    end
end

function trial(initial,cfg,bc,tables,out,prescribed)
    st = copy(initial)
    clocks = archived_clock()
    @assert (st.time,st.time_lo)==(clocks[1].t,clocks[1].lo)
    lines = H2Coupling(tables,st.nz)
    Titan.Trbdf2.check_h2_mode(st,cfg,lines)
    L = EqLayout(cfg)
    nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    tag = string(cfg.solver.isotope_projection)
    open(joinpath(out,tag*".csv"),"w") do io
        println(io,"step,stage,k,h_s,mass_g,T_K,defect,balance,old_d,p,d,he3,Rp,Rd,R3,R4")
        for i in 1:(prescribed ? length(clocks)-1 : 60)
            # Experimental proposals only. The native rejection checks
            # remain active. Stop at the first departure from the archive.
            if prescribed
                st.dt_next = clocks[i+1].dt
            end
            prev,mid = copy(st),copy(st)
            run = @timed advance_step!(st,nk,cfg,bc,L;target=(prescribed ? Inf : target_time),lines,st_g_out=mid)
            res = run.value
            println(join((tag,st.step,st.time,st.time_lo,res.mode,res.ok,res.dt_used,res.niters,run.time),","))
            flush(stdout)
            @assert res.ok && res.mode==:trbdf2
            old_n = Titan.Residuals.build_old_stage(prev,cfg)
            old_s = Titan.Trbdf2.combine_bdf2_old(prev,mid,cfg;bc,old_n)
            audit(io,mid,old_n,cfg,bc,L,Titan.Trbdf2.GAMMA*res.dt_used,.5,st.step,"tr")
            audit(io,st,old_s,cfg,bc,L,Titan.Trbdf2.C2*res.dt_used,1.,st.step,"bdf")
            if prescribed
                expected = clocks[i+1]
                @assert (st.time,st.time_lo,res.dt_used)==(expected.t,expected.lo,expected.dt)
            elseif st.time>=target_time
                break
            end
        end
    end
    @assert st.time==target_time
    save_checkpoint(joinpath(out,tag*".h5"),st,cfg)
end

function main(input,lit,out,mode_select="adaptive")
    @assert mode_select in ("adaptive","prescribed")
    @assert Threads.nthreads()==1
    BLAS.set_num_threads(1)
    @assert bytes2hex(open(sha256,input))=="1299c265c38dbc46a3a2478b62fb91c3c4e1f775ab42b69cf65c9b6fd3ba8a4a"
    st,orig = load_checkpoint(input)
    @assert st.step==1300 && st.nz==100 && orig.hydro.balanced_isotope_flux
    @assert orig.solver.isotope_projection==:extended
    tables = H2Inputs.load(lit)
    CIAInputs.prepare(lit,orig,tables)
    prob = Titan.ABN02.production(:eulerian;nz=100,inner_rsun=3e-4,spacing=:sinh,
        transient_ir=true,matched_ir=true,reconstruct_ir=true,h2_tables=tables,
        h2_spectrum=:racppk,include_convection=true)
    @assert prob.st.r==st.r
    mkdir(out)
    for mode in ("extended","underflow")
        d = Titan.Config.config_to_dict(orig)
        d["solver"]["nchunks"] = 1
        d["solver"]["isotope_projection"] = mode
        cfg = Titan.Config.config_from_dict(d)
        validate_config(cfg)
        println("starting ",mode); flush(stdout)
        trial(st,cfg,prob.bc,tables,out,mode_select=="prescribed")
    end
end
main(ARGS...)
