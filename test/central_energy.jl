# Observe accepted TR-BDF2 stages without changing any active calculation.
include("hot_background.jl")
include("burning_fixture.jl")
include("isotope_arithmetic.jl")
using Titan.Residuals: _internal_storage, _mass_storage

function observe_energy()
    # All powers are positive into the gas. Capture temporaries that are
    # overwritten before residual! returns, retaining the original rows.
    pre = """
    if diag_out !== nothing
        diag_out[:central] = Vector{NamedTuple}(undef,nz)
        diag_out[:gain] = zeros(ng,nz)
        diag_out[:transport] = zeros(ng,nz)
    end
    """
    row = """
    if diag_out !== nothing
        diag_out[:central][k] = (;pressure=-pθ[k]*(Aθ[k+1]*uθ[k+1]-Aθ[k]*uθ[k]),
              visc=-av_heat[k],kinetic=-e_kin_t,kin_adv=-e_kin_adv,history=-old.kstar[k]/dt,
              convection=-conv_div,conduction=-cond_div,turbulent=turb_xch,
              nuclear=src_nuc,neutrinos=-src_nu)
    end
    """
    gravity = "if cfg.hydro.compatible_gravity_work\n        bc.outer_kind"
    before = "diag_out===nothing || (diag_out[:prior] = copy(R[L.it:neqn:nz*neqn]))\n    "
    after = "diag_out===nothing || (diag_out[:gravity] = diag_out[:prior] .- R[L.it:neqn:nz*neqn])\n    "
    rad = """
    if diag_out !== nothing
        diag_out[:gain][g,k] = xch_g
        diag_out[:transport][g,k] = -rad_tr_g
    end
    """
    tags = ("# 6e. COMPATIBLE", "if line_loss !== nothing", gravity, "# 6f. MULTIGROUP",
            "R[off + ie] = rad_tr_g + xch_g")
    change_method(Titan.Residuals,"src/hydro/ResidualAssembly.jl",
        ("7e488dfb5af5743429208859c5c1d89c7e7f5e25f86445a7d41f5ae661f24c3e",),
        "@noinline function _residual_core!(", [tag=>code*tag for (tag,code) in
            zip(tags,(pre,row,before,after,rad))])
end

function snapshot(io,flux,mode,n,i,j,st,old,cfg,bc,L,h,theta,weight,anchor,lines,idx)
    sink = _line_snapshot(st,old,cfg,bc,L,h,theta,nothing)
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    @assert w.rθ==st.r && w.uθ==w.ur && w.dmθ==sink[:dm] && !haskey(sink,:h2_loss)
    if !isempty(lines)
        history = similar(st.ir_history)
        Titan.TimeRays.endpoint!(history,old.ir,sink[:ir_trial],theta)
        @assert history==st.ir_history
        Experiment.append_row(flux,surface_row(sink,w,cfg,bc,L,n,i,theta,h*weight))
    end
    for k in (1,2,3,4,18,20,29)
        E0 = anchor.e_int[k]
        off = (k-1)*L.neqn
        flow = w.dmdt
        # Subtract a fixed energy times continuity from every stage.
        # The sum now measures m_final (e_final - e_initial).
        adv(q) = flow[q]*(w.e_face[q]-E0)
        rate = _mass_storage(w.dn[k],w.dVn[k],old.gas[k],w.rho_lo[k])/h
        storage = _internal_storage(w.dn[k],w.dVn[k],w.en[k],old.gas[k],w.rho_lo[k])/h
        groups = [sink[:residual][off+idx_E(L,g)] for g in 1:L.ng]
        exchange = sink[:gain][:,k]
        transport = sink[:transport][:,k]
        @assert exchange.-transport==groups
        line,actual = isempty(lines) ? (0.,0.) : lines[(idx,j,k)]
        massrow = sink[:residual][off+L.id]
        row = sink[:residual][off+L.it]+line
        thermal = sink[:rad_therm][k]
        combined = thermal ? row : row+sum(groups)
        gas = thermal ? row-sum(groups) : row
        acceleration = sink[:momentum]
        a = (;mode,n,i,j,k,h,weight,thermal,T=st.T[k],rho=st.rho[k],mass=w.dmn[k],e=w.en[k],E0,
             ulo=w.uθ[k],uhi=w.uθ[k+1],wlo=w.wθ[k],whi=w.wθ[k+1],
             p=w.pθ[k],cs=w.csθ[k],cp=sink[:cp][k],
             Fleft=w.F_conv[k],Fright=w.F_conv[k+1],sup=sink[:sup_if][k+1],
             force_g=acceleration.gravity[k],force_p=acceleration.pressure[k],
             massrow,rate,storage,flow_in=flow[k],flow_out=flow[k+1],
             e_left=w.e_face[k],e_right=w.e_face[k+1],advection=adv(k)-adv(k+1),
             sink[:central][k]...,gravity=sink[:gravity][k],
             radiation=sum(transport),exchange=sum(exchange),h2=-line,
             rad_defect=sum(groups),gas,combined,replay=isempty(lines) ? 0. : actual-row)
        position(io)==0 && println(io,join(keys(a),','))
        println(io,join(values(a),','))
    end
end

function series(io,root,mode,n,initial,cfg,bc;flux=nothing)
    cloud = mode=="cloud"
    dir = joinpath(root,mode,string(n))
    lines = Dict{NTuple{3,Int},Tuple{Float64,Float64}}()
    if cloud
        for line in readlines(joinpath(dir,"held.csv"))[2:end]
            r = split(line,',')
            lines[Tuple(parse.(Int,r[1:3]))] = Tuple(parse.(Float64,r[4:5]))
        end
    end
    a = initial
    L = Experiment.check_layout(a,cfg)
    anchor = build_old_stage(a,cfg)
    count_steps = count(startswith(cloud ? "trial-" : "end-"),readdir(dir))
    @assert count_steps>0 && (!cloud || length(lines)==2*a.nz*count_steps)
    for i in 1:count_steps
        idx = cloud ? initial.step+i : i
        mid,c = load_checkpoint(joinpath(dir,"tr-$idx.h5"))
        b,d = load_checkpoint(joinpath(dir,cloud ? "trial-$idx.h5" : "end-$idx.h5"))
        @assert cfg==c==d && b.step==a.step+1 && a.r==mid.r==b.r
        @assert _clock(b)==Titan.State.clock_after(_clock(a)...,b.dt)
        old = build_old_stage(a,cfg)
        hist = combine_bdf2_old(a,mid,cfg;bc,old_n=old)
        snapshot(io,flux,mode,n,i,1,mid,old,cfg,bc,L,GAMMA*b.dt,0.5,1+B_BDF,anchor,lines,idx)
        snapshot(io,flux,mode,n,i,2,b,hist,cfg,bc,L,C2*b.dt,1.,1.,anchor,lines,idx)
        a=b
    end
end

function audit(root,out,lit...)
    @assert !ispath(out)
    open(out,"w") do io
        if isempty(lit)
            (;st,cfg,bc) = fixture("deuterium",true;joint=true)
            for (mode,grids) in (("first",(32,128,256)),("finer_start",(512,1024)),
                                 ("finest_start",(2048,)),("temperature",(32,128,256)))
                for n in grids
                    series(io,root,mode,n,st,cfg,bc)
                end
            end
        else
            window = joinpath(root,"window")
            pin = joinpath(window,"pin","prefix.sha256")
            _,cfg,bc = verified_replay_context(window,pin,1495:1496)
            replay_tables(only(lit),cfg)
            st = archived_cloud_state(window,cfg,1495)
            flux = joinpath(dirname(out),"infrared.csv")
            @assert !ispath(flux)
            for n in (1,2,4)
                series(io,root,"cloud",n,st,cfg,bc;flux)
            end
        end
    end
end

@assert Threads.nthreads()==BLAS.get_num_threads()==1
observe_energy()
Base.invokelatest(audit,ARGS...)
