# One diagnostic proposal with Titan's mixed IR face equation. Report
# the angular vs scalar budget. Never publish a state or restart.
using SHA
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use a fresh process")
length(ARGS)>=7 || error("Expected TABLES RUN PIN SCHEDULE SERIES NEW_DIR PARENT...")
include("ir_transport_power.jl")

const driver=joinpath(@__DIR__,"cloud_ir_coupled.jl")
src=read(driver,String)
@assert bytes2hex(sha256(src))=="d61fdbbc7f7b7c8731f935ab1b1f9ed2ce937812589f8fc92aada63504cfecde"
body=first(split(src,"if ARGS==[\"--test\"]"))
stop_at="record!(dir,st,stage,before,L,r,s,measured,nk.gmres_total-gm,cfg,bc)"
@assert count(stop_at,body)==1
Base.include_string(Main,replace(body,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use a fresh Julia process\")"=>"",
    stop_at=>"return "*stop_at),driver)

function mixed_rows!(root)
    file=joinpath(pkgdir(Titan),"src","hydro","ResidualAssembly.jl")
    @assert Experiment.digest(file)==Experiment.digest(joinpath(root,"source/src/hydro/ResidualAssembly.jl"))==ASSEMBLY_SHA
    src=read(file,String)
    rows=src[first(findfirst("function residual!(",src)):end]
    start="iF = idx_F(L, g)"
    face="if value(wt) > 0.0"
    energy="R[off + ie] = rad_tr_g + xch_g"
    save="_ir_history!(diag_out,old.ir,rws,edge,E_adv_f,work_f,C_LIGHT*θ*dt)"
    @assert all(count(x,rows)==1 for x in (start,face,energy,save))
    # Keep the original face equation and its derivatives. When the
    # preconditioner freezes the ray response, lab and momentum still
    # contain dual numbers. Never overwrite the angular solver's storage.
    combine="""
        if g==1 && ir_power!==nothing && value(wt)!=1
            transport_c===ir_power && (transport_c=Vector{T}(ir_power))
            lab_c=(Aθ[j]*(Fθ[g,j]+uθ[j]*edge)+E_adv_f[j]+work_f[j])/C_LIGHT
            transport_c[j]=Main.ir_transport_power(wt,lab_c,ir_power[j],R_mom_rad)
        end
    """
    exchange="""
        if g==1 && ir_power!==nothing
            force=_force_work(zero(T),k,nz,dmθ,uθ,chi_mom,Fθ,g,bc)
            rad_tr_g=storage/dt + C_LIGHT*(transport_c[k+1]-transport_c[k]) + force
        end
    """
    capture="""
        diag_out[:characteristics]=merge(diag_out[:characteristics],
            (;transport=copy(transport_c)))
    """
    Base.include_string(Titan.Residuals,replace(rows,
        start=>start*"\n            transport_c=ir_power",
        face=>combine*face,energy=>exchange*energy,save=>save*"\n"*capture),file)
end

function record!(dir::String,st,stage,before,L,r,s,measured,nlinear,cfg,bc)
    @assert length(s.stages)==2 && st.step==before.step+1
    volume=s.geometry.disk.volume
    for (i,a) in enumerate(s.stages)
        # The first angular endpoint corresponds to the BDF reference,
        # not the stored trapezoidal stage. Compare both in that basis.
        scalar(x,k)=(x.E[1,k]-a.bath)+x.ir_lo[k]
        for k in 1:st.nz
            U=i==1 ? scalar(stage,k)+B_BDF*(scalar(stage,k)-scalar(before,k)) : scalar(st,k)
            prior=i==1 ? scalar(before,k) : scalar(stage,k)+B_BDF*(scalar(stage,k)-scalar(before,k))
            delta(j)=a.transport[j]-a.out.power_c[j]
            defect=a.h*(delta(k+1)-delta(k))
            row=a.rows[(k-1)*L.neqn+idx_E(L,1)]
            Experiment.append_row(joinpath(dir,"budget.csv"),
                (;step=st.step,i,k,h=a.h,bath=a.bath,volume=volume[k],scalar=U,
                  prior,stored=a.old.energy[k],source=a.q[k],chi=a.χ[k],mean=a.out.average[k],
                  angular=a.out.energy[k],delta_erg=volume[k]*(U-a.out.energy[k]),
                  div_erg=defect,residual_erg=a.h/C_LIGHT*row,
                  scatter_erg=a.h*volume[k]*a.scatter[k]*(a.first[k]-a.out.average[k])))
        end
        for j in eachindex(a.transport)
            Experiment.append_row(joinpath(dir,"faces.csv"),
                (;step=st.step,i,j,lab=a.lab[j],ray=a.out.power_c[j],transport=a.transport[j]))
        end
    end
    a,b=s.stages
    Experiment.append_row(joinpath(dir,"proposal.csv"),
        (;step=st.step,st.time,st.time_lo,requested=before.dt_next,st.dt,r.niters,nlinear,
          r.err_est,mid_depth=a.depth,end_depth=b.depth,threshold=cfg.radiation.flux_tie_lo,
          centre_T=st.T[1],centre_rho=st.rho[1],centre_h2=st.x_chem[I_H2,1],
          parent=Experiment.digest(joinpath(ARGS[5],"checkpoint-$(before.step)","stream.h5")),
          observer=Experiment.digest(@__FILE__),
          power=Experiment.digest(joinpath(@__DIR__,"ir_transport_power.jl"))))
end

mixed_rows!(ARGS[2])
mkdir(ARGS[6])
for k in parse.(Int,ARGS[7:end])
    out=joinpath(ARGS[6],"step-$(k+1)")
    Base.invokelatest(run_cloud,ARGS[1:4]...,out,128,true,k+1,joinpath(ARGS[5],"checkpoint-$k"))
    @assert sort(readdir(out))==["budget.csv","faces.csv","proposal.csv"]
    println(last(readlines(joinpath(out,"proposal.csv"))))
    flush(stdout)
end
