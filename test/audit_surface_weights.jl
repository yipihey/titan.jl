# Evaluate the actual controller at a fixed saved state. Vary only one
# midpoint density for the probe. No residual solve or checkpoint write.
using Titan, Printf, LinearAlgebra
using Titan.Trbdf2: error_peak, eval_eos, _lte_tab_for
using Titan.Constants: M_SUN
using SHA

function probe(io, file)
    digest=bytes2hex(sha256(read(file)))
    s,cfg=Titan.load_checkpoint(file)
    @assert s.nz==300 && cfg.mesh.mode==:eulerian && cfg.mesh.geometry==:spherical
    @assert s.nh2lev==0 && isempty(cfg.microphysics.h2_tables_sha256)
    tab=_lte_tab_for(cfg,s)
    cs=[eval_eos(s.rho[k],s.T[k],cfg;Y_nuc=view(s.Y_nuc,:,k),
                 x_chem=view(s.x_chem,:,k),lte_tab=tab)[3] for k in 1:s.nz]
    mach=[max(abs(s.u[k]),abs(s.u[k+1]))/cs[k] for k in 1:s.nz]
    column=diff(s.r).*s.rho
    mass=diff(s.m)
    active=(s.T .>= 2500) .& (column .>= 1) .& (mach .< 0.2)
    hs=sum(mass[active])
    first_cold=findfirst(<(9500.),s.T)
    top=isnothing(first_cold) ? s.nz : first_cold-1
    opt=findfirst(>=(8.),cumsum(reverse(column[1:top])))
    edge=isnothing(opt) ? 0 : top-opt+1
    println(stderr,s.step," ",hs/M_SUN," ",edge," ",maximum(s.T)," ",s.T[1])
    (edge<2 || hs<2*M_SUN) && return
    mid=copy(s)
    @assert error_peak(s,mid,s,cfg).value==0
    for k in max(1,edge-2):min(s.nz,edge+7)
        mid.rho[k]=s.rho[k]*1.0001
        p=error_peak(s,mid,s,cfg)
        @assert p.family==:rho && p.k==k && p.value>0
        mid.rho[k]=s.rho[k]
        println(io,join((s.step,digest,hs/M_SUN,edge,k,s.r[k+1],s.T[k],s.x_chem[1,k],
                         mach[k],column[k],mass[k]/hs,p.weight),","))
    end
end

@assert Threads.nthreads()==BLAS.get_num_threads()==1
out,files=ARGS[1],ARGS[2:end]
ispath(out) && error("Choose a new output")
open(out,"w") do io
    println(io,"step,sha256,hs_msun,k_opt,k,r_cm,T_K,Hplus,mach,column_g_cm2,mass_share,weight")
    for path in files
        probe(io,path)
    end
end
