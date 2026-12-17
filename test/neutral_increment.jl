# Offline sensitivity test. Never change a solver method or checkpoint.
include("compare_fine_energy.jl")
using Titan.Constants: M_H
include("fixed_reference.jl")

function energies(st,cfg,k,cols)
    r,R=st.r[k],st.r[k+1]
    H,He,ion=cols
    args=(;Y_nuc=view(st.Y_nuc,:,k),x_chem=view(st.x_chem,:,k),E_g=view(st.E,:,k),
            dr=R-r,N_col_H=H[k],N_col_He1=He[k],N_col_He2=ion[k])
    p,e,cs=eval_eos(st.rho[k],st.T[k],cfg;args...)
    q,f,c,_=Titan.Residuals._fixed_zero_probe(st.rho[k],st.T[k],cfg;args...)
    @assert p==q && cs==c && isfinite(e) && isfinite(f)
    m=BigFloat(st.rho[k])*zone_volume(r,R,true)
    (;m,e,f)
end

function measure(lit,root)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    cfg=Titan.load_config(joinpath(root,"input/config.toml"))
    @assert cfg.microphysics.kinetics==:primordial_coupled && cfg.microphysics.eos==:free_energy
    replay_tables(lit,cfg)
    zero_point=BigFloat(E0_H)*cfg.microphysics.x_primordial/M_H
    for i in 245:259
        (a,ca),(b,cb)=(load_checkpoint(joinpath(root,m,"bins-8","step-$i.h5")) for m in ("aligned","direct"))
        @assert ca==cb==cfg && a.r==b.r && (a.time,a.time_lo)==(b.time,b.time_lo)
        A,B=state_lyman_cols(a,cfg),state_lyman_cols(b,cfg)
        forward=gas_direction(a,b,cfg)
        back=-gas_direction(b,a,cfg)
        for k in 1:a.nz
            x,y=energies(a,cfg,k,A),energies(b,cfg,k,B)
            stored=Float64(y.m*y.e-x.m*x.e)
            # Compare both differences in the original energy convention.
            fixed=Float64(y.m*y.f-x.m*x.f+zero_point*(y.m-x.m))
            row=(;step=i,k,stored,fixed,tangent=forward[k],reverse=back[k],
                 e=x.e,shifted=x.f,offset_error=Float64(BigFloat(x.f)+zero_point-x.e),
                 spacing=Float64(x.m*eps(x.e)),new_spacing=Float64(x.m*eps(x.f)))
            i==245 && k==1 && println(join(keys(row),","))
            println(join(values(row),","))
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    define_reference()
    Base.invokelatest(measure,ARGS...)
end
