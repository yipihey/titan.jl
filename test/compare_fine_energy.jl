# Compare gas and radiation energy at matching accepted clocks.
include("../scripts/cloud_increment.jl")
include("../scripts/replay_tables.jl")
using LinearAlgebra: BLAS
using ForwardDiff

# Linear response of the stored gas energy along the measured state
# difference. Use both endpoints to check for a changing derivative.
function gas_direction(a,b,cfg;temperature_only=false)
    A,B=state_lyman_cols(a,cfg),state_lyman_cols(b,cfg)
    @assert a.nnuc==b.nnuc==NNUC_NS
    map(1:a.nz) do k
        r,R=a.r[k],a.r[k+1]
        V=zone_volume(r,R,true)
        ForwardDiff.derivative(0.) do t
            line(x,y)=x+t*(temperature_only ? 0. : y-x)
            pair(x,y)=line.(view(x,:,k),view(y,:,k))
            ρ=line(a.rho[k],b.rho[k])
            T=a.T[k]+t*(b.T[k]-a.T[k])
            h,he,ion=ntuple(i->line(A[i][k],B[i][k]),3)
            _,e,_=eval_eos(ρ,T,cfg;Y_nuc=pair(a.Y_nuc,b.Y_nuc),
                x_chem=pair(a.x_chem,b.x_chem),E_g=pair(a.E,b.E),dr=R-r,
                N_col_H=h,N_col_He1=he,N_col_He2=ion)
            # Only mass carries the low word in the energy ledger.
            # The EOS itself receives the high density word.
            if hasproperty(a,:rho_lo) && !isempty(a.rho_lo)
                ρ+=line(a.rho_lo[k],b.rho_lo[k])
            end
            ρ*e*V
        end
    end
end

function compare_fine_energy(lit,root)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    cfg=Titan.load_config(joinpath(root,"input/config.toml"))
    bc=Experiment.read_boundary(joinpath(root,"input/boundary.toml"))
    replay_tables(lit,cfg)
    readstep(method,i) = load_checkpoint(joinpath(root,method,"bins-8","step-$i.h5"))
    for i in 245:259
        a,ca=readstep("aligned",i)
        b,cb=readstep("direct",i)
        @assert ca==cb==cfg && a.step==b.step==i && a.dt==b.dt && a.r==b.r
        @assert a.nz==101 && cfg.mesh.geometry===:spherical && cfg.mesh.mode===:eulerian
        @assert (a.time,a.time_lo)==(b.time,b.time_lo)
        p,q=(_energy_components(s,cfg,bc.ext_halo) for s in (a,b))
        d=map((x,y)->Float64(y-x),p,q)
        x,y=(shell_energies(s,cfg) for s in (a,b))
        gas=[v.energy-u.energy for (u,v) in zip(x,y)]
        k=argmax(abs.(gas))
        forward=gas_direction(a,b,cfg)
        backward=-gas_direction(b,a,cfg)
        @assert all(isfinite,forward) && all(isfinite,backward)
        outer=Float64(gas[end]+gas[end-1])
        shift=Float64(sum(map(-,values(q),values(p))))
        row=(;step=i,shift,d...,gas=Float64(sum(gas)),gross=Float64(sum(abs,gas)),
             k,largest=Float64(gas[k]),spacing=Float64(x[k].spacing),
             dT=b.T[k]-a.T[k],T_spacing=eps(a.T[k]),drho=b.rho[k]-a.rho[k],
             outer,tangent=sum(forward),reverse=sum(backward),outer_tangent=sum(forward[end-1:end]),
             discrepancy=sum(abs,forward-backward),largest_tangent=forward[k])
        i==245 && println(join(keys(row),","))
        println(join(values(row),","))
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    compare_fine_energy(ARGS...)
end
