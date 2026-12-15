# Isolated comparison. Load with -L before cloud_lw_partition.jl.
# Reuse the nonlocal derivative already computed by the last LW probe.
# Only the right preconditioner of a fresh joint check changes.
using Titan, LinearAlgebra, SHA
const angle_response=Ref{Union{Nothing,Matrix{Float64}}}(nothing)

function identify_certificate!(contract::Dict)
    invoke(identify_certificate!,Tuple{Any},contract)
    contract["methods"][basename(@__FILE__)]=Experiment.digest(@__FILE__)
end

function add_lw_angles!(J::Matrix{Float64},st,cfg,bc,w,coeff)
    n=st.nz
    @assert size(J)==(2n+1,2n+1)
    local_rows=J[:,1:n]
    invoke(add_lw_angles!,NTuple{6,Any},J,st,cfg,bc,w,coeff)
    angle_response[]=J[:,1:n]-local_rows
    nothing
end

# For P the original band inverse, U the injection of group 3 rows
# and V the selection of group 3 energies, use Woodbury on B+U D V.
# All E columns are fractional. Keep contributions in original CGS
# row units. No material unknown is removed from the Krylov space.
function prepare_angles(nk,st,L,dt,theta)
    @assert checking_lw[] && !holding_lw[] && basename(PROGRAM_FILE)=="cloud_lw_partition.jl"
    D=angle_response[]
    angle_response[]=nothing
    isnothing(D) && return nothing
    n=st.nz
    cells=[(k-1)*L.neqn+idx_E(L,3) for k in 1:n]
    rows=vcat(cells,[(j-1)*L.neqn+idx_F(L,3) for j in 1:n+1])
    @assert size(D)==(length(rows),n) && !any(nk.floor_mask[rows])
    Y=Matrix{Float64}(undef,nk.n,n)
    rhs=zeros(nk.n)
    for j in 1:n
        rhs[rows]=view(D,:,j)
        Titan.BlockSolver.solve!(view(Y,:,j),nk.penta,rhs)
    end
    S=I+Y[cells,:]
    @assert all(isfinite,Y)
    (;Y,cells,S=lu(S))
end

function correct_angles!(z,update)
    q=update.S\z[update.cells]
    mul!(z,update.Y,q,-1.,1.)
end

# Recompute the residual of the returned direction with the original
# matrix-free operator, independently of the Hessenberg estimate.
function record_direction!(nk,st,old,sc,cfg,bc,L,dt,theta,grid,eos,delta,omega,
                           beta,rtol,estimate,iterations)
    w=similar(delta)
    Titan.NewtonKrylov.jv_ad!(w,delta,st,old,sc,cfg,bc,L,dt,theta;
                              u_grid_prescribed=grid,eos_nuc_pre=eos,lresp_mode=3,nk)
    direct=norm(omega.*(w.+nk.R0))/beta
    Experiment.append_row(joinpath(folder,"directions.csv"),
        (;step=st.step+1,solve=count_lw[],theta,dt,iterations,beta,rtol,estimate,direct))
end

let file=joinpath(pkgdir(Titan),"src","solver","GMRES.jl")
    src=read(file,String)
    @assert bytes2hex(sha256(src))=="e57bea8c4a64eae64d7d915761609d9ce15819387f89326cc7ffa9d5466de3d2"
    first="k_used = 0"
    band="solve!(view(Z, :, k), nk.penta, view(V, :, k))"
    finish="return (ok = isfinite(relres)"
    @assert all(count(key,src)==1 for key in (first,band,finish))
    Base.include_string(Titan.NewtonKrylov,replace(src,
        first=>"""
        angular = if Main.checking_lw[] && isnothing(precond_scale) && isnothing(row_precond_scale)
            Main.prepare_angles(nk,st,L,dt,θ)
        end
        """*first,
        band=>band*"\n            isnothing(angular) || Main.correct_angles!(view(Z,:,k),angular)",
        finish=>"""
        if !isnothing(angular)
            Main.record_direction!(nk,st,old,sc,cfg,bc,L,dt,θ,u_grid_prescribed,
                                   eos_nuc_pre,δ,ωe,β,rtol,relres,k_used)
        end
        """*finish),file)
end
