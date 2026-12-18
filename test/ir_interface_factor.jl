# Offline Woodbury correction. Keep the exact residual, Jacobian products
# and the native LW contribution. Only the approximate inverse changes.
using Titan.Constants: C_LIGHT
using Titan.Residuals: idx_E, idx_F, _resid_ws
using LinearAlgebra: Diagonal
const KrylovIR = Titan.NewtonKrylov
const factor_probes = NamedTuple[]

function flux_columns(g,chi,h,weights,areas,scales,theta)
    n = length(chi)
    faces = [j for j in 2:n if weights[j]<1]
    isempty(faces) && return faces,zeros(n+1,0)
    transmission = [exp(-(chi[k]+inv(h))*g.length[g.offset[i]+k])
                    for i in eachindex(g.turn) for k in g.turn[i]:n]
    # M maps intensity jumps to transmitted power/c. Subtracting the
    # local jump gives the arrival used by the weighted residual.
    M = response(g,transmission,faces,1:n+1)
    norm = cumsum(g.area)[(faces.-1).*g.rings]
    jumps = (M[faces,:] ./ norm) \ Diagonal(theta .* areas[faces] .* scales[faces] ./ (C_LIGHT .* norm))
    for (col,j) in enumerate(faces)
        M[j,col] -= norm[col]
    end
    D = -(M*jumps) .* weights
    # The outer boundary has flux units instead of power divided by c.
    D[end,:] .*= C_LIGHT/areas[end]
    faces,D
end

# Reuse the exact stage coefficients already computed for _lw_response.
# Freeze changes in material, emission, geometry and pressure work.
function combined_factor(nk,L,lw,st,old,sc,cfg,dt,theta)
    n = st.nz
    @assert lw.group==3 && old.ir!==nothing && cfg.radiation.matched_ir
    w = _resid_ws(KrylovIR._NKJvDual,n,L.ng,L.ns,st.nnuc)
    chi = [value(w.dθ[k]*(w.kap_E[1,k]+w.sig_s_m[1,k])+w.mol_ir[k][2]) for k in 1:n]
    wt = ones(n+1)
    for j in 2:n
        wt[j] = value(_face_tie(w,1,j,cfg.radiation))
    end
    active,A = flux_columns(old.ir.grid.disk,chi,C_LIGHT*theta*dt,wt,
                            value.(w.Aθ),sc.s_F[1,:],theta)
    @assert !isempty(active)
    # Form one small system. Keep the coupling between the two
    # radiation groups through the common inverse of the gas band.
    lw_cells = idx_E(L,3):L.neqn:n*L.neqn
    lw_flux = idx_F(L,3):L.neqn:nk.n
    ir_flux = idx_F(L,1):L.neqn:nk.n
    cells = vcat(lw_cells,ir_flux[active])
    rows = vcat(lw_cells,lw_flux,ir_flux)
    D = zeros(length(rows),length(cells))
    D[1:2n+1,1:n] .= lw.derivative
    D[2n+2:end,n+1:end] .= A
    factor = KrylovIR._joint_factor(nk,cells,rows,D)
    @assert factor!==nothing
    push!(factor_probes,(;previous=st.step,dt,theta,active=length(active),
                          first=first(active),last=last(active),columns=length(cells),
                          nonzero=count(!iszero,A)))
    factor
end

function install_factor()
    dir = joinpath(pkgdir(Titan),"src/solver")
    file,body = pinned_method(joinpath(dir,"AngularPreconditioner.jl"),"_angular_factor";
        supported=("4dd7390d6f389382eafa1659ebef89bba878f1a6855ccd4f477bbad0a11a1f5c",))
    # Keep the existing factorization, projected-row guards, inverse
    # application and explicit GMRES residual check.
    marker = "# A projected equation"
    @assert count(marker,body)==1
    factor = "function _joint_factor(nk,cells,rows,D)\n    n=length(cells)\n    " *
             marker * replace(last(split(body,marker)),"undef, 2n + 1"=>"undef, length(rows)")
    Base.include_string(KrylovIR,factor,file)
    file,body = pinned_method(joinpath(dir,"GMRES.jl"),"gmres_solve!";
        supported=("e331490899eeee2c8832d0b5d9a9e50e910c46ca5f3795a5c8b00b31cf2b7995",))
    marker = "nk.lw_factor = _angular_factor(nk,L,response)"
    @assert count(marker,body)==1
    Base.include_string(KrylovIR,replace(body,marker=>
        "nk.lw_factor = Main.combined_factor(nk,L,response,st,old,sc,cfg,dt,θ)"),file)
end
