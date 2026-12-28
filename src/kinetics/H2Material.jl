# v1 LINEIMP. Keep the nonlocal radiation field fixed for a local material
# solve. Its Jacobian describes only the response to a change of gas state.
import ForwardDiff
using ..FermiDirac: pval
export H2MaterialField, H2MaterialWorkspace, material_field!, material_cooling!

struct H2MaterialField
    tables::H2Tables
    β::Matrix{Float64}
    J::Matrix{Float64}
    ortho::Vector{Float64}
    ρ::Vector{Float64}
    absorbed::Vector{Float64}
end

"""Solve transfer and retain independent per-shell coefficients only on convergence."""
function material_field!(ws::H2ALIWorkspace,tables::H2Tables,r,ρ,T,nH,nH2,nHe,nHp,ne,χ;
                         guess=nothing,warm_start=false,kwargs...)
    length(ρ) == ws.nz && all(x->0 < x < Inf,ρ) || throw(ArgumentError("Invalid shell densities"))
    if guess !== nothing
        guess.tables === tables || throw(ArgumentError("H₂ guess uses different tables"))
        _seed_local!(ws,guess,T,nH,nH2,nHe,nHp)
        warm_start = true
    end
    stats = solve_h2_ali!(ws,r,T,nH,nH2,nHe,nHp,ne,χ;tables,warm_start,kwargs...)
    # A slow local guess must not consume the ordinary LTE iteration budget.
    if guess !== nothing && !stats.converged
        stats = solve_h2_ali!(ws,r,T,nH,nH2,nHe,nHp,ne,χ;tables,kwargs...)
    end
    stats.converged || error("H₂ transfer did not converge in $(stats.niters) iterations (change $(stats.max_dp))")
    xo = [_ortho(view(ws.pops,:,k),tables.model) for k in 1:ws.nz]
    H2MaterialField(tables,copy(ws.β_eff),copy(ws.J_eff),xo,collect(ρ),copy(ws.Λ_cont))
end

struct _LocalLevels{V}
    rates::Matrix{V}
    p::Vector{V}
    levels::H2Workspace{V}
end

function _LocalLevels(model,::Type{V}) where {V}
    n = length(model.levels)
    _LocalLevels(zeros(V,n,n),zeros(V,n),H2Workspace(model,V))
end

# Only five gas inputs and one implicit spin fraction, independent of the
# number of species, groups or simultaneous directions in the hydro Jacobian.
struct _LineTag end
const _LineDual = ForwardDiff.Dual{_LineTag,Float64,6}

"""One scratch area per simultaneous caller, reused across shells."""
struct H2MaterialWorkspace
    model::H2Model
    primal::_LocalLevels{Float64}
    tangent::_LocalLevels{_LineDual}
end

H2MaterialWorkspace(m::H2Model) = H2MaterialWorkspace(m,_LocalLevels(m,Float64),_LocalLevels(m,_LineDual))

function _local_levels!(work,field,k,gas,xo)
    T,nH,nH2,nHe,nHp = gas
    model = field.tables.model
    C = downward!(work.rates,field.tables,T,nH,nH2,nHe,nHp,xo)
    β,J = view(field.β,:,k),view(field.J,:,k)
    opr = pval(nH) == pval(nHp) == 0 ? 3.0 : nothing
    p = _stationary!(work.p,work.levels,T,model,C,J,β,opr)
    return _ortho(p,model),nH2*_net_power(p,model.transitions,β,J)
end

function _local_solution!(work,field,k,gas,tol,max_iter)
    x = field.ortho[k]
    for _ in 1:max_iter
        next,rate = _local_levels!(work,field,k,gas,x)
        abs(next-x) <= tol && isfinite(rate) && return x,rate
        x = next
    end
    error("H₂ material spin iteration failed in shell $k after $max_iter iterations")
end

@inline _seed_line(x,i) = _LineDual(x,ForwardDiff.Partials(ntuple(j->Float64(i==j),Val(6))))

# Given x = f(g,x), differentiate the fixed point, not its iteration count.
# dΛ/dg = Λ_g + Λ_x f_g/(1-f_x). Retain the primal solve's value exactly.
function _material_gradient!(work,field,k,g,x)
    seeded = ntuple(i->_seed_line(g[i],i),Val(5))
    f,rate = _local_levels!(work,field,k,seeded,_seed_line(x,6))
    a,b = ForwardDiff.partials(f),ForwardDiff.partials(rate)
    abs(a[6]) < 1 || error("Noncontracting H₂ spin response in shell $k")
    grad = ntuple(i->b[i]+b[6]*(a[i]/(1-a[6])),Val(5))
    all(isfinite,grad) || error("Nonfinite H₂ material response in shell $k")
    grad
end

# A stage owns one scratch area and a small exact memo per shell. Every
# Jacobian direction at the same base state can reuse the same five partials.
const _SPIN_TOL = 1e-12
const _SPIN_ITERS = 50

# Re-evaluate the local equilibrium used by the gas solve, now retaining
# each population vector for the first ray sweep. No radiation history
# from another iteration or another step is required.
@noinline function _seed_local_chunk!(ws,field,T,nH,nH2,nHe,nHp,k1::Int,k2::Int)
    k1 <= k2 || return nothing
    work = _LocalLevels(field.tables.model,Float64)
    for k in k1:k2
        gas = (T[k],nH[k],nH2[k],nHe[k],nHp[k])
        _local_solution!(work,field,k,gas,_SPIN_TOL,_SPIN_ITERS)
        copyto!(view(ws.pops,:,k),work.p)
    end
    return nothing
end

function _seed_local!(ws,field,T,nH,nH2,nHe,nHp)
    size(field.β)==size(field.J)==(ws.ntrans,ws.nz) &&
        all(v -> length(v)==ws.nz,(field.ortho,T,nH,nH2,nHe,nHp)) ||
        throw(DimensionMismatch("H₂ guess and transfer grid differ"))
    nz = ws.nz
    nw = min(nz, max(Threads.nthreads(), 1))
    if nw > 1 && nz >= 16
        titan_pfor(nw) do tid
            k1 = ((tid - 1) * nz) ÷ nw + 1
            k2 = (tid * nz) ÷ nw
            _seed_local_chunk!(ws,field,T,nH,nH2,nHe,nHp,k1,k2)
        end
    else
        _seed_local_chunk!(ws,field,T,nH,nH2,nHe,nHp,1,nz)
    end
end

struct _LineResponse
    gas::NTuple{5,Float64}
    x::Float64
    rate::Float64
    has_grad::Bool
    grad::NTuple{5,Float64}
end

struct H2Stage
    field::H2MaterialField
    work::H2MaterialWorkspace
    slot_works::Vector{Union{Nothing,H2MaterialWorkspace}}
    memo::Vector{Union{Nothing,_LineResponse}}
    guard::ReentrantLock
end

function H2Stage(field::H2MaterialField,nz::Int)
    length(field.ρ) == nz || throw(DimensionMismatch("H₂ field and gas mesh differ"))
    H2Stage(field,H2MaterialWorkspace(field.tables.model),
            Union{Nothing,H2MaterialWorkspace}[nothing for _ in 1:TITAN_MAX_SLOTS],
            fill(nothing,nz),ReentrantLock())
end

@inline function _stage_work_slot(stage::H2Stage)
    s = titan_slot()
    if 1 <= s <= TITAN_MAX_SLOTS
        w = @inbounds stage.slot_works[s]
        if w === nothing
            w = H2MaterialWorkspace(stage.field.tables.model)
            @inbounds stage.slot_works[s] = w
        end
        return w, true
    end
    return stage.work, false
end

"""
    material_cooling!(work, field, k, ρ, T, nH, nH2, nHe, nHp; tol=1e-12, max_iter=50)

Net gas loss [erg cm⁻³ s⁻¹] with v1's held ALI coefficients. Use cgs inputs
and temperature in K. At fixed continuum opacity per mass and excess intensity,
the absorbed power scales with mass density. Return it to the gas once.
The loss is distinct from the multigroup IR exchange. The spin accuracy is
the absolute fraction used in the transfer verification. The iteration limit
matches v1, with explicit failure on exhaustion. Supports first derivatives.
"""
function material_cooling!(work::H2MaterialWorkspace,field::H2MaterialField,k,ρ,T,nH,nH2,nHe,nHp;
                           tol=_SPIN_TOL,max_iter=_SPIN_ITERS)
    work.model === field.tables.model || throw(ArgumentError("H₂ material workspace model differs"))
    0 < tol < 1 && max_iter > 0 || throw(ArgumentError("Invalid spin controls"))
    _material_loss!(work,field,k,ρ,(T,nH,nH2,nHe,nHp),tol,max_iter,nothing)
end

function material_cooling!(stage::H2Stage,k,ρ,T,nH,nH2,nHe,nHp)
    w, lockfree = _stage_work_slot(stage)
    if lockfree
        return _material_loss!(w,stage.field,k,ρ,(T,nH,nH2,nHe,nHp),_SPIN_TOL,_SPIN_ITERS,stage.memo)
    end
    @lock stage.guard _material_loss!(w,stage.field,k,ρ,(T,nH,nH2,nHe,nHp),
                                      _SPIN_TOL,_SPIN_ITERS,stage.memo)
end

function _material_loss!(work,field,k,ρ,gas,tol,max_iter,memo)
    0 < pval(ρ) < Inf || throw(ArgumentError("Invalid density"))
    any(v->v isa ForwardDiff.Dual && ForwardDiff.value(v) isa ForwardDiff.Dual,gas) &&
        throw(ArgumentError("H₂ material response only supports first derivatives"))
    g = map(pval,gas)
    tangent = any(v->v isa ForwardDiff.Dual,gas)
    entry = memo === nothing ? nothing : @inbounds(memo[k])
    z5 = (0.0, 0.0, 0.0, 0.0, 0.0)
    if entry === nothing || entry.gas != g
        x,rate = _local_solution!(work.primal,field,k,g,tol,max_iter)
        if tangent
            grad = _material_gradient!(work.tangent,field,k,g,x)
            memo === nothing || (@inbounds memo[k] = _LineResponse(g,x,rate,true,grad))
        else
            grad = z5
            memo === nothing || (@inbounds memo[k] = _LineResponse(g,x,rate,false,z5))
        end
    elseif tangent && !entry.has_grad
        rate = entry.rate
        grad = _material_gradient!(work.tangent,field,k,g,entry.x)
        memo === nothing || (@inbounds memo[k] = _LineResponse(g,entry.x,rate,true,grad))
    else
        rate,grad = entry.rate,entry.grad
    end
    loss = rate - field.absorbed[k]*(ρ/field.ρ[k])
    if tangent
        for j in 1:5
            loss += grad[j]*(gas[j]-g[j])
        end
    end
    loss
end
