# Offline Run 60 diagnostic. Running this file only measures scratch
# directions. The separate projection trial supplies a rescue hook.
include("cloud_newton_trace.jl")
using LinearAlgebra
const NK = Titan.NewtonKrylov
const products = Ref(Matrix{Float64}(undef,0,0))
const basis_mask = Ref(falses(0))
const last_column = Ref(0)
const scratch = Ref{NK.NKWorkspace}()

function capture_product(nk,k,w)
    if k==1
        size(products[])==size(nk.Z) || (products[] = similar(nk.Z))
        basis_mask[] = BitVector(nk.floor_mask)
    end
    copyto!(view(products[],:,k),w)
    last_column[] = k
    nothing
end

# Same columns of Z as the final GMRES solve, including zero constrained
# corrections. JZ still has all rows before orthogonalization. Minimize
# ||W(R+JZ y)||₂ with the nonlinear merit weights on every equation.
function projected_fit(R,weights,JZ,Z,indices=nothing)
    A = weights .* JZ
    b = -(weights .* R)
    if isnothing(indices)
        y = A \ b
    else
        # A unit relative energy change has the cost of the entire
        # initial residual. At a minimum, dotting the normal equations
        # with y gives ||P*y||² = dot(A*y,b) - ||A*y||² ≤ ||b||²/4.
        # The selected relative changes have norm at most one half.
        # The linear prediction below excludes this auxiliary penalty.
        P = norm(b) .* Z[indices,:]
        y = [A; P] \ [b; zeros(length(indices))]
    end
    return Z*y,A*y-b
end

function least_squares(R,weights,JZ,Z)
    direction,linear = projected_fit(R,weights,JZ,Z)
    return direction,norm(linear)
end

function energy_rows(L,nz)
    [(m-1)*L.neqn+Titan.Residuals.idx_E(L,g) for m in 1:nz for g in 1:L.ng]
end

# Restrict the cost to energies that would leave the exact inverse
# branch of Titan's _linear_to_posmap_step. A large positive increase
# from a tiny energy does not, by itself, require any penalty.
function decreasing_fit(R,weights,JZ,Z,rows)
    d,linear = projected_fit(R,weights,JZ,Z)
    selected = Int[]
    rounds = 0
    while true
        added = [i for i in rows if d[i]<-0.9]
        isempty(added) && return (;d,linear,rounds,count=length(selected))
        # In exact arithmetic the selected norm is at most one half.
        # Failure can indicate an ill-conditioned least squares solve.
        # Discard the direction rather than cycling or clipping entries.
        any(in(selected),added) && return nothing
        append!(selected,added)
        rounds += 1
        d,linear = projected_fit(R,weights,JZ,Z,selected)
    end
end

function probe(st,old,nk,cfg,bc,L,sc_it,dt,theta,it,δ_zero,trace_x_weight,
               underflow_guard,u_grid_prescribed,tpre_it,row_mer,w_row,merit0;
               indices=nothing,logfile=tracefile[],inspect=false)
    k = last_column[]
    k>0 && basis_mask[]==nk.floor_mask || error("No matching basis")
    Z = view(nk.Z,:,1:k)
    all(iszero,view(Z,nk.floor_mask,:)) || error("Nonzero constrained correction")
    weights = w_row ./ ifelse.(row_mer .> 0,row_mer,1.)
    JZ = view(products[],:,1:k)
    if indices===:decreases
        fit = decreasing_fit(nk.R0,weights,JZ,Z,energy_rows(L,st.nz))
        Experiment.append_row(joinpath(dirname(logfile),"restrictions.csv"),
            (;step=st.step+1,solve=solve_number[],iteration=it,
              rounds=isnothing(fit) ? missing : fit.rounds,
              selected=isnothing(fit) ? missing : fit.count))
        (isnothing(fit) || fit.count==0) && return nothing
        direction,linear = fit.d,fit.linear
    else
        direction,linear = projected_fit(nk.R0,weights,JZ,Z,indices)
    end
    predicted = norm(linear)
    all(isfinite,direction) && isfinite(predicted) || error("Nonfinite projection")
    if !isassigned(scratch)
        scratch[] = NK.NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    end
    ws = scratch[]
    copyto!(ws.δ,direction)
    copyto!(ws.floor_mask,nk.floor_mask)
    copyto!(ws.E[3],nk.E[3])
    copyto!(ws.R0,nk.R0)
    # Use the production mapping for radiation, abundances, grid and w.
    dmax,dexp = NK.map_probe!(ws,st,old,cfg,bc,L,w_row,trace_x_weight,sc_it,theta,dt)
    all(isfinite,(dmax,dexp)) || error("Nonfinite mapped projection")
    trial = copy(st)
    cache = deepcopy(tpre_it)
    α = min(1.,4/max(dexp,4.))
    # Same first twelve fresh-band trials. Skip all relaxed acceptance
    # branches. A measured decrease never changes the original iterate.
    for j in 1:12
        (j==2 || α<1) && copyto!(ws.δ,ws.gdir)
        merit = NK._trial_merit!(trial,st,ws,δ_zero,sc_it,old,cfg,bc,L,dt,theta,α,
                                 underflow_guard,u_grid_prescribed,cache,row_mer,w_row)
        threshold = (1-1e-4*α)*merit0
        passed = isfinite(merit) && merit<merit0 && merit<=threshold
        Experiment.append_row(logfile,(;step=st.step+1,solve=solve_number[],iteration=it,
            dt,theta,k,masked=count(nk.floor_mask),merit0,predicted,dmax,dexp,
            trial=j,alpha=α,merit,threshold,passed))
        if inspect && isfinite(merit)
            measured = ws.R_try .* weights
            gap = measured .- (α .* linear .+ (1-α) .* weights .* nk.R0)
            peak = argmax(abs.(gap))
            raw = argmax(abs.(direction))
            gas = [(m-1)*L.neqn+L.it for m in 1:st.nz]
            Experiment.append_row(logfile*".rows.csv",
                (;step=st.step+1,solve=solve_number[],iteration=it,trial=j,
                  node=cld(peak,L.neqn),row=mod1(peak,L.neqn),masked=nk.floor_mask[peak],
                  discrepancy=gap[peak],value=measured[peak],raw_node=cld(raw,L.neqn),
                  raw_row=mod1(raw,L.neqn),raw_change=direction[raw],
                  gas_before=dt*sum(nk.R0[gas]),gas_after=dt*sum(ws.R_try[gas])))
        end
        passed && return (;alpha=α,merit)
        α *= 0.5
    end
    nothing
end

function solver_file(root,name,expected)
    path = joinpath("src","solver",name*".jl")
    file = joinpath(pkgdir(Titan),path)
    Experiment.digest(file)==Experiment.digest(joinpath(root,"source",path))==expected ||
        error("Wrong $name revision")
    return file,read(file,String)
end

function install_probe(root;rescue=nothing,modify=identity)
    file,src = solver_file(root,"GMRES","e57bea8c4a64eae64d7d915761609d9ce15819387f89326cc7ffa9d5466de3d2")
    marker = "# Modified Gram-Schmidt"
    count(marker,src)==1 || error("Unknown basis construction")
    src = src[first(findfirst("function gmres_solve!",src)):end]
    src = replace(src,"n = nk.n"=>"Main.last_column[] = 0\n    n = nk.n";count=1)
    Base.include_string(NK,replace(src,marker=>"Main.capture_product(nk,k,w)\n        "*marker),file)
    file,src = solver_file(root,"NewtonKrylov","a2e0c9d4702e22afa5bc983eeca52ca800cc3e832469c12299a7e31b69c984b7")
    start = first(findfirst("function newton_solve!",src))
    body = src[start:last(findnext("\nend\n",src,start))]
    # Reuse exactly the transformation used by a fresh Newton solve.
    a = first(findnext("if L.iw > 0",body,last(findfirst("gmres_it = 1\n",body))))
    b = first(findnext("if !isfinite(dmax)",body,a))
    mapcode = """function map_probe!(nk,st,old,cfg,bc,L,w_row,trace_x_weight,sc_it,θ,dt)
        used_reuse = false
        $(body[a:prevind(body,b)])
        return dmax,dmax_exp
    end"""
    Base.include_string(NK,mapcode,file)
    entry = "tol    = cfg.solver.newton_tol"
    mark = "Threads.atomic_add!(NCAUCHY_TOTAL, 1)"
    count(entry,body)==count(mark,body)==1 || error("Unexpected fallback")
    call = """Main.probe(st,old,nk,cfg,bc,L,sc_it,dt,θ,it,δ_zero,trace_x_weight,
                       underflow_guard,u_grid_prescribed,tpre_it,row_mer,w_row,merit0)"""
    body = replace(body,entry=>"Main.solve_number[] += 1\n    "*entry)
    if isnothing(rescue)
        body = replace(body,mark=>call*"\n            "*mark)
    else
        site = "did_cauchy = true"
        count(site,body)==1 || error("Expected one rescue site")
        body = replace(body,site=>site*"\n"*rescue)
    end
    Base.include_string(NK,modify(body),file)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)>=6 || error("Expected TABLES RUN PIN OUTPUT TARGET_S ANCHOR...")
    tables,root,pin,out,target = ARGS[1:5]
    anchors = parse.(Int,ARGS[6:end])
    BLAS.get_num_threads()==1 && Threads.nthreads()==1 || error("Use one thread")
    install_probe(root)
    mkdir(out)
    for k in anchors
        solve_number[] = 0
        Base.invokelatest(trace_step,tables,root,pin,joinpath(out,string(k)),k,parse(Float64,target),true)
    end
end
