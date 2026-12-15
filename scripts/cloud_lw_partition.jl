# Paired experiment with cloud_lw_endpoint.jl. Hold only group 3 in
# the initial material predictor. The post-correction Newton solve
# always uses all the original equations, weights and exit criteria.
using SHA
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use an isolated process")
const holding_lw=Ref(false)

function predict_material!(st,old,nk,cfg,bc,L,args...;kwargs...)
    @assert !holding_lw[] && !checking_lw[]
    @assert L.ng==6 && cfg.radiation.edges_ev[2:3]==[11.2,13.58993546844375]
    energy,flux=copy(st.E[3,:]),copy(st.F[3,:])
    # Never exchange a factorization between different systems.
    nk.have_saved_band=false
    holding_lw[]=true
    try
        result=Titan.NewtonKrylov.newton_solve!(st,old,nk,cfg,bc,L,args...;kwargs...)
        @assert isequal(energy,st.E[3,:]) && isequal(flux,st.F[3,:])
        return result
    finally
        holding_lw[]=false
        nk.have_saved_band=false
    end
end

function set_lw_rows!(v,L,nz,x)
    for k in 1:nz+1
        offset=(k-1)*L.neqn
        k<=nz && (v[offset+Titan.Residuals.idx_E(L,3)]=x)
        v[offset+Titan.Residuals.idx_F(L,3)]=x
    end
    v
end

function predictor_body(src)
    weight="_row_weights(st, L, trace_x_weight)"
    marker="if did_floor_proj"
    @assert count(weight,src)==4 && count(marker,src)==1
    replace(src,weight=>"(Main.holding_lw[] ? Main.set_lw_rows!($weight,L,st.nz,0.0) : $weight)",
            marker=>"""
            if Main.holding_lw[]
                Main.set_lw_rows!(nk.floor_mask,L,st.nz,true)
                _decouple_floor_mask_band!(nk,L)
                did_floor_proj=true
            end
            """*marker)
end

# Install this one change in the pinned endpoint experiment only.
# The original loaders verify the solver, driver and diagnostic files.
endpoint=joinpath(@__DIR__,"cloud_lw_endpoint.jl")
code=read(endpoint,String)
@assert bytes2hex(sha256(code))=="bcccd99b82f43369a5d6a50eea9249d9bb4dc9eb777bfc75ef66d194c4e8a362"
function partition_setup(source)
    marker="replace(body,marker=>hook*marker)"
    @assert count(marker,source)==1
    replace(source,marker=>"replace(Main.predictor_body(body),marker=>hook*marker)")
end
entry="Base.include_string(Main,replace(text,"
call="before=newton(st,"
@assert count(entry,code)==1 && count(call,code)==2
patched=replace(code,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use an isolated process\")"=>"",
    entry=>"text=partition_setup(text)\n"*entry,
    "gm=nk.gmres_total\n        "*call=>"gm=nk.gmres_total\n        before=Main.predict_material!(st,",
    "for f in (\\\"cloud_lw_endpoint.jl\\\","=>"for f in (\\\"cloud_lw_partition.jl\\\",\\\"cloud_lw_endpoint.jl\\\",")
@assert count("before=Main.predict_material!",patched)==count("cloud_lw_partition.jl",patched)==1
Base.include_string(Main,patched,endpoint)
