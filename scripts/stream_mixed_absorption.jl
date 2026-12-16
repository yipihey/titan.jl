# Isolated sensitivity trial. Apply only the absorption implied by NEW
# mixed divergence to the paired energy equations. No projection of past
# discrepancies and no change to the characteristic source or history.
@assert basename(PROGRAM_FILE)=="stream_mixed_probe.jl"
const absorption_driver=@__FILE__
function energy_absorption_rows! end

function mixed_rows!(root::String)
    file=joinpath(@__DIR__,"stream_mixed_probe.jl")
    @assert Experiment.digest(file)=="00a9b6144a6f2a365d3151da82a64df06cfaed16ec71e3e0df51d30a972dc770"
    src=read(file,String)
    head="function mixed_rows!(root)"
    code=src[first(findfirst(head,src)):first(findfirst("function record!",src))-1]
    marker="rad_tr_g=storage/dt + C_LIGHT*(transport_c[k+1]-transport_c[k]) + force"
    @assert count(marker,code)==1
    # Response to a constant additional divergence with the existing
    # interval coefficients. ray_weights returns 1-w accurately at zero.
    correction="""
            if transport_c!==ir_power
                extra_c=(transport_c[k+1]-ir_power[k+1])-(transport_c[k]-ir_power[k])
                if !iszero(extra_c)
                    h_ir=C_LIGHT*(θ==0.5 ? dt*(1+Main.B_BDF) : dt)
                    tau_abs=h_ir*(dθ[k]*kap_E[1,k]+rws.mol_ir[k][2])
                    value(tau_abs)>=0 || error("Negative true absorption in mixed trial")
                    absorbed=-C_LIGHT*extra_c*Main.CT.ray_weights(tau_abs)[3]
                    xch_g+=absorbed
                    if !(k<=length(sc.rad_therm) && sc.rad_therm[k])
                        R[off+L.it]-=absorbed
                    end
                    if diag_out!==nothing
                        diag_out[:characteristics].absorbed[k]=absorbed
                    end
                end
            end
    """
    # Allocate the observer only when final diagnostics are requested.
    hook="transport_c=ir_power"
    @assert count(hook,code)==1
    prepare="""
            if g==1 && ir_power!==nothing && diag_out!==nothing
                diag_out[:characteristics]=merge(diag_out[:characteristics],(;absorbed=zeros(T,nz)))
            end
    """
    # Insert the two snippets at the generator's single assembly call.
    patch="Base.include_string(Titan.Residuals,replace(rows,"
    @assert count(patch,code)==1
    code=replace(code,head=>"function energy_absorption_rows!(root,prepare,correction,marker)",
        patch=>"exchange=replace(exchange,marker=>marker*correction)\n    "*patch,
        "transport_c=ir_power\""=>"transport_c=ir_power\\n\"*prepare")
    Base.include_string(Main,code,file)
    Base.invokelatest(energy_recorder!)
    Base.invokelatest(energy_absorption_rows!,root,prepare,"\n"*correction,marker)
end

function energy_recorder!()
    Base.include_string(Main,raw"""
        function record!(dir::String,st,stage,before,L,r,s::Stream,measured,nlinear::Int,cfg,bc)
            invoke(record!,Tuple{String,Any,Any,Any,Any,Any,Any,Any,Int,Any,Any},dir,st,stage,before,L,r,s,measured,nlinear,cfg,bc)
            for (i,a) in enumerate(s.stages), k in eachindex(a.absorbed)
                iszero(a.absorbed[k]) && continue
                Experiment.append_row(joinpath(dirname(dir),"absorbed.csv"),
                    (;step=st.step,i,k,erg=a.h/C_LIGHT*a.absorbed[k],driver=Experiment.digest(absorption_driver)))
            end
        end
    """,absorption_driver)
end
