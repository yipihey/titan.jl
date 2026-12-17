# Population initializers for comparison only. Always follow with full ALI.
import Titan.H2Lines as Lines

function local_guess!(ws,x,field)
    work = Lines._LocalLevels(field.tables.model,Float64)
    for k in eachindex(x.T)
        gas = (x.T[k],x.n[1][k],x.n[2][k],x.n[3][k],x.n[4][k])
        Lines._local_solution!(work,field,k,gas,1e-12,50)
        copyto!(view(ws.pops,:,k),work.p)
    end
end

function thin_guess!(ws,tables,x)
    # Isolated cells exposed to the same incident CMB. Start the local
    # spin iteration in the high-temperature statistical ratio.
    bg = [Lines._planck_Bnu(t.ν,x.T_cmb) for t in tables.model.transitions]
    field = Lines.H2MaterialField(tables,ones(ws.ntrans,ws.nz),repeat(bg,1,ws.nz),
                                 fill(0.75,ws.nz),x.ρ,zeros(ws.nz))
    local_guess!(ws,x,field)
end
