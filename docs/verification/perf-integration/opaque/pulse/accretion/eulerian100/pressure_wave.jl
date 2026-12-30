# Probe arithmetic only. No state or model changes.
include(joinpath(@__DIR__,"../../../../../../../scripts/pressure_precision.jl"))
include(joinpath(pkgdir(Titan),"scripts","replay_tables.jl"))

total(q) = q.p + q.t

function pressure_jump(s,c,cols,k)
    l,r = pressure_zone(s,c,cols,k),pressure_zone(s,c,cols,k+1)
    pl,pr = total(l.base),total(r.base)
    @assert eps(pl)==eps(pr)
    # Starting from the outer shell, replace one input at a time.
    # The last term contains the change in atomic outputs and turbulence.
    left = s.rho[k]
    temp = s.T[k]
    chem = s.x_chem[:,k]
    wide(;kwargs...) = total(pressure_parts(s,c,k+1,r.cr,BigFloat;kwargs...))
    a = wide(density=left)
    b = wide(density=left,temperature=temp)
    d = wide(density=left,temperature=temp,chemistry=chem)
    e = wide(density=left,temperature=temp,chemistry=chem,nuclei=s.Y_nuc[:,k])
    function with_tail(i,q)
        density=BigFloat(s.rho[i])+s.rho_lo[i]
        total(pressure_parts(s,c,i,q.cr,BigFloat;density))
    end
    units(x) = Float64(x/eps(pl))
    (;step=s.step,k,spacing=eps(pl),left=pl,right=pr,
      stored=units(pl-pr),wide=units(total(l.ref)-total(r.ref)),
      with_density_tail=units(with_tail(k,l)-with_tail(k+1,r)),
      density=units(a-total(r.ref)),temperature=units(b-a),chemistry=units(d-b),
      nuclear=units(e-d),other=units(total(l.ref)-e),rho_spacing=units(l.rho_shift),
      T_spacing=units(l.T_shift))
end

function wave(root,lit,out)
    ispath(out) && error("choose a new CSV file")
    rows=NamedTuple[]
    replay_tables(lit,root)
    for step in (0,41,53,63,69)
        f=joinpath(root,"ck","ck_"*lpad(string(step),9,'0')*".h5")
        s,c=load_checkpoint(f)
        @assert s.step==step && s.nz==233 && c.hydro.compensated_density
        cols=RH.state_lyman_cols(s,c)
        for k in (1,2,55,56,100,164)
            run(bits)=setprecision(() -> pressure_jump(s,c,cols,k),BigFloat,bits)
            low=run(128)
            row=run(256)
            high=run(512)
            @assert all(isfinite,values(row))
            delta(a,b)=maximum(abs(a[key]-b[key]) for key in keys(a))
            for key in keys(row)
                low[key]==row[key] || println((step,k,key,low[key],row[key],high[key]))
            end
            @assert row==high
            push!(rows,(;sha=Experiment.digest(f),row...,max_change_128=delta(row,low)))
        end
        println("verified ",step);flush(stdout)
    end
    foreach(r -> Experiment.append_row(out,r),rows)
end
wave(ARGS...)
