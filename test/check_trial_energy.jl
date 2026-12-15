# Compare energies at the same clock, independently of the intermediate
# states or controller. Use the original solver's EOS and halo.
include("../scripts/cloud_increment.jl")
include("../scripts/replay_tables.jl")

function compare_trial_energy(tables,root,parent,out,start,counts;proposal=false)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    replay_tables(tables,cfg)
    path(dir,i) = joinpath(dir,"trial-$i.h5")
    a,ca = load_checkpoint(path(parent,start))
    b,cb = load_checkpoint(path(proposal ? joinpath(out,"bins-1") : parent,start+1))
    @assert a.step==start && b.step==start+1 && a.r==b.r && ca==cb==cfg
    @assert (b.time,b.time_lo)==Titan.State.clock_after(a.time,a.time_lo,b.dt)
    proposal && @assert a.dt_next==b.dt
    parts(st) = _energy_components(st,cfg,bc.ext_halo)
    initial,ref = parts(a),parts(b)
    x = shell_energies(b,cfg)
    for n in counts
        st,c = load_checkpoint(path(joinpath(out,"bins-$n"),start+n))
        @assert st.step==start+n && st.r==a.r && c==cfg
        @assert (st.time,st.time_lo)==(b.time,b.time_lo)
        y = shell_energies(st,cfg)
        delta = [q.energy-p.energy for (p,q) in zip(x,y)]
        k = argmax(abs.(delta))
        # At a fixed radius split Δ(me) symmetrically into m̄ Δe + ē Δm.
        function terms(i)
            V = zone_volume(b.r[i],b.r[i+1],true)
            m0,m1 = BigFloat(b.rho[i])*V,BigFloat(st.rho[i])*V
            e0,e1 = x[i].energy/m0,y[i].energy/m1
            (;thermal=(e1-e0)*(m1+m0)/2,loading=(m1-m0)*(e1+e0)/2)
        end
        split = terms.(1:b.nz)
        de = Float64(sum(z.thermal for z in split))
        dm = Float64(sum(z.loading for z in split))
        s = parts(st)
        d = map((u,v)->Float64(u-v),s,ref)
        # Preserve extended precision across the difference and sum.
        interval = Float64(sum(map(-,values(s),values(initial))))
        offset = Float64(sum(map(-,values(s),values(ref))))
        row = (;n,interval,offset,d...,gas=Float64(sum(delta)),
                gross=Float64(sum(abs,delta)),k,largest=Float64(delta[k]),
                spacing=Float64(x[k].spacing),changed=count(!iszero,delta),
                de,dm,largest_de=Float64(split[k].thermal),largest_dm=Float64(split[k].loading))
        n==first(counts) && println(join(keys(row),","))
        println(join(values(row),","))
    end
end

proposal=first(ARGS)=="--proposal"
proposal && popfirst!(ARGS)
compare_trial_energy(ARGS[1:4]...,parse(Int,ARGS[5]),parse.(Int,ARGS[6:end]);proposal)
