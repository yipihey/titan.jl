# Separate outer sampling from central resolution without changing a saved state.
# Julia arguments: TABLE_ROOT NEW_DIR Z19_100 Z19_200
include("h2_interval.jl")
using Titan.Constants: R_SUN
using Titan.Trbdf2: H2Coupling, initialize_h2!
using Titan.ExplorerFrame: explorer_frame

function sample_grids(tables_path,out,small,large)
    tables = Experiment.H2Inputs.load(tables_path)
    a,b = profiles(small),profiles(large)
    a.cfg == b.cfg && a.initial.s.nz == 100 && b.initial.s.nz == 200 ||
        error("Expected two standard cloud controls")
    ref = b.initial.s
    first_r = ref.r[2]/R_SUN
    outer = ref.r[end]/R_SUN
    # With n shells there are n-1 logarithmic intervals beyond the
    # central sphere. Holding their spacing fixes all shared outer faces.
    function evaluate(n,equivalent)
        inner = n == equivalent ? first_r : outer*(first_r/outer)^((n-1)/(equivalent-1))
        (;st,cfg,bc) = Titan.ABN02.production(:z19;nz=n,inner_rsun=inner,h2_tables=tables)
        d = Titan.Config.config_to_dict(cfg)
        d["hydro"]["compatible_gravity_work"] = true
        cfg = Titan.Config.config_from_dict(d)
        cfg == b.cfg && st.m[end] == ref.m[end] || error("Different input controls")
        lines = H2Coupling(tables,n)
        cost = @timed initialize_h2!(st,cfg,bc,lines)
        frame = explorer_frame(st,cfg;bc,lines)
        loss = only(v for (key,_,v) in frame.fields if key=="h2_line_net")
        profile = (;s=st,gas_loss=Float64.(Float32.(loss)))
        if n == equivalent && n in (100,200)
            saved = (n == 100 ? a : b).initial
            isequal(profile,saved) || error("The $n-shell reference did not reproduce")
        end
        (;n,equivalent,profile,inner_cm=st.r[2],luminosity=last(lines.ws.luminosity),seconds=cost.time)
    end
    mkdir(out)
    # Recompute both archived controls to check inputs and operator version.
    grids = [evaluate(n,m) for (n,m) in ((100,100),(200,200),(100,200),(100,400),(200,400),(400,400))]
    for (i,j) in ((1,2),(3,2),(2,6),(4,6),(5,6),(1,6),(3,6))
        x,y = grids[i],grids[j]
        diff = distances(x.profile,y.profile)
        row = (;x.equivalent,x.inner_cm,x.luminosity,ref_L=y.luminosity,
               relative_L=x.luminosity/y.luminosity-1,diff...)
        println(row)
        Experiment.append_row(joinpath(out,"sampling.csv"),row)
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && sample_grids(ARGS...)
