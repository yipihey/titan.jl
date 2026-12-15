# Compare complete prescribed trajectories. The pressure is computed
# on the same shell/annulus quadrature as the control.
using HDF5, Test
include("../scripts/experiment.jl")

function column(path,key)
    lines=readlines(path)
    i=only(findall(==(key),split(first(lines),',')))
    [parse(Float64,split(x,',')[i]) for x in lines[2:end]]
end

function describe(dir,capacity;subdivided=false)
    file=joinpath(dir,"steps.csv")
    cost=joinpath(dir,"cost.csv")
    s(k)=column(file,k)
    t(k)=column(cost,k)
    raw=s("raw")
    escaped=s("escaped")
    peak=maximum(s("pieces"))
    # The unrefined initial sphere has a single strip per directed
    # half chord. Each update adds at most one knot per segment.
    if !subdivided
        @test all(s("before").<=vcat(10100.,s("pieces")[1:end-1]).+10100)
    end
    if capacity>0
        @test peak<=10100*capacity
    end
    (;raw,escaped,peak=Int(peak),before=Int(maximum(s("before"))),
        shell=maximum(s("shell")),gap=maximum(abs,s("gap")),
        absolute=maximum(s("absolute")),sweep=sum(t("sweep")),reduction=sum(t("reduce")),
        allocated=Int(sum(t("allocated"))),rss=Int(maximum(t("rss"))),
        bytes=Int(maximum(t("field_bytes"))))
end

function compare(source,dir,out,capacities;control=joinpath(dir,"0"),subdivided=false)
    data=h5open(read,source)
    name=basename(dir)
    r,bath=data["r_cm"],data["bath_erg_cm3"]
    n=length(r)-1
    @test n==100 && r[1]==0.
    volume=(4π/3).*diff(r.^3)
    area=4π.*r[2:end].^2
    ref=h5open(read,joinpath(control,"result.h5"))
    baseline=describe(control,0)
    @test all(>(0.),baseline.raw)
    for capacity in capacities
        folder=joinpath(dir,string(capacity))
        x=h5open(read,joinpath(folder,"result.h5"))
        @test x["capacity"]==capacity
        @test x["r_cm"]==ref["r_cm"]==r
        @test x["cdt_cm"]==ref["cdt_cm"]==data["cdt_cm"]
        a=describe(folder,capacity;subdivided)
        @test a.raw==baseline.raw && length(a.raw)==length(x["cdt_cm"])
        Experiment.append_row(joinpath(out,"cost.csv"),(;name,capacity,a.sweep,a.reduction,
            a.allocated,a.rss,a.bytes))
        # Magnitudes of relative changes at each position, rather
        # than normalizing by the brightest part of the cloud.
        function report(key,delta,scale)
            @test all(isfinite,delta) && all(y->isfinite(y) && y>0,scale)
            scaled=abs.(delta)./scale
            peak,pos=findmax(scaled)
            Experiment.append_row(joinpath(out,"differences.csv"),(;name,capacity,key,
                peak,k=pos[1],stage=pos[2],delta=delta[pos],scale=scale[pos]))
            peak
        end
        for (field,energy) in (("energy","energy"),("average","average"),
                               ("pressure","energy"),("pressure_average","average"))
            d=x[field]-ref[field]
            magnitude=abs.(ref[energy])
            report(field,d,magnitude)
            report(field*"_total",d,bath.+ref[energy])
        end
        for (p,e) in (("pressure","energy"),("pressure_average","average"))
            factors(z)=(bath/3 .+ z[p])./(bath .+ z[e])
            f=factors(x)
            @test all(y->0<=y<=1,f)
            report(p*"_factor",f-factors(ref),ones(size(f)))
        end
        dP=x["power_c"]-ref["power_c"]
        report("power",dP,area.*(bath.+ref["average"]))
        report("power_excess",dP,area.*abs.(ref["average"]))
        L1(z)=vec(sum(volume.*abs.(z);dims=1))
        storage=L1(x["energy"]-ref["energy"])./L1(ref["energy"])
        difference=(a.escaped-baseline.escaped)./a.raw
        escape,i=findmax(abs.(difference))
        # Include instantaneous outward power separately since
        # positive and negative errors can cancel over a trajectory.
        pulse=abs.(dP[end,:]).*x["cdt_cm"]./a.raw
        Experiment.append_row(joinpath(out,"summary.csv"),(;name,capacity,a.peak,a.before,a.shell,
            a.gap,a.absolute,storage=maximum(storage),escape,i,pulse=maximum(pulse)))
    end
end

function study(root,examples,out)
    mkdir(out)
    late=joinpath(root,"endpoints.h5")
    for (name,bins,caps) in (("base",1,[0,8,16,32,64]),("fine",2,[0,8,16,32,64]),
                              ("long",0,[0,8,16,32,64,128]),("early",2,[0,32,64,128]),
                              ("moment",0,[0,32,64,128]))
        source=bins==0 ? late : joinpath(examples,"sources-$bins.h5")
        compare(source,joinpath(root,name),out,caps)
    end
    for i in (1,2,4,8,16)
        compare(late,joinpath(root,"layer$i"),out,i==2 ? [64,128] : [64];
                control=joinpath(root,"moment","0"),subdivided=true)
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && study(ARGS...)
