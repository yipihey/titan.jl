# Load with -L before cloud_lw_partition.jl. Solve the same proposed
# physical interval at three time resolutions in one process. Warm code
# is shared, but each resolution reads the original state and allocates
# new material, H2 and radiation workspaces.
length(ARGS)==7 || error("Expected TABLES RUN PIN SCHEDULE SERIES OUT FIRST")
const refinement_output=ARGS[6]
ARGS[6]=joinpath(refinement_output,"pending")
function fixed_partition_leg end

function proposal_duration(st,contract,n)
    @assert st.step+1==parse(Int,ARGS[7])
    fixed=st.dt_next/n
    t=_clock(st)
    goal=Titan.State.clock_after(t...,st.dt_next)
    for i in 1:n
        t=Titan.State.clock_after(t...,fixed)
    end
    t==goal || error("Subdivision misses the proposed clock")
    mark_lw!(contract)
    contract["methods"][basename(@__FILE__)]=Experiment.digest(@__FILE__)
    contract["trial"]["subdivisions"]=n
    fixed
end

function run_cloud(lit,root,pin,schedule,dir::String,capacity,ray_rows,stop,resume_path)
    @assert basename(PROGRAM_FILE)=="cloud_lw_partition.jl" && dir==folder
    # Reuse the verified driver. A retry below the cap should stop
    # this experiment before a different time can enter the comparison.
    start=first(findfirst("function run_cloud(",body))
    loop=body[start:last(findnext("\nend\n",body,start))]
    @assert all(count(s,loop)==1 for s in (resume,"cap=Inf","r.ok &&"))
    Base.include_string(Main,replace(loop,
        "function run_cloud("=>"function fixed_partition_leg(n,",
        resume=>resume*"\n        fixed=proposal_duration(st,contract,n)",
        "cap=Inf"=>"cap=fixed",
        "r.ok &&"=>"st.dt==fixed && r.ok &&"),driver)
    mkdir(refinement_output)
    for n in (1,2,4)
        @assert !holding_lw[] && !checking_lw[]
        count_lw[]=0
        Base.invokelatest(fixed_partition_leg,n,lit,root,pin,schedule,dir,capacity,ray_rows,
                          stop+n-1,resume_path)
        mv(dir,joinpath(refinement_output,"split$n"))
    end
end
