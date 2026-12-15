# Load with -L before cloud_lw_partition.jl. Reuse the pinned driver's
# existing schedule checks for a comparison at every accepted Run 66 clock.
# A rejected, shorter or otherwise unmatched step cannot be published.
using SHA
length(ARGS)==9 || error("Expected TABLES RUN PIN SCHEDULE SERIES OUT FIRST LAST STEPS.csv")
const comparison_table=pop!(ARGS)
const comparison_stop=parse(Int,pop!(ARGS))
const comparison_first=parse(Int,ARGS[7])
@assert length(readlines(ARGS[4]))<=comparison_first<=comparison_stop
const comparison_digest=bytes2hex(sha256(read(comparison_table)))

function comparison_rows(contract)
    mark_lw!(contract)
    contract["methods"][basename(@__FILE__)]=Experiment.digest(@__FILE__)
    contract["trial"]["steps"]=comparison_digest
    lines=readlines(comparison_table)
    @assert startswith(first(lines),"step,time,time_lo,dt,") && length(lines)>comparison_stop
    # The original schedule has an extra column after the step number.
    [replace(line,","=>",,";count=1) for line in lines[2:comparison_stop+1]]
end

function scheduled_leg end
function run_cloud(lit,root,pin,schedule,dir::String,capacity,ray_rows,stop,resume_path)
    @assert basename(PROGRAM_FILE)=="cloud_lw_partition.jl" && stop==comparison_first && dir==folder
    start=first(findfirst("function run_cloud(",body))
    loop=body[start:last(findnext("\nend\n",body,start))]
    @assert count(resume,loop)==1
    Base.include_string(Main,replace(loop,
        "function run_cloud("=>"function scheduled_leg(",
        resume=>resume*"\n        records=comparison_rows(contract)"),driver)
    Base.invokelatest(scheduled_leg,lit,root,pin,schedule,dir,capacity,ray_rows,comparison_stop,resume_path)
    @assert Experiment.digest(comparison_table)==comparison_digest
end
