# Published Run 110 checkpoint ranges. The prior trial has a distinct
# step counter. Compare clocks before continuing across scheduled outputs.
function interval_spec(name)
    name=="shell78" && return (1514,1554,78,nothing)
    name=="core" && return (954,1092,66,nothing)
    name=="advance" && return (1092,1287,70,1053)
    name=="million" && return (1287,1725,78,1186)
    error("Unknown interval")
end
