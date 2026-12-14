# Identical face samples and time windows for each offline comparison.
function histories(study,project,out)
    d = "docs/verification/z19-density"
    f = joinpath(d,"nested199/pulse")
    if project=="red"
        study("red",ENV["RED"],"docs/verification/continuum/angular/continued/prefix.sha256",
              27:41,[119,120],27:41)
    elseif project=="z19"
        study("fine",ENV["FINE"],joinpath(d,"ir-response/fine/prefix.sha256"),
              [0;23;34;43;49:106],[137,138,139],49:106)
        study("short",ENV["FINE"],joinpath(f,"pin/prefix.sha256"),
              35:115,[113,114,115],35:115;
              replay=(ENV["TRIAL"],joinpath(f,"matched/longer/cold/replay.sha256")))
        study("dense",ENV["RUN"],joinpath(out,"57.sha256"),
              [0;23;34;41;42;43;49;54;60;70;100;120;160;180;200;210:240;260],
              [1,2,16,17],210:240)
    else
        error("Expected red or z19")
    end
end
