# The two solvers share the checkpoint format. Read every state field,
# controller, radiation history and H2 population through the normal reader.
using Titan
using Printf
function identical(a,b)
    left,cfg = load_checkpoint(a)
    right,other = load_checkpoint(b)
    cfg==other && isequal(left,right) || error("State mismatch: $a $b")
    run(`h5diff $a $b`)
    println("Exact match ",relpath(b,root))
end
root = only(ARGS)
for step in 0:2
    name = @sprintf("ck_%09d.h5",step)
    identical(joinpath(root,"control","ck",name),joinpath(root,"candidate","ck",name))
end
for name in ("fine-69","fine-75","fine-93","dense-240","dense-280")
    for file in ("tr-stage-only.h5","bins-1.h5")
        identical(joinpath(root,"base",name,file),joinpath(root,"stream",name,file))
    end
end
