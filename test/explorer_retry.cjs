// Node only. Optionally pass a managed run to check the exported performance ledger.
const fs=require("node:fs"), path=require("node:path"), assert=require("node:assert/strict");
const page=fs.readFileSync(path.join(__dirname,"../explorer/index.html"),"utf8");
function source(name) {
  const start=page.indexOf("function "+name+"(");
  assert(start>=0,name);
  // Top-level functions can be one line or end with an unindented brace.
  const line=page.slice(start,page.indexOf("\n",start));
  return line.endsWith("}") ? line : page.slice(start,page.indexOf("\n}",start)+2);
}
const names=["positiveRatio","finiteRatio","retryCost","epoch","residual","clockDifference","sameClock",
  "timeSum","validAdvance","nearestStep","centralExtrema","elapsedTime","intervalEnergy","intervalCost"];
const interval=Function("finite",names.map(source).join("\n")+"\nreturn intervalCost")(Number.isFinite);
const rows=[0,1,2,3].map(step=>({step,time_s:step,dt_s:1,wall_s:[123,5,3,2][step],
  rej_newton:step===1?2:0,rej_err:step===1||step===3?1:0}));
const measure=()=>interval(rows,rows[3],rows[0]);
assert.equal(measure().retried_steps,2);
assert.equal(measure().wall_s_on_retried_steps,7);
assert.equal(measure().retried_wall_fraction,0.7);
assert.equal(interval(rows,rows[1],rows[2]).retried_wall_fraction,0);
rows[2].wall_s=NaN;
assert.equal(measure().wall_s_on_retried_steps,7);
assert(Number.isNaN(measure().retried_wall_fraction));
rows[2].wall_s=3;
for (const bad of [undefined,-1,0.5,NaN]) {
  rows[2].rej_err=bad;
  assert(Number.isNaN(measure().retried_steps));
  assert(Number.isNaN(measure().wall_s_on_retried_steps));
  assert.equal(measure().wall_s,10);
}
if (process.argv[2]) {
  function csv(name) {
    const lines=fs.readFileSync(path.join(process.argv[2],name),"utf8").split("\n").slice(0,-1);
    const keys=lines.shift().split(",");
    return lines.map(line=>Object.fromEntries(line.split(",").map((x,i)=>[keys[i],Number(x)])));
  }
  const perf=csv("export/perf.csv"), solver=csv("solver.csv");
  const history=perf.slice(0,Math.min(perf.length,solver.length));
  const frame=r=>({...r,time_s:r.t_s});
  const cost=interval(history,frame(history[0]),frame(history.at(-1)));
  let retried=0,wall=0;
  for (let i=1;i<history.length;i++) {
    assert.equal(history[i].step,solver[i].step);
    if (solver[i].rejected_newton+solver[i].rejected_error>0) {
      retried++;
      wall+=history[i].wall_s;
    }
  }
  assert.equal(cost.retried_steps,retried);
  assert.equal(cost.wall_s_on_retried_steps,wall);
  assert.equal(cost.retried_wall_fraction,wall/cost.wall_s);
  console.log(cost.from_step,cost.to_step,retried,wall,cost.retried_wall_fraction);
}
