const assert=require("node:assert/strict");
const fs=require("node:fs"),vm=require("node:vm"),path=require("node:path");
const html=fs.readFileSync(path.join(__dirname,"../explorer/index.html"),"utf8");
const calls=[];
const ctx={finite:Number.isFinite,RUNS:{run1:{sparse:true,frames:[]}},requestSparseWindow:(_,i)=>calls.push(i)};
for(const name of ["shellMean","readyOverlay"]){
  const a=html.indexOf("function "+name+"("),b=html.indexOf("\n}",a);
  assert(a>=0 && b>a,name);
  vm.runInNewContext(html.slice(a,b+2),ctx);
}
const profile={logr_o:[0,1],logrho:[1,0],logT:[1,2]};
const mean=ctx.shellMean(profile,.5,2);
// Volumes after removing 4pi/3 are 7/8 and 7.
assert.equal(mean.first,1);
assert.equal(mean.last,2);
assert.equal(mean.density,2);
assert.equal(mean.temperature,50);
assert.equal(ctx.shellMean(profile,0,1).last,1);
assert.equal(ctx.shellMean(profile,1,10).first,2);
for(const [l,r] of [[0,11],[1,1],[2,1],[NaN,2]]) assert.equal(ctx.shellMean(profile,l,r),null);
for(const patch of [{logT:[NaN,2]},{logr_o:[0,0]},{logrho:[0,NaN]}])
  assert.equal(ctx.shellMean({...profile,...patch},0,2),null);
const overlay={k:"run1",fr:{_idx:5,_loaded:false}};
assert.equal(ctx.readyOverlay(overlay).fr,null);
assert.deepEqual(calls,[5]);
overlay.fr._loaded=true;
assert.equal(ctx.readyOverlay(overlay),overlay);
