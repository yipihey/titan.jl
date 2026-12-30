// Compare the Explorer's Float32 inputs with the checkpoint pressure scale.
// Run from the checkout root. Read only the accepted prefix under test.
const fs = require("node:fs"), assert = require("node:assert/strict");
const [table,...roots] = process.argv.slice(2);
assert.equal(roots.length,2);
const html = fs.readFileSync("explorer/index.html","utf8");
const fn = name => {
  const start = html.indexOf("function "+name+"(");
  assert(start>=0);
  return html.slice(start,html.indexOf("\n}",start)+2);
};
const constants = html.match(/const G_CGS = .*R_SUN_CM = .*;/)[0];
const precision = new Function("finite", [constants,fn("positiveRatio"),fn("gasSoundSpeed"),
    fn("pressurePrecision"),"return pressurePrecision"].join("\n"))(Number.isFinite);
const [header,...lines] = fs.readFileSync(table,"utf8").trim().split("\n");
const keys = header.split(",");
const data = lines.map(s=>Object.fromEntries(s.split(",").map((v,i)=>[keys[i],Number(v)])));
console.log("nz,parent_shell,shell,minimum_units,maximum_units,net_flips,velocity_flips,max_precision_difference,flag_disagreements");
for (const [i,n] of [209,233].entries()) {
  const folder = roots[i]+"/export/";
  const meta = JSON.parse(fs.readFileSync(folder+"frames.json","utf8"));
  const fd = fs.openSync(folder+"frames.f32","r");
  const profiles = new Map();
  for (const frame of meta.frames) {
    const step = frame.s[meta.scalars.indexOf("step")];
    if (step>77) continue;
    assert.equal(frame.n,n);
    const f = {};
    for(const key of ["logr_o","logrho","u","cv_mach","cv_PtP","mom_gravity"]){
      const j=meta.fields.findIndex(([k])=>k===key);
      assert(j>=0);
      const buf=Buffer.alloc(4*n);
      assert.equal(fs.readSync(fd,buf,0,buf.length,frame.off+j*buf.length),buf.length);
      f[key]=Array.from({length:n},(_,k)=>buf.readFloatLE(k*4));
    }
    profiles.set(step,precision(f));
  }
  fs.closeSync(fd);
  for(let k=1;k<=190;k++){
    const rows=data.filter(r=>r.nz===n && r.parent_shell===k);
    assert.equal(rows.length,78);
    const units=rows.map(r=>r.gravity_units);
    let mismatch=0;
    const errors=rows.map((r,j)=>{
      assert.equal(r.step,j);
      const shown=profiles.get(j)[r.shell-1];
      assert(shown>0 && r.precision>0);
      if ((shown>=1)!==(r.precision>=1)) mismatch++;
      return Math.abs(shown/r.precision-1);
    });
    const changes = key => rows.filter((r,j)=>j && (r[key]>0)!==(rows[j-1][key]>0))
                                .map(r=>r.step).join(" ");
    console.log([n,k,rows[0].shell,Math.min(...units),Math.max(...units),changes("net"),
                 changes("rate"),Math.max(...errors),mismatch].join(","));
  }
}
