// Exercise the same formulas that run on replay and on live frames.
const assert=require("node:assert/strict");
const fs=require("node:fs"),vm=require("node:vm"),path=require("node:path");
const html=fs.readFileSync(process.argv[2] || path.join(__dirname,"../explorer/index.html"),"utf8");
const ctx={finite:Number.isFinite,G_CGS:6.67430e-8,R_SUN_CM:6.957e10};
for(const name of ["mapZones","positiveRatio","gasSoundSpeed","gradedDensity","freefallDeficit",
                   "faceSpeeds","shellTransport","shellWork","centralWork"]){
  const a=html.indexOf("function "+name+"("),b=html.indexOf("\n}",a);
  assert(a>=0 && b>a,name);
  vm.runInNewContext(html.slice(a,b+2),ctx);
}
const r=[1,2,3,4,8,12], rho=[2,3,5,8,10,14];
for(const speed of [1,-1]){
  const linear=r.map((x,i)=>1+(x+(r[i-1]||0))/2);
  assert.equal(ctx.gradedDensity(r,linear,3,speed),5);
}
assert.equal(ctx.gradedDensity(r,rho,0,1),2);
assert.equal(ctx.gradedDensity(r,rho,4,-1),14);
assert.equal(ctx.gradedDensity(r,[2,1,3,5,6,7],0,-1),1);
const f={logr_o:r.map(Math.log10),logrho:rho.map(Math.log10),u:r.map(()=>-1),
         u_outer_est:[-2,-1,1,-1,-1,-1],u_outer_width:[0,1,0,0,0,0],cv_mach:r.map(()=>1)};
for (const core of [{rho:0},{rho:2,r:10*ctx.R_SUN_CM}]){
  const w=ctx.shellWork(f,core,true);
  const ratio=ctx.centralWork(f,core).centre_gravity_release;
  assert(Math.abs(100*(1-ratio)-w.gravity_deficit_est[0])<1e-12);
  for(const i of [1,2,5]) assert(Number.isNaN(w.gravity_deficit_est[i]));
  assert(Number.isFinite(w.gravity_deficit_est[3]));
  assert.equal(Number.isNaN(w.gravity_deficit_est[4]),core.rho>0);
  for(let i=1;i<r.length;i++) assert.equal(w.inflow_outer_est[i-1],w.inflow_inner_est[i]);
  for(const i of [0,4,5]) assert(Number.isNaN(w.freefall_deficit[i]));
}
const h=.06459370915909526;
for(const n of [1,2,4]){
  const mesh=[-2,-1,0,4,8].map(i=>Math.exp(h*i/n));
  const expected=[null,23.2204223341,11.8755678907,null,5.9984691889][n];
  assert(Math.abs(ctx.freefallDeficit(mesh)[2]-expected)<1e-8);
}
for(const sign of [-1,1]){
  const v=r.map(()=>sign);
  const w=ctx.shellWork({...f,u:v,u_outer_est:v,u_outer_width:r.map(()=>0)},{rho:0});
  for(let i=1;i<4;i++){
    if(sign>0) assert(Number.isNaN(w.mechanical_drain_est[i]));
    else assert.equal(w.mechanical_drain_est[i],-(w.gravity_work_est[i]+w.kinetic_adv_est[i])/w.compression_est[i]);
  }
}
// The squared slope ratio is sign symmetric. For alternating slopes the
// reconstruction falls back to the donor, leaving a half jump squared.
for(const sign of [-1,1]){
  const speed=[1,2,1,2,1,2].map(v=>v*sign);
  const field={...f,u:speed,u_outer_est:speed,u_outer_width:r.map(()=>0),logrho:r.map(()=>0)};
  const work=ctx.shellWork(field,{rho:0},true);
  const i=2;
  const lo=4*Math.PI*(r[i-1]*ctx.R_SUN_CM)**2*speed[i-1]*1e5;
  const hi=4*Math.PI*(r[i]*ctx.R_SUN_CM)**2*speed[i]*1e5;
  const expected=(Math.abs(lo+hi)/4+(lo-hi)/8)*1e10/3.828e33;
  assert(Math.abs(work.limited_kinetic_est[i]/expected-1)<1e-12);
  assert(Number.isNaN(work.limited_kinetic_est.at(-1)));
  if(sign<0) assert.equal(work.limited_drain_est[i],
    -(work.gravity_work_est[i]+work.limited_kinetic_est[i])/work.compression_est[i]);
}
// In a uniform homologous flow the fractional growth does not depend on aperture.
for(const sign of [-1,1]){
  const speeds=r.map(x=>sign*x);
  const w=ctx.shellWork({...f,u:speeds,u_outer_est:speeds,u_outer_width:r.map(()=>0),
                         logrho:r.map(()=>0)},{rho:0},true);
  for(const g of w.enclosed_growth_est.slice(0,-1))
    assert(Math.abs(g*ctx.R_SUN_CM/(-3e5*sign)-1)<1e-12);
  assert(Number.isNaN(w.enclosed_growth_est.at(-1)));
}
// Optional real-export comparison to core_inflow.py using the 209-zone parent.
if(process.argv[3]){
  const root=process.argv[3];
  const meta=JSON.parse(fs.readFileSync(path.join(root,"frames.json"),"utf8"));
  const fd=fs.openSync(path.join(root,"frames.f32"),"r");
  const refs=require("./explorer_numeric_csv.cjs").read(process.argv[4]);
  let count=0, worst=0;
  for(const step of [601,602,636,637]){
    const frame=meta.frames.find(x=>x.s[meta.scalars.indexOf("step")]===step);
    const f={};
    for(const name of ["u","logrho","logr_o","cv_mach"]){
      const i=meta.fields.findIndex(([key])=>key===name);
      assert(i>=0,name);
      const data=new Float32Array(frame.n);
      assert.equal(fs.readSync(fd,data,0,data.byteLength,frame.off+i*data.byteLength),data.byteLength);
      f[name]=data;
    }
    Object.assign(f,ctx.faceSpeeds(f.u));
    const w=ctx.shellWork(f,{rho:0},true);
    for(const ref of refs.filter(x=>x.step===step)){
      for(const side of ["inner","outer"]){
        const i=f.logr_o.findIndex(x=>Math.abs(x-Math.log10(ref[side+"_Rsun"]))<1e-6);
        assert(i>=0);
        worst=Math.max(worst,Math.abs(w.enclosed_growth_est[i]/ref[side+"_growth_s_inv"]-1));
        count++;
      }
    }
  }
  fs.closeSync(fd);
  console.log({count,worst});
  assert.equal(count,72);
  assert(worst<1e-4);
}
