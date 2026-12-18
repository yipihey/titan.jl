// Check both branches and compare the browser's CSVs with native solver output.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const {execFileSync} = require("node:child_process");
const path = require("node:path");
const {chromium} = require("playwright");
const [url, dir, prefix, competition, support] = process.argv.slice(2);

function csv(file) {
  const packed = fs.existsSync(file+".xz");
  assert(!(packed && fs.existsSync(file)), "Ambiguous verification records for "+file);
  const text = packed
    ? execFileSync("xz", ["-dc","--",file+".xz"], {encoding:"utf8",maxBuffer:Infinity})
    : fs.readFileSync(file,"utf8");
  const [header,...rows] = text.replaceAll('"',"").trim().split(/\r?\n/);
  const names = header.split(",");
  return rows.map(row=>Object.fromEntries(row.split(",").map((v,i)=>[names[i],v])));
}
const checked = name=>csv(path.join(dir,"checked",name+".csv"));
const states = checked("states"), stages = checked("intervals"), thermal = checked("shielding");
const earlier = prefix ? csv(path.join(prefix,"checked/errors.csv")) : [];
const errors = new Map([...earlier,...checked("errors")].filter(r=>+r.accepted).map(r=>[+r.step,r]));
const native = csv(path.join(dir,"native/shells.csv"));
const response = path.join(dir,"response.csv");
const trials = fs.existsSync(response) ? csv(response) : [];
const heat = trials.length ? csv(path.join(dir,"native/exchange.csv")) : [];
const chemistry = trials.length ? checked("lw") : [];
const extra = trials.length ? ["mix_h2_score","lw_held_heat","lw_held_chem","lw_held_impulse","lw_perturb_heat"] : [];
const pairs = competition ? csv(path.join(competition,"pairs.csv")) : [];
const faces = support ? csv(path.join(support,"faces.csv")) : [];
const summary = competition ? csv(path.join(competition,"summary.csv")) : [];
const pairTracks = competition ? ["above_column","central_loss_ratio","central_implicit"] : [];
extra.push(...pairTracks.map(k=>"lw_"+k));

async function verify(browser,mobile) {
  const page = await browser.newPage({viewport:{width:mobile?375:1280,height:812},isMobile:mobile,hasTouch:mobile});
  const failures = [];
  page.on("pageerror",err=>failures.push(String(err)));
  await page.goto(url);
  await page.waitForFunction(()=>window.__ready);
  const source = await page.evaluate(()=>{
    const {ST,MAN,RUNS}=window.__ex;
    if (ST.run!=="run67" || MAN.runs.map(r=>r.name).join()!=="run66,run67") throw Error("Unexpected runs");
    return RUNS[ST.run].source.provenance_id;
  });
  assert.match(source,/^[a-f0-9]{64}$/);
  for (const label of ["LW forward rate","H₂ self-shielding","luminosity in the energy equation"])
    assert.equal(await page.locator(".prof:not(.hid) h3").filter({hasText:label}).count(),1);
  for (const k of ["lw_direct","lw_shield","lw_unshielded","stream_transport"])
    await page.selectOption("#field",k,{timeout:3000});
  if (competition) {
    for (const k of ["lw_column","h2_neutral_s"])
      await page.selectOption("#field",k,{timeout:3000});
    for (const title of ["Outward H₂ column","Neutral H₂ relaxation time"])
      assert.equal(await page.locator(".prof:not(.hid) h3").filter({hasText:title}).count(),1);
  }
  for (const k of ["mix_lw_score","mix_ir_score","mix_density_score","lw_central_thermal","lw_direct_max","ir_mismatch","ir_pair_depth",...extra])
    await page.selectOption("#ty",k,{timeout:3000});
  async function download(name) {
    const [d]=await Promise.all([page.waitForEvent("download"),page.click("#"+name+"CSV")]);
    return csv(await d.path());
  }
  const history=await download("track");
  assert.equal(history.length,states.length);
  history.forEach((r,j)=>{
    const n=+states[j].step, e=errors.get(n);
    assert.equal(r.provenance_sha256,source);
    assert.equal(+r.step,n);
    assert.equal(+r.time_s,+states[j].time);
    assert.equal(+r.time_lo_s,+states[j].low);
    assert.equal(+r.lw_central_thermal,+thermal[j].over_planck);
    for (const key of pairTracks) {
      assert.equal(+summary[j].step,n);
      assert.notEqual(r["lw_"+key],"");
      assert.equal(+r["lw_"+key],+summary[j][key]);
    }
    if (trials.length) {
      assert.equal(+r.lw_held_heat,+heat[j].thermal);
      assert.equal(+r.lw_held_impulse,+heat[j].momentum);
      assert.equal(+r.lw_held_chem,+chemistry[j].held);
      const pair=trials.filter(x=>+x.step===n && x.change!=="previous");
      if (pair.length) assert.equal(+r.lw_perturb_heat,Math.max(...pair.map(x=>+x.thermal)));
      else assert.equal(r.lw_perturb_heat,"");
      if (e?.family==="x" && e.component==="2") assert.equal(+r.mix_h2_score,+e.peak);
      else assert.equal(r.mix_h2_score,"");
    }
    assert.equal(+r.ir_mismatch,+stages[2*j+1].accumulated);
    assert.equal(+r.ir_pair_depth,Math.max(+stages[2*j].depth,+stages[2*j+1].depth));
    assert.equal(+r.lw_direct_max,Math.max(...native.slice(j*100,(j+1)*100).map(s=>+s.direct)));
    for (const [name,key] of [["mix_lw_score","LW"],["mix_ir_score","IR"],["mix_density_score","peak"]]) {
      if (!e || (key==="peak" && e.family!=="rho")) assert.equal(r[name],"");
      else assert.equal(+r[name],+e[key]);
    }
  });
  if (support) {
    for (const k of ["mom_mass_term","mom_du_dt"])
      await page.selectOption("#field",k,{timeout:3000});
    assert.equal(await page.locator(".prof:not(.hid) h3").filter({hasText:"Velocity rate at fixed radius"}).count(),1);
  }
  for(const j of [0,states.length-1]) {
    await page.evaluate(i=>window.__ex.seek(i),j);
    const shells=await download("profile");
    assert.equal(shells.length,100);
    shells.forEach((r,i)=>{
      const ref=native[j*100+i];
      if (support) {
        if (i===99) {
          assert.equal(r.mom_mass_term,"");
          assert.equal(r.mom_du_dt,"");
        } else {
          const face=faces[j*99+i];
          assert.equal(+face.step,+r.step);
          assert.equal(+face.face,i+1);
          assert.equal(+r.mom_mass_term,Math.fround(+face.mass_term));
          assert.equal(+r.mom_du_dt,Math.fround(+face.du_dt));
          assert.equal(+r.mom_net,Math.fround(+face.momentum_per_mass));
        }
      }
      if (competition) {
        const pair=pairs[j*100+i];
        assert.equal(+pair.k,i+1);
        assert.equal(+pair.step,+r.step);
        assert.equal(+r.lw_column,Math.fround(+pair.column));
        assert.equal(+r.h2_neutral_s,Math.fround(+pair.neutral_s));
      }
      assert.equal(+r.step,+ref.step);
      assert.equal(r.provenance_sha256,source);
      for(const [key,k] of [["lw_shield","shield"],["lw_unshielded","unshielded"],
                             ["lw_direct","direct"],["lw_fraction_per_step","net"]])
        assert.equal(+r[key],Math.fround(Math.abs(+ref[k])));
    });
  }
  await page.evaluate(async total=>{
    const {RUNS,ST,selectRun}=window.__ex;
    for (const [name,count] of [["run66",231],["run67",total]]) {
      document.getElementById("run").value=name;
      await selectRun();
      const r=RUNS[ST.run];
      if (r.frames.length!==count || ("lw_shield" in r.desc)!==(name==="run67"))
        throw Error("Wrong branch on switching");
    }
  },states.length);
  assert.deepEqual(failures,[]);
  console.log({mobile,frames:history.length,scores:errors.size});
  await page.close();
}

(async()=>{
  const browser=await chromium.launch({headless:true,args:["--disable-gpu","--renderer-process-limit=1","--js-flags=--single-threaded"]});
  try {
    for (const mobile of [true,false]) await verify(browser,mobile);
  } finally {
    await browser.close();
  }
})().catch(error=>{console.error(error);process.exitCode=1;});
