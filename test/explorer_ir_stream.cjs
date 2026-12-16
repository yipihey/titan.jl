// Verify packed profiles, time histories and both CSV exports.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const {chromium} = require("playwright");
const [url, data, work, ...traces] = process.argv.slice(2);
const audits = [];
const coherence = traces.at(-1)?.startsWith("--coherence=") ? csv(traces.pop().slice("--coherence=".length)) : null;
const lwSteps = traces.at(-1)?.startsWith("--lw-step=") ? csv(traces.pop().slice("--lw-step=".length)) : null;
const chemistry = traces.at(-1)?.startsWith("--chemistry=") ? csv(traces.pop().slice("--chemistry=".length)) : null;
const rates = traces.at(-1)?.startsWith("--rates=") ? csv(traces.pop().slice("--rates=".length)) : null;
while (traces.at(-1)?.startsWith("--energy="))
  audits.push(...JSON.parse(fs.readFileSync(traces.pop().slice("--energy=".length),"utf8")));
const centre = traces.at(-1)?.startsWith("--centre=") ? csv(traces.pop().slice("--centre=".length)) : null;
const boundary = traces.at(-1)?.startsWith("--boundary=") ? csv(traces.pop().slice("--boundary=".length)) : null;
function csv(file) {
  const [header,...rows] = fs.readFileSync(file,"utf8").trim().split(/\r?\n/);
  const names = header.replaceAll('"',"").split(",");
  return rows.map(row=>Object.fromEntries(row.split(",").map((v,i)=>[names[i],v])));
}
const expected = csv(data);
const signals = ["stream_emission","stream_out","stream_fraction","stream_storage"];

async function verify(browser,mobile) {
  const page = await browser.newPage({viewport:{width:mobile?375:1280,height:812},isMobile:mobile,hasTouch:mobile});
  const errors = [];
  page.on("pageerror",e=>errors.push(String(e)));
  await page.goto(url);
  await page.waitForFunction(()=>window.__ready);
  const live = await page.evaluate(()=>window.__ex.MAN.runs.find(r=>r.name===window.__ex.ST.run).stream_progress);
  if (live?.step) {
    const notice=page.locator("#streamProgress");
    assert(await notice.isVisible());
    const message=await notice.textContent();
    for (const value of [`step ${live.step}`,`${live.newton} Newton`,`${live.gmres} GMRES`,
                         `profiles through step ${expected.length}`]) assert(message.includes(value));
    if (live.stages) {
      const {midpoint:a,endpoint:b}=live.stages;
      assert.equal(a.gmres+b.gmres+live.outside_gmres,live.gmres);
      assert(a.newton+b.newton<=live.newton);
      assert(message.includes(`${a.newton} / ${b.newton} Newton`));
      assert(message.includes(`${a.gmres} / ${b.gmres} GMRES`));
      assert(message.includes(`${live.outside_gmres} GMRES outside`));
    }
    if (Number.isFinite(live.error_estimate)) assert(message.includes("Accepted time error / tolerance"));
    // Losing the provisional log must neither discard the selected
    // profile nor request another copy of immutable binary data.
    let binaries=0;
    page.on("request",r=>{ if (new URL(r.url()).pathname.endsWith("frames.f32")) binaries++; });
    const current=await page.evaluate(()=>window.__ex.ST.i);
    const pattern="**/data/runs.json*";
    await page.route(pattern,async route=>{
      const response=await route.fetch(), json=await response.json();
      for (const r of json.runs) r.stream_progress={unavailable:true};
      await route.fulfill({response,json});
    });
    await page.evaluate(()=>window.__ex.refresh());
    assert.match(await notice.textContent(),/log unavailable/);
    await page.unroute(pattern);
    await page.evaluate(()=>window.__ex.refresh());
    assert.match(await notice.textContent(),/Provisional checkpoint/);
    assert.equal(await page.evaluate(()=>window.__ex.ST.i),current);
    assert.equal(binaries,0);
  }
  const result = await page.evaluate(({expected,signals})=>{
    const {ST,RUNS,seek,PANELS} = window.__ex;
    const run=RUNS[ST.run],frames=run.frames;
    const names=Object.keys(run.desc).filter(k=>k.startsWith("stream_"));
    if(names.length!==6 || frames.length!==expected.length+1) throw Error("Wrong replay");
    if(frames[0].s.stream_fraction!=null && Number.isFinite(frames[0].s.stream_fraction))
      throw Error("Initial signal should be absent");
    for(const row of expected) {
      const a=frames[Number(row.step)];
      const raw=Number(row.raw);
      const values=[raw,Number(row.escaped),Number(row.escaped)/raw,Number(row.storage)/raw];
      if (a.s.time_s!==Number(row.time) || a.s.time_lo_s!==Number(row.time_lo) ||
          signals.some((k,i)=>a.s[k]!==values[i])) throw Error("History mismatch "+row.step);
    }
    const panels=PANELS.filter(p=>p.c.some(([k])=>names.includes(k)));
    if (panels.length!==4) throw Error("Missing panels");
    seek(19);
    const lw = "lw_flux_ratio" in run.desc;
    return {n:frames[19].n,names,lw,probe:frames[19].f.stream_ray.at(-1),source:run.source.provenance_id};
  },{expected,signals});
  assert.equal(result.n,100);
  assert.equal(await page.locator("#sec_mg .prof:not(.hid) h3").filter({hasText:"IR ·"}).count(),4);
  for(const k of signals) await page.selectOption("#ty",k,{timeout:3000});
  for(const k of result.names) await page.selectOption("#field",k,{timeout:3000});
  await page.evaluate(()=>window.__ex.seek(19));
  async function download(name) {
    const [d]=await Promise.all([page.waitForEvent("download"),page.click("#"+name+"CSV")]);
    return csv(await d.path());
  }
  const profiles=await download("profile");
  assert.equal(profiles.length,result.n);
  assert.equal(+profiles.at(-1).step,19);
  assert.equal(+profiles.at(-1).stream_ray,result.probe);
  const times=await download("track");
  assert.equal(times.length,expected.length+1);
  assert.equal(+times[19].stream_fraction,+expected[18].escaped / +expected[18].raw);
  assert(times[19].provenance_sha256.includes(result.source));
  if (boundary) {
    assert.equal(times.length,boundary.length+1);
    for (const key of ["imbalance","h2_escaped_erg","stream_lab_imbalance","stream_boundary_shift","step_imbalance_per_h2"]) {
      assert.equal(times[0][key],"");
      await page.selectOption("#ty",key,{timeout:3000});
    }
    for (const r of boundary) {
      const q=times[+r.step];
      const tr=r.tr_ray-r.tr_lab,bdf=r.bdf_ray-r.bdf_lab,raw=Number(r.imbalance);
      assert.equal(+q.stream_lab_imbalance,raw);
      assert.equal(+q.stream_boundary_shift,tr+bdf);
      assert.equal(+q.h2_escaped_erg,+r.escaped_erg);
      // Match the three-term compensated sum up to the rounding in JS.
      assert(Math.abs(+q.imbalance-(raw+tr+bdf))<=
        3*Number.EPSILON*(Math.abs(raw)+Math.abs(tr)+Math.abs(bdf)));
      if (+r.escaped_erg) assert.equal(+q.step_imbalance_per_h2,+q.imbalance/Math.abs(+r.escaped_erg));
      else assert.equal(q.step_imbalance_per_h2,"");
    }
    const track=new URL(url);
    track.searchParams.set("view","energy-h2");
    await page.goto(track.toString());
    await page.waitForFunction(()=>window.__ready);
    assert.equal(await page.inputValue("#ty"),"step_imbalance_per_h2");
    if (audits.length) {
      const data = new Map(audits.map(r=>[r.closure.step,r]));
      assert.equal(data.size,audits.length);
      const names = {tr_gas_erg:"tr_gas_erg",bdf_gas_erg:"bdf_gas_erg",held_gas_erg:"gas_erg",
        h2_refresh_erg:"refresh_erg",energy_remainder_erg:"remaining_erg",radiation_signed_erg:"continuum_erg"};
      for (const frame of times) {
        const audit = data.get(+frame.step);
        for (const [key,source] of Object.entries(names)) {
          if (audit) assert.equal(+frame[key],audit.closure[source]);
          else assert.equal(frame[key],"");
        }
      }
      await page.evaluate(()=>window.__ex.seek(0));
      assert(await page.locator("#energyShell").isDisabled());
      for (const {closure:c,power,step} of audits) {
        await page.evaluate(k=>window.__ex.seek(k),c.step);
        assert.equal(await page.textContent("#energyStep"),String(c.step));
        assert.equal((await page.locator("#energyTerms output").allTextContents()).length,5);
        if (!c.escaped_erg) continue;
        await page.click("#energyShell");
        const profile=await download("profile");
        const gamma=2-Math.sqrt(2), b=(1-gamma)**2/(gamma*(2-gamma));
        let peak=-1, zone, field;
        for (const [part,h] of [["bdf",step.dt*((1-gamma)/(2-gamma))],["tr",step.dt*gamma*(1+b)]]) {
          const name="gas_"+part+"_fraction";
          assert.equal(profile.length,power[part].length);
          for (const [j,shell] of profile.entries()) {
            const ratio=Math.fround(h*power[part][j]/Math.abs(c.escaped_erg));
            assert.notEqual(shell[name],"");
            assert.equal(+shell[name],ratio);
            if (Math.abs(ratio)>peak) { peak=Math.abs(ratio); zone=j+1; field=name; }
          }
        }
        assert.equal(await page.inputValue("#zone"),String(zone));
        assert.equal(await page.inputValue("#field"),field);
      }
      const target = audits[0].closure.step;
      track.searchParams.set("view","gas-residual");
      track.searchParams.set("step",target);
      await page.goto(track.toString());
      await page.waitForFunction(k=>window.__ready && window.__ex.ST.i===k,target);
      assert.match(await page.inputValue("#field"),/^gas_(tr|bdf)_fraction$/);
    }
  }
  if (coherence) {
    assert.equal(coherence.length,2*(times.length-1));
    for (const r of coherence) {
      const key=+r.stage===1 ? "ir_first_" : "ir_end_";
      const frame=times[+r.step];
      for (const [field,value] of [["gap",Math.abs(+r.signed_fraction)],["zone",+r.zone],["depth",+r.depth]]) {
        assert.equal(times[0][key+field],"");
        assert.notEqual(frame[key+field],"");
        assert.equal(+frame[key+field],value);
      }
    }
    for (const [view,key] of [["ir-gap","ir_end_gap"],["ir-first","ir_first_gap"],["lw-weight","lw_inner_weight"]]) {
      const track=new URL(url);
      track.searchParams.set("view",view);
      track.searchParams.set("step",expected.at(-1).step);
      await page.goto(track.toString());
      await page.waitForFunction(k=>window.__ready && window.__ex.ST.i===k,+expected.at(-1).step);
      assert.equal(await page.inputValue("#ty"),key);
    }
  }
  if (centre) {
    assert.equal(times[0].centre_dt_over_ff,"");
    assert.equal(times[0].centre_growth_ff,"");
    // Compare against native centre densities, independently of the
    // browser's conversion from decimal log number density. Test
    // changes in log units so a short step cannot magnify roundoff.
    for (const [i,row] of expected.entries()) {
      const frame=times[i+1], rho=+row.centre_rho;
      const ratio=+row.dt*Math.sqrt(32*6.67430e-8*rho/(3*Math.PI));
      assert(Math.abs(+frame.centre_dt_over_ff/ratio-1) < 32*Number.EPSILON);
      if (i) {
        const delta=Math.log(rho/expected[i-1].centre_rho);
        const scale=Math.max(1,Math.abs(Math.log(rho/1.6735575e-24)));
        assert.notEqual(frame.centre_growth_ff,"");
        assert(Math.abs(+frame.centre_growth_ff*ratio-delta) < 16*Number.EPSILON*scale);
      }
    }
    assert(result.lw);
    assert.equal(centre.length+1,times.length);
    assert.equal(times[0].lw_centre_mismatch,"");
    async function checkPeaks(rows,stem,ratio,zone,reference) {
      const peakKey=stem+"_peak_candidates", flag=stem+"_peak_possible";
      assert.equal(+times[0][peakKey],0);
      const selected=await page.evaluate(({steps,flag,ratio})=>{
        const {ST,RUNS}=window.__ex;
        return steps.map(k=>{
          const f=RUNS[ST.run].frames[k].f;
          const values=Array.from(f[ratio]);
          const peak=Math.max(...values.filter(Number.isFinite));
          return {zone:peak>0 ? values.indexOf(peak)+1 : 0,
                  candidates:Array.from(f[flag],(v,i)=>v===1 ? i+1 : 0).filter(Boolean)};
        });
      },{steps:rows.map(r=>+r.step),flag,ratio});
      let ambiguous=0;
      for (const [i,r] of rows.entries()) {
        const s=times[+r.step],p=selected[i];
        assert.equal(+s[zone],p.zone);
        assert.equal(+s[peakKey],p.candidates.length);
        if (!p.zone) {
          assert.equal(+r[reference],0);
          assert.equal(p.candidates.length,0);
          continue;
        }
        assert(p.candidates.includes(p.zone));
        assert(p.candidates.includes(+r[reference]),"Native maximum excluded at step "+r.step);
        if (p.candidates.length===1) assert.equal(p.zone,+r[reference]);
        else ambiguous++;
      }
      console.log(stem,"ambiguous peaks",ambiguous,"of",rows.length);
    }
    if (lwSteps) {
      assert(lwSteps.length);
      await checkPeaks(lwSteps,"lw","lw_fraction_per_step","lw_peak_shell","lw_peak_shell");
      for (const key of ["lw_peak_step","lw_peak_shell","centre_lw_fraction_per_step"])
        assert.equal(times[0][key],"");
      assert.equal(+times[0].lw_step_zones,0);
      // Two Float32 log densities (absolute values <32) and xH₂.
      const allowance=10**(2*2**-20)/(1-2**-24)-1;
      for (const row of lwSteps) {
        const sample=times[+row.step];
        for (const key of ["lw_peak_step","centre_lw_fraction_per_step"]) {
          if (row[key]==="") assert.equal(sample[key],"");
          else {
            assert.notEqual(sample[key],"");
            assert(Math.abs(sample[key]-row[key])<=allowance*row[key]);
          }
        }
        assert.equal(+sample.lw_step_zones,+row.lw_step_zones);
      }
      const k=+lwSteps.at(-1).step;
      const link=new URL(url);
      link.searchParams.set("view","lw-step");
      link.searchParams.set("step",String(k));
      await page.goto(link.toString());
      await page.waitForFunction(i=>window.__ready && window.__ex.ST.i===i,k,{timeout:10000});
      assert.equal(await page.inputValue("#ty"),"lw_peak_step");
      assert.match(await page.textContent("#chemNote"),/cannot bound solver error/);
      const exported=await download("profile");
      assert.equal(exported.filter(r=>+r.lw_peak_possible===1).length,+times[k].lw_peak_candidates);
      assert.equal(+exported[+times[k].lw_peak_shell-1].lw_fraction_per_step,+times[k].lw_peak_step);
      assert.equal(+exported[0].lw_fraction_per_step,+times[k].centre_lw_fraction_per_step);
      const cases=await page.evaluate(()=>[0,1].flatMap(step=>[[-3,0.5],[0,0.5],[3,0],[3,NaN]].map(
        ([rate,x])=>chemistryStep({step,dt_s:2},8,x,rate))));
      assert.deepEqual(cases,[NaN,NaN,NaN,NaN,3,0,NaN,NaN]);
    }
    if (chemistry) {
      assert(chemistry.length);
      await checkPeaks(chemistry,"chem","dt_over_chem","fastest_chem_zone","fastest_zone");
      assert.equal(times[0].max_dt_over_chem,"");
      assert.equal(times[0].fastest_chem_zone,"");
      assert.equal(+times[0].chem_zones,0);
      for (const row of chemistry) {
        const sample=times[+row.step];
        assert.equal(+sample.chem_zones,+row.defined_timescales);
        // Float32 log densities and elemental mass fractions in these
        // clouds have |log10| below 32. Half an ulp there is 2^-20.
        // Include both logarithms and the rounded molecular abundance.
        const allowance=10**(2*2**-20)/(1-2**-24)-1;
        assert(Math.abs(sample.max_dt_over_chem/row.max_dt_over_chem-1)<=allowance);
      }
      const k=+chemistry.at(-1).step;
      for (const [view,key] of [["chem-step","max_dt_over_chem"],["binding","centre_binding_over_lines"]]) {
        const track=new URL(url);
        track.searchParams.set("view",view);
        track.searchParams.set("step",String(k));
        await page.goto(track.toString());
        await page.waitForFunction(i=>window.__ready && window.__ex.ST.i===i,k,{timeout:10000});
        assert.equal(await page.inputValue("#ty"),key);
      }
      const atEnd=await download("profile");
      assert.equal(atEnd.filter(r=>+r.chem_peak_possible===1).length,+times[k].chem_peak_candidates);
      const candidates=await page.evaluate(()=>{
        const bounds={lo:[1,1,1],hi:[1.1,1.1,1.1]};
        return [[1,1.05,.2],[0,2,0],[0,0,NaN]].map(r=>Array.from(peakCandidates(r,bounds).flags));
      });
      assert.deepEqual(candidates,[[1,1,0],[0,1,0],[NaN,NaN,NaN]]);
      const zone=+times[k].fastest_chem_zone;
      assert.equal(+atEnd[zone-1].dt_over_chem,+times[k].max_dt_over_chem);
      const peaks=await page.evaluate(()=>[[NaN,0,NaN],[NaN,2,2],[NaN]].map(chemicalPeak));
      assert.deepEqual(peaks,[
        {max_dt_over_chem:0,fastest_chem_zone:NaN,chem_zones:1},
        {max_dt_over_chem:2,fastest_chem_zone:2,chem_zones:2},
        {max_dt_over_chem:NaN,fastest_chem_zone:NaN,chem_zones:0}
      ]);
    }
    if (rates) {
      assert.equal(rates.length+1,times.length);
      for (const row of rates) {
        const q=times[+row.step];
        for (const [key,expected] of [["lw_peak_share",row.max_lw_share],["lw_centre_share",row.central_lw_share]]) {
          if (!expected) assert.equal(q[key],"");
          else {
            assert.notEqual(q[key],"");
            // Six nonnegative terms summed in JS against Python math.fsum.
            assert(Math.abs(+q[key]-expected)<=8*Number.EPSILON*expected);
          }
        }
      }
      const chem = new URL(url);
      chem.searchParams.set("run",chem.searchParams.get("run") || "run1");
      chem.searchParams.set("view","lw-chemistry");
      chem.searchParams.set("step","20");
      await page.goto(chem.toString());
      await page.waitForFunction(()=>window.__ready && window.__ex.ST.i===20,null,{timeout:10000});
      assert.equal(await page.inputValue("#ty"),"lw_peak_share");
      assert.match(await page.textContent("#chemNote"),/reverse reactions/);
    }
    for (const row of centre) {
      const q=times[+row.step];
      if (coherence) {
        assert.notEqual(q.lw_inner_weight,"");
        assert.equal(+q.lw_inner_weight===1,row.flux_erg_s!=="");
      }
      if (row.flux_erg_s==="") {
        for (const key of ["lw_centre_power","lw_centre_required","lw_centre_mismatch"])
          assert.equal(q[key],"");
        assert.equal(row.target_erg_s,"");
        assert.equal(row.opposite,"");
        continue;
      }
      const a=Math.fround(+row.flux_erg_s), b=Math.fround(+row.target_erg_s);
      assert.equal(+q.lw_centre_power,a);
      assert.equal(+q.lw_centre_required,b);
      assert.equal(a*b<0,row.opposite==="True");
      const scale=Math.max(Math.abs(a),Math.abs(b));
      if (scale) {
        const ratio=+q.lw_centre_mismatch;
        assert.equal(ratio,(a-b)/scale);
        // Rounded inputs perturb the difference and the normalizing scale.
        const truth=+row.defect_erg_s/Math.max(Math.abs(+row.flux_erg_s),Math.abs(+row.target_erg_s));
        assert(Math.abs(ratio-truth)<=4*2**-24);
      } else assert.equal(q.lw_centre_mismatch,"");
    }
    const central = new URL(url);
    central.searchParams.set("run",central.searchParams.get("run") || "run1");
    central.searchParams.set("view","lw-centre");
    central.searchParams.set("step","93");
    await page.goto(central.toString());
    await page.waitForFunction(()=>window.__ready && window.__ex.ST.i===93,null,{timeout:10000});
    assert.equal(await page.inputValue("#ty"),"lw_centre_mismatch");
    assert.match(await page.textContent("#trv"),/opposite directions.*measured.*required/);
    assert.match(await page.textContent("#chemNote"),/Float32/);
    assert(await page.evaluate(()=>{
      const track=document.getElementById("track"), readout=document.getElementById("trv");
      const y=track.getBoundingClientRect().top;
      for (const k of [0,67,92,93,130]) {
        window.__ex.seek(k);
        if (track.getBoundingClientRect().top!==y || readout.scrollHeight>readout.clientHeight+1) return false;
      }
      return true;
    }));
    for (const [view,key] of [["collapse","centre_growth_ff"],["central-step","centre_dt_over_ff"]]) {
      central.searchParams.set("view",view);
      central.searchParams.set("step","73");
      await page.goto(central.toString());
      await page.waitForFunction(()=>window.__ready && window.__ex.ST.i===73,null,{timeout:10000});
      assert.equal(await page.inputValue("#ty"),key);
      assert.match(await page.textContent("#chemNote"),/central gas density/);
    }
  }
  if (result.lw) {
    assert.equal(await page.locator("#sec_mg h3").filter({hasText:"Lyman–Werner"}).count(),3);
    for (const k of ["lw_peak_gap","lw_peak_relative","lw_peak_ratio","lw_face_count"])
      await page.selectOption("#ty",k,{timeout:3000});
    await page.selectOption("#field","lw_flux_ratio",{timeout:3000});
    await page.evaluate(()=>window.__ex.seek(67));
    const faces=await download("profile");
    // Run 66 at step 67, outer face 66 of shell 65. Check the sign
    // as well as the magnitude, since the luminosity plot uses |L|.
    const face=faces[64];
    assert.equal(+face.step,67);
    assert(+face.lw_power>0 && +face.lw_required<0);
    assert.equal(+face.lw_flux_ratio,Math.fround(+times[67].lw_peak_ratio));
    assert(+face.lw_flux_ratio>355 && +face.lw_flux_ratio<356);
    assert.equal(+times[67].lw_face_count,99);
    assert(!Number.isFinite(parseFloat(faces[99].lw_flux_ratio)));
    const target = new URL(url);
    target.searchParams.set("run",target.searchParams.get("run") || "run1");
    target.searchParams.set("view","lw");
    target.searchParams.set("step","67");
    target.searchParams.set("zone","65");
    await page.goto(target.toString());
    await page.waitForFunction(()=>window.__ready && window.__ex.ST.i===67,null,{timeout:6000});
    assert.equal(await page.inputValue("#field"),"lw_flux_ratio");
    assert.equal(await page.inputValue("#zone"),"65");
  }
  if (work) {
    const steps = new URL(url);
    steps.searchParams.set("view","steps");
    await page.goto(steps.toString());
    await page.waitForFunction(()=>window.__ready && window.__ex.RUNS[window.__ex.ST.run].perf?.length);
    const history = await page.evaluate(()=>{
      const {RUNS,ST} = window.__ex;
      return RUNS[ST.run].perf.map(r=>[r.step,r.gmres_h2,r.gmres_outside_h2,
          r.h2_midpoint_newton,r.h2_endpoint_newton,r.newton_iters]);
    });
    const audit = new Map(csv(work).map(r=>[+r.step,r]));
    for (const newton of traces) {
      const totals = new Map();
      for (const row of csv(newton)) {
        const step = +row.step;
        assert(!audit.has(step));
        if (row.recorder) {
          if (row.stage==="midpoint") {
            assert(!totals.has(step));
            totals.set(step,{accepted_gmres:+row.gmres,discarded_gmres:+row.other_gmres,
                             midpoint:+row.newton,other:+row.other_newton});
          } else {
            assert.equal(row.stage,"endpoint");
            const t=totals.get(step);
            assert(t && t.endpoint===undefined);
            t.endpoint=+row.newton;
            t.accepted_gmres+=+row.gmres;
            assert.equal(t.discarded_gmres,+row.other_gmres);
            assert.equal(t.other,+row.other_newton);
          }
          continue;
        }
        assert(["0","1"].includes(row.retained));
        if (!totals.has(step)) totals.set(step,{accepted_gmres:0,discarded_gmres:0});
        const key = +row.retained ? "accepted_gmres" : "discarded_gmres";
        totals.get(step)[key] += +row.gmres;
      }
      for (const [step,counts] of totals) audit.set(step,counts);
    }
    assert.equal(history.length,expected.length);
    for (const [k,inside,outside,mid,end,attempt] of history) {
      const measured = audit.get(k);
      if (measured) {
        assert.equal(inside,+measured.accepted_gmres);
        assert.equal(outside,+measured.discarded_gmres);
        if (measured.midpoint!==undefined) {
          assert.equal(mid,measured.midpoint);
          assert.equal(end,measured.endpoint);
          assert.equal(attempt,mid+end+measured.other);
        }
        audit.delete(k);
      } else {
        assert(!Number.isFinite(inside) && !Number.isFinite(outside));
      }
    }
    assert.equal(audit.size,0);
    assert(await page.isVisible("#pf13") && await page.isVisible("#pf14"));
    // Exercise pinning and export over exactly one new continuation.
    // The replayed parent supplies the starting clock but costs no work
    // in this interval. Compare to raw logs, independent of the packer.
    for (const trace of traces) {
      const stages=csv(trace);
      if (path.basename(trace)!=="stages.csv" || !stages[0]?.recorder) continue;
      const leg=name=>csv(path.join(path.dirname(trace),name+".csv"));
      const accepted=leg("steps"), retries=leg("restart");
      const start=+accepted[0].step-1,end=+accepted.at(-1).step;
      assert.equal(stages.length,2*(end-start));
      assert.equal(retries.length,end-start);
      await page.evaluate(k=>window.__ex.seek(k),start);
      await page.click("#pin");
      await page.evaluate(k=>window.__ex.seek(k),end);
      const span=await download("interval");
      assert.equal(span.length,1);
      const total=(rows,key)=>rows.reduce((s,r)=>s+Number(r[key]),0);
      const want={from_step:start,to_step:end,accepted:end-start,
        gmres:total(accepted,"gmres"),accepted_newton:total(accepted,"niters"),
        accepted_h2_gas_solves:total(stages,"solves"),gmres_h2:total(stages,"gmres"),
        gmres_outside_h2:total(accepted,"gmres")-total(stages,"gmres"),
        rejected_newton:total(retries,"newton_rejections"),rejected_error:total(retries,"error_rejections")};
      for (const [key,value] of Object.entries(want)) {
        assert.equal(span[0][key],String(value),key);
      }
      const elapsed=total(accepted,"dt");
      assert(Math.abs(+span[0].duration_s-elapsed)<=accepted.length*Number.EPSILON*elapsed);
      if (boundary) {
        const chunk=times.slice(start+1,end+1);
        const absTotal=k=>chunk.reduce((s,x)=>s+Math.abs(+x[k]),0);
        const ratio=absTotal("imbalance")/absTotal("h2_escaped_erg");
        assert(Math.abs(+span[0].abs_imbalance_per_h2-ratio)<=
          2*chunk.length*Number.EPSILON*ratio);
      }
      await page.click("#pin");
    }
  }
  assert.deepEqual(errors,[]);
  console.log({mobile,frames:times.length,fields:result.names.length,surface:result.probe});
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
