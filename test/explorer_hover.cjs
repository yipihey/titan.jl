// node test/explorer_hover.cjs EXPLORER_URL
// Use a populated run. Probe every shared readout, including distant rows
// that might move the hovered canvas out from under a stationary pointer.
const assert = require("node:assert/strict");
const {chromium} = require("playwright");

async function check(browser, url, width, touch) {
  const page = await browser.newPage({viewport:{width,height:812},isMobile:touch,hasTouch:touch});
  const errors = [];
  page.on("pageerror",e=>errors.push(String(e)));
  await page.goto(url);
  await page.waitForFunction(()=>window.__ready && document.querySelector("#pc0")._profile);
  const fields = await page.evaluate(()=>Object.fromEntries(window.__ex.RUNS[window.__ex.ST.run].meta.fields));
  if (fields.u === "u [km/s]" && fields.mom_pressure?.includes("at zone outer face")) {
    await page.selectOption("#field","u");
    const description = await page.textContent("#definition");
    assert.match(description,/Mean of inner and outer face velocities .*positive outward/);
    assert.match(description,/Momentum terms use the outer face/);
    assert.equal(await page.locator(".prof .ydesc").filter({hasText:description}).count(),1);
  }
  await page.evaluate(()=>document.fonts.ready);
  for (const axis of ["logr","zone","logm"]) {
    await page.selectOption("#xax",axis);
    const stats = await page.evaluate(touch=>{
      const charts = [...document.querySelectorAll(".card canvas")].filter(c=>c.offsetWidth);
      const profile = charts.filter(c=>c._profile).at(-1);
      const rects = ()=>charts.flatMap(c=>{
        const b = c.getBoundingClientRect();
        return [b.x+scrollX,b.y+scrollY,b.width,b.height];
      });
      const start = rects(), readings = new Set(), overflow = new Set();
      let shift = 0, guideError = 0;
      function sample() {
        rects().forEach((x,i)=>shift = Math.max(shift,Math.abs(x-start[i])));
        for (const v of document.querySelectorAll(".hd .val")) {
          if (v.clientHeight && (v.scrollHeight>v.clientHeight+1 || v.scrollWidth>v.clientWidth+1))
            overflow.add(v.id);
        }
      }
      const targets = touch ? [profile] : [profile,...charts.filter(c=>!c.closest(".prof"))];
      for (const c of targets) {
        const b = c.getBoundingClientRect();
        for (const f of [.31,.62,.91]) {
          const pos = {clientX:b.left+f*b.width,clientY:b.top+1,pointerType:touch?"touch":"mouse"};
          c.dispatchEvent(new PointerEvent(touch?"click":"pointermove",pos));
          if (c===profile) {
            readings.add(document.querySelector("#profileValue0").textContent);
            if (!touch) {
              const guide = c.parentElement.querySelector(".guide");
              const x = guide?.getBoundingClientRect().x;
              guideError = Math.max(guideError,Math.abs(x-pos.clientX));
            }
          }
          sample();
        }
        c.dispatchEvent(new PointerEvent("pointerleave"));
        sample();
      }
      return {count:charts.length,shift,guideError,readings:[...readings],overflow:[...overflow]};
    },touch);
    console.log(width,axis,stats.count,"charts, maximum shift",stats.shift,"px");
    assert(stats.readings.length>1 && stats.readings.every(Boolean));
    assert.equal(stats.shift,0);
    assert(stats.guideError <= 1,"Guide should be within one CSS pixel of the pointer");
    assert.deepEqual(stats.overflow,[]);
  }
  // Hovering a history used to repaint both photosphere charts and
  // rebuild every series on each event. Count clears across all canvases.
  await page.selectOption("#tx","step");
  const history = await page.evaluate(()=>{
    const {RUNS, ST} = window.__ex, frames = RUNS[ST.run].frames;
    const track = document.getElementById("track");
    const canvas = CanvasRenderingContext2D.prototype, clear = canvas.clearRect;
    const repaints = [], badGuides = [];
    canvas.clearRect = function(...args) {
      repaints.push(this.canvas.id);
      return clear.apply(this,args);
    };
    // Mouse clicks can round to whole CSS pixels on high-density plots.
    const box = track.getBoundingClientRect();
    const pos = {clientX:Math.round(box.left + box.width/3),pointerType:"mouse"};
    const distance = frames.map(f=>Math.abs(track._map.A.X(f.s.step) - (pos.clientX-box.left)));
    const index = distance.indexOf(Math.min(...distance));
    let inspected;
    try {
      for (const c of document.querySelectorAll("#track,#phr,#phl,#nuc")) {
        if (!c.offsetWidth) continue;
        const before = c._readout.textContent;
        c.dispatchEvent(new PointerEvent("pointermove",pos));
        if (c===track) inspected = c._readout.textContent;
        if (c._map && c._guide.hidden) badGuides.push(c.id);
        c.dispatchEvent(new PointerEvent("pointerleave"));
        if (!c._guide.hidden || before!==c._readout.textContent) badGuides.push(c.id);
      }
    } finally { canvas.clearRect = clear }
    track.dispatchEvent(new MouseEvent("click",pos));
    return {repaints,badGuides,inspected,selected:track._readout.textContent,
            step:frames[ST.i].s.step,expected:frames[index].s.step};
  });
  assert.deepEqual(history.repaints,[]);
  assert.deepEqual(history.badGuides,[]);
  assert.equal(history.step,history.expected);
  assert(history.inspected.startsWith("step "+history.step+" "));
  assert.equal(history.inspected,history.selected);
  // Verify the real controller history when a live run has switched
  // integrators. Check every canvas, since a header can move later rows.
  const recovery = await page.evaluate(()=>{
    const {RUNS,ST} = window.__ex;
    const rows = RUNS[ST.run].perf;
    const y = ()=>[...document.querySelectorAll(".card canvas")].map(c=>c.getBoundingClientRect().top);
    const start = y(), values=[];
    for (const mode of ["be_fallback","be"]) {
      const step = rows.find(r=>r.mode===mode);
      if (!step) continue;
      perfCursor(step);
      const v = document.getElementById("pv7");
      values.push({mode,text:v.textContent,overflow:v.scrollHeight>v.clientHeight+1,
        shift:Math.max(...y().map((t,i)=>Math.abs(t-start[i])))});
    }
    perfCursor(null);
    return values;
  });
  for (const v of recovery) {
    assert.match(v.text,v.mode==="be" ? /BE · controller value/ : /BE fallback · no estimate/);
    assert(!v.overflow);
    assert.equal(v.shift,0);
  }
  if (!touch) {
    // A real mouse just inside the top edge used to leave the canvas as
    // the first readout appeared, erasing it until the next movement.
    const chart = page.locator("#pc3");
    await chart.evaluate(c=>c.scrollIntoView({block:"center"}));
    const box = await chart.boundingBox();
    await page.mouse.move(box.x + box.width/2,box.y + 2);
    await page.evaluate(()=>new Promise(resolve=>requestAnimationFrame(()=>requestAnimationFrame(()=>resolve()))));
    assert(await chart.evaluate(c=>c.matches(":hover")));
    assert(await page.textContent("#profileValue3"));
    await page.mouse.move(1,1);
    assert.equal(await page.textContent("#profileValue3"),"");
  }
  assert.deepEqual(errors,[]);
  await page.close();
}

(async()=>{
  const browser = await chromium.launch({channel:"chrome",args:["--disable-gpu","--renderer-process-limit=1"]});
  try {
    for (const width of [1300,1064,760,375]) await check(browser,process.argv[2],width,width===375);
  } finally {await browser.close();}
})().catch(err=>{console.error(err);process.exitCode=1;});
