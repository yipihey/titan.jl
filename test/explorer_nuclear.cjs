// Exercise the actual history and nuclear plot functions with a recording canvas.
const assert = require("node:assert/strict");
const fs = require("node:fs"), vm = require("node:vm");
const html = fs.readFileSync(require("node:path").join(__dirname,"../explorer/index.html"),"utf8");
const pick = (start,end) => {
  const i=html.indexOf(start), j=html.indexOf(end,i);
  assert(i>=0 && j>i);
  return html.slice(i,j+end.length);
};
const values = [10,100,-1,-100,0,-1000,null,10000];
const R = {scalars:["L_heavy","L_nuc"], frames:values.map((v,i)=>({s:{step:i,L_heavy:v,L_nuc:v}}))};
const nodes = {sec_nuc:{classList:{toggle(){}}},fuelControls:{querySelectorAll:()=>[]},nuckey:{},nuc:{},tx:{value:"step"}};
const lines=[], markers=[];
let point;
const g = {save(){},restore(){},clip(){},beginPath(){},rect(){},arc(x,y){point=[x,y]},
  stroke(){markers.push(["open",...point])},fill(){markers.push(["filled",...point])}};
const context = {
  RUNS:[R],ST:{run:0,i:0},$:k=>nodes[k],tok:k=>k,trackX:f=>f.s.step,
  finite:Number.isFinite,setup:()=>({g,w:350,h:200}),photoBreaks(){},frameLine(){},
  xOpts:()=>({}),axes:()=>({m:{l:0,r:0,t:0,b:0},X:x=>x,Y:y=>y}),
  line:(g,xs,y,X,Y,c,dash)=>lines.push([dash,Array.from(y)]),
  historyMap:(cv,map)=>cv._map=map,fmt:String,xdesc:q=>String(q.step),note:(g,msg)=>nodes.note=msg
};
const source = [pick("const NUC = [","\n];"),pick("function mm(a)"," }\n"),
                pick("function scalarChart(","\n}"),pick("function drawNuc()","\n}")].join("\n");
vm.runInNewContext(source,context);
context.drawNuc();
assert.match(nodes.nuckey.innerHTML,/⁴He breakup/);
assert.deepEqual(lines[0][1],[1,2,NaN,NaN,NaN,NaN,NaN,4]);
assert.deepEqual(lines[1],[2,[NaN,NaN,0,2,NaN,3,NaN,NaN]]);
assert.deepEqual(markers.slice(0,2),[["filled",7,4],["open",5,3]]);
assert.match(nodes.nuc._map.label(R.frames[5].s),/-1000/);
R.frames=R.frames.slice(2,4);
context.drawNuc();
assert(nodes.nuc._map);
R.frames=[{s:{step:0,L_heavy:0,L_nuc:null}}];
context.drawNuc();
assert.equal(nodes.nuc._map,null);
assert.match(nodes.note,/No nonzero/);
