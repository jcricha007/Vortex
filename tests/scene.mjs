// Exercise the real JavaScript scene controller with a minimal recording canvas.
// Pipe a Vortex result on stdin to exercise a full solver run.
import assert from "node:assert/strict";
import {readFileSync} from "node:fs";
import {lineLoads,locate,sample,viewer} from "../vortex/ui/scene.js";

const result=JSON.parse(readFileSync(0,"utf8"));
const f=result.field;
f.speed_m_s=f.axial_m_s.map((row,i)=>row.map((v,j)=>Math.hypot(v,f.radial_m_s[i][j],f.swirl_m_s[i][j])));
assert.equal(sample(f,"swirl_m_s",0,0,0),0);
assert.equal(sample(f,"axial_m_s",1000,0,0),null);
assert.deepEqual(locate([1,2,0,4,8,0],5,3),[.25,.5]);
assert.equal(locate([1,2,0,0,0,1],1,2),null);
assert.ok(Math.abs(sample(f,"axial_m_s",0,f.r_m[1],f.z_m[2])-f.axial_m_s[1][2])<1e-9);
const counters={};
const ctx=new Proxy({},{
  get:(_,key)=>(...args)=>{
    counters[key]=(counters[key]||0)+1;
    for(const x of args) if(typeof x==="number") assert.ok(Number.isFinite(x),key);
  }
});
function node(){
  return {value:"0",hidden:false,getContext:()=>ctx,getBoundingClientRect:()=>({width:900,height:600}),
          setPointerCapture:()=>{}};
}
const html=readFileSync(new URL("../vortex/ui/index.html",import.meta.url),"utf8");
const ids=Object.fromEntries([...html.matchAll(/\bid="([^"]+)"/g)].map(match=>[match[1],node()]));
globalThis.window={devicePixelRatio:1};
globalThis.document={getElementById:id=>ids[id],createElement:node};
let frame=null;
globalThis.requestAnimationFrame=callback=>{frame=callback;};
const scene=viewer();
scene.render(null);
ids.vectors.checked=true;
ids.trails.checked=true;
for(const key of ["speed_m_s","radial_m_s","axial_m_s","swirl_m_s","pressure_Pa"]){
  ids.quantity.value=key;
  scene.render(result);
  for(const axis of ["0","1","2"]){
    ids.plane.value=axis;
    ids.plane.onchange();
    ids.offset.value="0.5";
    ids.offset.oninput();
    ids.scene.onpointerdown({clientX:45,clientY:20,pointerId:0});
    ids.scene.onpointermove({clientX:92,clientY:55});
    ids.scene.onpointerup();
    ids.scene.onwheel({preventDefault(){},deltaY:-30});
  }
}
assert.ok(counters.drawImage>50 && counters.fill>40 && counters.stroke>100);
if(result.blade_loads){
  assert.equal(ids.forceOption.hidden,false);
  const loads=lineLoads(result.blade_loads.stages);
  for(const [i,stage] of result.stages.entries()){
    for(const [k,v] of loads[i].entries()){
      const r=stage.rings,scale=r.dr_m[k]*stage.blade_count;
      assert.ok(Math.abs(v.z*scale+r.dT_N[k])<1e-8);
      assert.ok(Math.abs(v.t*scale*v.r*result.case.radius_m+r.dQ_Nm[k])<1e-8);
    }
  }
  ids.forces.checked=true;ids.forces.onchange();
}
if(result.wake){
  assert.equal(ids.playback.hidden,false);
  ids.frame.value=0;
  ids.frame.oninput();
  ids.play.onclick();
  frame(100); frame(200);
  assert.equal(Number(ids.frame.value),2);
  assert.equal(ids.clock.textContent,(2000*result.wake.dt_s).toFixed(2)+" ms");
  ids.three.hidden=true;scene.render(result);
  assert.equal(ids.play.textContent,"Play");
  ids.three.hidden=false;
}
scene.render({...result,wake:null});
assert.equal(ids.playback.hidden,true);
ids.topView.onclick();
ids.scene.onpointermove({offsetX:450,offsetY:289});
assert.match(ids.probe3d.textContent,/XYZ/);
ids.sideView.onclick();
ids.isoView.onclick();
const ring=x=>[[x,-.1,0],[x,0,-.02],[x,.1,0],[x,0,.02]];
scene.render({case:result.case,preview:[[ring(.2),ring(1)]],
              report:{stages:[{stage:1,blade_count:2,phase_deg:0,origin_z_m:0}]}});
assert.equal(ids.fieldTools.hidden,true);
assert.equal(ids.wireOption.hidden,false);
assert.equal(ids.forceOption.hidden,true);
ids.wire.checked=true;
ids.wire.onchange();
scene.render(result);
assert.equal(ids.fieldTools.hidden,false);
ids.home3d.onclick();
console.log("Scene controls passed",counters.drawImage,"renders");
