import assert from "node:assert/strict";
import {readFileSync} from "node:fs";
const html=readFileSync(new URL("../vortex/ui/index.html",import.meta.url),"utf8");
const nodes=Object.fromEntries([...html.matchAll(/\bid="([^"]+)"/g)].map(([,id])=>[id,{
 value:"",checked:false,get valueAsNumber(){return this.value===""?NaN:Number(this.value);},
 classList:{toggle(){}}
}]));
globalThis.document={getElementById:id=>nodes[id]};
const {loadControls,readControls,refresh,trimSettings}=await import("../vortex/ui/controls.js");
const caseData=JSON.parse(readFileSync(new URL("../examples/coaxial.json",import.meta.url)));
for(const key of ["rpm","axial_m_s","collective_deg","blade_count","speed_of_sound_m_s"]) nodes[key].value=caseData[key];
nodes.radius.value=caseData.radius_m*1000;
loadControls(caseData);
assert.equal(nodes.speedMode.value,"linked");
assert.equal(nodes.matchPitch.checked,true);
assert.equal(readControls().secondary.rpm,undefined);
assert.ok(nodes.pairInfo.textContent.includes("83.3 Hz"));
nodes.speedMode.value="ratio";nodes.speedMode.onchange();nodes.rpm2.value="1.2";
nodes.spin1.value="-1";
nodes.matchPitch.checked=false;nodes.pitch2.value="7";
nodes.sections2.value="0.25,90,4\n1,60,0";nodes.blades2.value="3";
refresh();
const c=readControls();
assert.equal(c.secondary.rotation,1);
assert.equal(c.secondary.rpm_ratio,1.2);
assert.equal(c.secondary.collective_deg,7);
assert.equal(c.secondary.blade_count,3);
assert.equal(c.secondary.sections[1][1],.06);
loadControls({...caseData,...c});
assert.deepEqual(readControls(),c);
nodes.sections2.value="bad";
assert.throws(()=>readControls(),/Lower station/);
nodes.dual.checked=false; refresh();assert.equal(readControls().secondary,null);
nodes.trimMetric.value="torque_Nm";nodes.trimMetric.onchange();
assert.equal(trimSettings().target,0);
assert.equal(trimSettings().tolerance,.1);
console.log("Rotor controls passed");
