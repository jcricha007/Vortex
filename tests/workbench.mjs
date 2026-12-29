// Whole workbench, real HTTP responses, in-memory DOM and recording canvas.
import assert from "node:assert/strict";
import {readFileSync} from "node:fs";
import {setTimeout as sleep} from "node:timers/promises";
const origin=new URL(process.argv[2]);
assert.equal(origin.hostname,"127.0.0.1");
const request=globalThis.fetch;
const calls=[];
globalThis.fetch=async(path,options)=>{
  const address=new URL(path,origin);
  assert.equal(address.origin,origin.origin);
  const response=await request(address,options);
  assert.equal(response.status,200);
  calls.push(path);
  // Exercise the full application flow using the smaller regression grid.
  if(path==="/hover.json"||path==="/coaxial.json"){
    const c=await response.json();
    c.cells_per_radius=8;
    return Response.json(c);
  }
  return response;
};
const canvas=new Proxy({}, {get:()=>()=>{}});
class Element {
  constructor(tag="",attrs=""){
    this.tag=tag;this.hidden=attrs.includes("hidden");this.disabled=attrs.includes("disabled");
    this.checked=attrs.includes("checked");this.children=[];this.textContent="";
    this.classList={toggle(){}};this.value=attrs.match(/value="([^"]+)"/)?.[1]||"";
  }
  get rows(){return this.children;}
  get valueAsNumber(){return this.value===""?NaN:Number(this.value);}
  getContext(){return canvas;}
  getBoundingClientRect(){return {width:810,height:460};}
  addEventListener(){}
  showModal(){this.open=true;}
  close(){this.open=false;}
  scrollIntoView(){}
  focus(){this.focused=true;}
  querySelector(){return null;}
  setAttribute(){}
  append(...children){this.children.push(...children);}
  add(opt){if(!this.children.length)this.value=opt.value;this.append(opt);}
  replaceChildren(...children){this.children=children;}
  insertCell(){const child=new Element("td");this.append(child);return child;}
  querySelectorAll(tag){return this.children.flatMap(el=>el.tag===tag?[el]:el.querySelectorAll(tag));}
  reportValidity(){return true;}
}
const html=readFileSync(new URL("../vortex/ui/index.html",import.meta.url),"utf8");
const ids={};
for(const [,tag,attrs,id] of html.matchAll(/<(\w+)\b([^>]*?\bid="([^"]+)"[^>]*)>/g)){
  assert.equal(ids[id],undefined,"Duplicate "+id);
  ids[id]=new Element(tag,attrs);
}
for(const [,id,value] of html.matchAll(/<select [^>]*id="([^"]+)"[^>]*>\s*<option value="([^"]+)"/g)){
  ids[id].value=value;
}
globalThis.Option=class {constructor(label,value){this.value=value;}};
globalThis.window={devicePixelRatio:1};
globalThis.getComputedStyle=()=>({getPropertyValue:()=>"#fff"});
globalThis.ResizeObserver=class {observe(){}};
globalThis.document={getElementById:id=>{assert.ok(ids[id],"missing "+id);return ids[id];},
  createElement:tag=>new Element(tag),querySelector:()=>new Element(),documentElement:new Element()};
await import("../vortex/ui/app.js");
async function ready(){
  // Each trim can advance through several complete steady solves. A slow host
  // may exceed 90 s in total while continuing to stream trial and step events.
  let last="",changed=Date.now();
  while(ids.inputs.disabled){
    const message=ids.message.textContent;
    if(message!==last){last=message;changed=Date.now();}
    assert.ok(Date.now()-changed<90000,"No progress for 90 s on "+calls.at(-1)+" · "+last);
    await sleep(20);
  }
}
await ready();
assert.equal(ids.status.textContent,"Converged",ids.message.textContent);
ids.workflowOpen.onclick();
assert.equal(ids.workflow.open,true);
assert.match(ids.flowSolve.textContent,/converged/);
assert.match(ids.flowMRF.textContent,/independent 3D fluid mesh/);
ids.goSchedule.onclick();
assert.equal(ids.workflow.open,false);
assert.equal(ids.scheduleSetup.focused,true);
ids.reviewOpen.onclick();
await ids.reviewPin.onclick();
assert.equal(ids.reviewRows.children.length,1,ids.reviewNote.textContent);
ids.reviewStage.value="1";ids.reviewStage.onchange();
ids.reviewStage.value="0";ids.reviewStage.onchange();
await ids.reviewFile.onchange({target:{files:[{text:async()=>JSON.stringify({schema:"vortex.review/1"})}]}});
assert.match(ids.reviewNote.textContent,/converged/);
assert.equal(ids.reviewRows.children.length,1);
  const hover={schema:"vortex.hover-map/1",name:"Hover fixture",speeds:[2400,3000],collectives:[9],
    rotation:1,rows:[2400,3000].map((rpm,i)=>({rpm,rotation:1,collective_deg:9,pose:"a".repeat(64),queries:8,covered:8,
      status:i?"review":"eligible",review_strips:i,reason:i?"Direct section confidence":"",
      thrust_N:2,power_W:10,torque_Nm:300/(rpm*Math.PI),thrust_per_kW:i?null:200,min_Re:4500,max_Re:65000}))};
  const viewMap=()=>ids.hoverMapFile.onchange({target:{files:[{text:async()=>JSON.stringify(hover)}]}});
  await viewMap();
  assert.equal(ids.hoverMapPanel.hidden,false,ids.hoverMapInfo.textContent);
  ids.hoverMapMetric.value="power_W";ids.hoverMapMetric.onchange();
  const buttons=ids.hoverMapBody.querySelectorAll("button");
  assert.deepEqual(buttons.map(b=>b.textContent),["10","review"]);
  buttons[1].onclick();assert.match(ids.hoverMapDetail.textContent,/confidence/);
  hover.resolutions=["24 cells/R, 4 strips","38 cells/R, 8 strips"];
  hover.retries=[{cells:38,rpm:2400,collective_deg:9,previous_steps:15000,steps:17000}];
  Object.assign(hover.rows[0],{resolution_status:["eligible","eligible"],thrust_spread_pct:1,power_spread_pct:2});
  hover.rows[1].resolution_status=["eligible","review"];
  await viewMap();
  assert.equal(ids.hoverMapPanel.hidden,false,ids.hoverMapInfo.textContent);
  ids.hoverMapBody.querySelectorAll("button")[0].onclick();
  assert.match(ids.hoverMapDetail.textContent,/Thrust range .*power range/);
  assert.match(ids.hoverMapDetail.textContent,/repeated from 15000 to 17000 steps/);
  hover.rows[0].resolution_status[1]="review";
  await viewMap();assert.equal(ids.hoverMapPanel.hidden,true);
  hover.rows[0].resolution_status[1]="eligible";
  hover.rows[0].torque_Nm*=-1;
  await viewMap();assert.equal(ids.hoverMapPanel.hidden,true);
  hover.rows[0].torque_Nm*=-1;
  hover.rows[1].rpm=2400;await viewMap();assert.equal(ids.hoverMapPanel.hidden,true);
ids.reviewClose.onclick();
assert.equal(ids.wakeLoads.hidden,false);
assert.equal(ids.coveragePanel.hidden,false);
assert.match(ids.coverageNotes.textContent,/Suggested Re levels/);
assert.ok(ids.coverageRows.children.length>0);
ids.signal.value="R1_blade_1_root_flap_Nm";ids.signal.onchange();
assert.match(ids.signalCycles.textContent,/Rainflow .*N m/);
assert.match(ids.signalStats.textContent,/AC RMS/);
ids.signalMode.value="time";ids.signalMode.onchange();
assert.match(ids.sampleValue.textContent,/ ms /);
ids.signal.value="R1_blade_2_N";ids.signal.onchange();
ids.sampleIndex.value=ids.sampleIndex.max;ids.sampleIndex.oninput();
assert.ok(!ids.sampleValue.textContent.includes("NaN"));
ids.signalMode.value="order";ids.signalMode.onchange();
ids.signalPlot.onpointermove({offsetX:120});
assert.match(ids.sampleValue.textContent,/R1 .*Amplitude/);
ids.measurementFile.files=[{name:"bench.csv",text:async()=>[
  "radius_m,blade_count,rotation,rpm,collective_deg,axial_m_s,density_kg_m3,quantity,measured,uncertainty",
  "1.143,2,1,1250,8,0,1.225,CT,.00459,"].join("\n")}];
await ids.measurementFile.onchange();
assert.equal(ids.measurementPanel.hidden,false,ids.message.textContent);
assert.match(ids.measurementSummary.textContent,/1 compared/);
ids.shaftFile.files=[{name:"shaft.csv",text:async()=>[
  "run,radius_m,blade_count,rotation,rpm,collective_deg,axial_m_s,density_kg_m3,raw_Nm,tare_Nm,net_band_Nm,rpm_band,dyno_W,dyno_band_W",
  "A,1.143,2,1,1250,8,0,1.225,60.5,.5,1,2,7854,50"].join("\n")}];
await ids.shaftFile.onchange();
assert.match(ids.measurementSummary.textContent,/derived_W/);
assert.match(ids.measurementSummary.textContent,/dyno_W/);
await ids.compareRobin.onclick();
assert.match(ids.measurementSummary.textContent,/ROBIN reference/);
assert.equal(ids.measurementAxis.textContent,"Speed m/s");
assert.equal(ids.measurementRows.children.length,12);
assert.match(ids.measurementSummary.textContent,/8 compared/);
assert.match(ids.measurementSummary.textContent,/1 for review · 3 failed/);
assert.equal(ids.measurementCorners.hidden,true);
ids.flightControlError.value="0.1";
ids.flightObservations.files=[{text:async()=>[
  "point,azimuth_deg,r_over_R,flap_deg,induced_m_s",
  "clocked,0,1,1,5","clocked,90,1,1,4","clocked,180,1,1,3","clocked,270,1,1,4"].join("\n")}];
ids.flightFile.files=[{name:"flight.csv",text:async()=>[
  "point,rpm,speed_m_s,tilt_deg,collective_deg,cos_deg,sin_deg,quantity,measured,uncertainty,azimuth_deg",
  "clocked,1250,2,0,8,0,0,blade_thrust_N,300,1,90"].join("\n")}];
await ids.flightFile.onchange();
assert.match(ids.measurementSummary.textContent,/Fitted motion/);
ids.flightObservations.files=[];
assert.match(ids.measurementRows.children[0].children[0].textContent,/clocked/);
assert.equal(ids.measurementCorners.hidden,false);
assert.match(ids.measurementRows.children[0].children.at(-1).textContent,/8\/8/);
ids.flightControlError.value="";
ids.closeMeasurements.onclick();
ids.flightSpeed.value="5";ids.flightHeight.value="1";
await ids.flightRun.onclick();
assert.equal(ids.flightPanel.hidden,false,ids.message.textContent);
assert.equal(ids.flightRows.children.length,2);
ids.flightProbe.value="18";ids.flightProbe.oninput();
assert.match(ids.flightReadout.textContent,/Root flap/);
ids.flightSpeed.value="2";ids.flightHeight.value="";ids.flightTrim.checked=true;
ids.flightCos.value="0.1";ids.flightSin.value="-0.1";
await ids.flightRun.onclick();
assert.equal(ids.flightPanel.hidden,false,ids.message.textContent);
assert.equal(ids.flightRows.children.length,3);
assert.match(ids.flightControls.textContent,/Trimmed cyclic/);
assert.match(ids.flightReadout.textContent,/Cyclic/);
assert.ok(Math.abs(Number(ids.flightRows.children[2].children[5].textContent))<1e-5);
ids.flightInflow.value="linear";ids.flapMode.value="prescribed";ids.flapMode.onchange();
ids.flapCone.value="2";ids.flightTrim.checked=false;
await ids.flightRun.onclick();
assert.match(ids.flightTitle.textContent,/linear inflow/);
assert.match(ids.flightReadout.textContent,/Flap 2°/);
ids.flapMode.value="hinge";ids.flapMode.onchange();
assert.equal(ids.flightTrim.disabled,true);
ids.flapMode.value="rigid";ids.flapMode.onchange();ids.flightInflow.value="uniform";
ids.flightClose.onclick();
ids.optThrust.value="300";ids.optBudget.value="3";
ids.optVerify.value="10";
ids.optMatch.checked=true;ids.optMatch.onchange();
assert.equal(ids.optMatchInputs.hidden,false);
ids.optLow.value="3";ids.optHigh.value="8";ids.optTolerance.value="0.05";
ids.optErrorPct.value="0.1";
ids.optPitch.value="0";ids.optTwist.value="0";ids.optChord.value="0";
await ids.optRun.onclick();
assert.equal(ids.optRows.children.length,3,ids.message.textContent);
assert.equal(ids.optUse.disabled,false,ids.optStatus.textContent);
assert.match(ids.optStatus.textContent,/Verification at 10 cells/);
assert.equal(ids.optComparison.hidden,false);
assert.match(ids.optComparison.textContent,/Equal thrust at 300 N/);
assert.match(ids.optComparison.textContent,/Baseline minus selected/);
assert.match(ids.optSensitivity.textContent,/across 2 comparisons/);
assert.equal(ids.optCSV.disabled,false);
ids.optMatch.checked=false;ids.optMatch.onchange();
ids.optEnvelope.checked=true;ids.optEnvelope.onchange();
assert.equal(ids.optEnvelopeInputs.hidden,false);
ids.optConditions.value="0.2, 1.22";ids.optThrustPct.value="0.5";ids.optPowerPct.value="1";
ids.optVerify.value="";
await ids.optRun.onclick();
assert.match(ids.optEnvelopeNote.textContent,/2 conditions/);
assert.equal(ids.optOperatingCSV.hidden,false);
assert.equal(ids.optRows.children[0].children.length,13);
ids.optUse.onclick();
assert.equal(ids.optimization.hidden,true);
ids.schedulePoints.value="0, 1.225, 300, 30\n0.2, 1.22, 300, 60";
ids.scheduleRPM.value="1250";ids.schLow.value="3";ids.schHigh.value="8";ids.schTol.value="0.05";
ids.driveCheck.checked=true;ids.driveCheck.onchange();
ids.driveI.value="0.05";ids.driveQ.value="100";ids.driveBrake.value="10";
await ids.scheduleRun.onclick();
assert.equal(ids.driveCSV.hidden,false,ids.driveStatus.textContent);
assert.match(ids.driveStatus.textContent,/Uniform inflow replay/);
ids.driveCheck.checked=false;ids.driveCheck.onchange();
assert.equal(ids.scheduleRows.children.length,2,ids.scheduleStatus.textContent);
assert.equal(ids.scheduleCSV.disabled,false);
assert.match(ids.scheduleStatus.textContent,/Wh/);
ids.schDesign.checked=true;ids.schDesign.onchange();
ids.schVariants.value="1, 1.05, 0, 2, Control";ids.schAirfoils.value=JSON.stringify({Control:{source:"test",zero_lift_deg:[[.5,0]]}});ids.schMass.value="20000";
ids.elasticCheck.checked=true;ids.elasticCheck.onchange();
ids.elasticChord.value="60";ids.elasticRigidity.value="30";
ids.schedulePoints.value="0, 1.225, 300, 30";
await ids.scheduleRun.onclick();
assert.equal(ids.schDesignRows.children.length,2,ids.scheduleStatus.textContent);
assert.equal(ids.schDesignCSV.hidden,false);
assert.match(ids.scheduleStatus.textContent,/Static twist/);
assert.notEqual(ids.schDesignRows.children[0].children[10].textContent,"–");
assert.equal(ids.schDesignRows.children[1].children[5].textContent,"Control");
assert.equal(ids.scheduleRows.children.length,1,ids.scheduleStatus.textContent);
assert.match(ids.scheduleStatus.textContent,/Wh/);
ids.schDesign.checked=false;ids.schDesign.onchange();
ids.scheduleClose.onclick();
ids.foilCode.value="2412";
ids.foilRe.value="50000, 100000, 250000";
await ids.foilApply.onclick();
assert.match(ids.gridSource.textContent,/smooth plate Re drag/);
assert.match(ids.gridSource.textContent,/NACA 2412/);
assert.equal(ids.polar.disabled,true);
assert.equal(ids.saveGrid.hidden,false);
ids.clearGrid.onclick();
assert.equal(ids.polar.disabled,false);
ids.measuredLaw.value="inverse-sqrt";
ids.gridFile.files=[{name:"tunnel.csv",text:async()=>[
  "reynolds,alpha_deg,cl,cd","2000,-1,0,.05","2000,2,.2,.06",
  "4000,-1,0,.03","4000,2,.2,.04","8000,-1,0,.02","8000,2,.2,.03"].join("\n")}];
await ids.gridFile.onchange();
assert.match(ids.gridSource.textContent,/held-out mean absolute errors/);
assert.match(ids.gridSource.textContent,/Standard log Re/);
assert.equal(ids.zeroLift.disabled,true);
ids.clearGrid.onclick();
ids.example.value="nagashima";
await ids.example.onchange({target:ids.example});
ids.cells_per_radius.value=8;
  assert.equal(Number(ids.tip_subdivisions.value),1);
  ids.tip_subdivisions.value="4";
await ids.runInteraction.onclick();
assert.equal(ids.interactionPanel.hidden,false,ids.message.textContent);
assert.equal(ids.interactionRows.children.length,1);
assert.match(ids.interactionNote.textContent,/0.0059 upper, 0.0038 lower/);
assert.equal(ids.interactionProfiles.disabled,false);
  ids.tip_subdivisions.value="1";
ids.cells_per_radius.value=10;
ids.max_steps.value=2;
ids.interactionSeed.value="8";
  ids.interactionTravel.value="40";
ids.interactionTolerance.value="0.3";
await ids.runInteraction.onclick();
assert.equal(ids.interactionPanel.hidden,false,ids.message.textContent);
assert.match(ids.interactionNote.textContent,/0 of 3 matched uniform starts/);
  assert.match(ids.interactionNote.textContent,/Minimum travel 40 R/);
assert.match(ids.interactionWarnings.textContent,/reached step 2/);
assert.equal(ids.interactionProfiles.disabled,true);
ids.interactionSeed.value="";
  ids.interactionTravel.value="10";
ids.interactionTolerance.value="";
ids.example.value="coaxial";
await ids.example.onchange({target:ids.example});
ids.workflowOpen.onclick();
assert.equal(ids.interactionPanel.hidden,true);
assert.match(ids.flowMRF.textContent,/isolated rotor/);
ids.goSchedule.onclick();
assert.equal(ids.studySetup.focused,true);
await ids.inspect.onclick();
assert.equal(ids.inspection.hidden,false,ids.message.textContent);
assert.equal(ids.fieldTools.hidden,true);
ids.wire.checked=true;ids.wire.onchange();
ids.sideView.onclick();ids.orbit.onclick();
assert.equal(ids.fieldTools.hidden,false);
ids.axisA.value="rpm";ids.valuesA.value="0, 1200, 1250";
ids.minT.value="700";
await ids.runStudy.onclick();
assert.equal(ids.studyRows.children.length,3,ids.message.textContent);
assert.match(ids.studyStatus.textContent,/2 of 3 eligible/);
assert.equal(ids.exportCSV.disabled,false);
ids.studyY.value="power_W";ids.studyY.onchange();
const button=ids.studyRows.children[1].querySelectorAll("button")[0];
await button.onclick();
assert.equal(ids.rpm.valueAsNumber,1200);
assert.equal(ids.status.textContent,"Converged",ids.message.textContent);
assert.equal(ids.playback.hidden,true);
assert.equal(ids.wakeLoads.hidden,true);
ids.trimControl.value="secondary_collective_deg";
ids.trimMetric.value="torque_Nm";ids.trimMetric.onchange();
ids.trimLo.value=8;ids.trimHi.value=14;
ids.trimRun.onclick();
await ready();
assert.ok(ids.pitch2.valueAsNumber>8&&ids.pitch2.valueAsNumber<14,ids.message.textContent);
assert.equal(ids.status.textContent,"Converged",ids.message.textContent);
assert.ok(ids.passage.children[0].textContent.includes("trim trials"));
ids.trimControl.value="both_collectives";ids.trimControl.onchange();
assert.equal(ids.trimSingle.hidden,true);
assert.equal(ids.trimPair.hidden,false);
assert.equal(ids.trimRun.disabled,false);
ids.trimRun.onclick();
await ready();
assert.equal(ids.status.textContent,"Converged",ids.message.textContent);
assert.equal(ids.matchPitch.checked,false);
assert.match(ids.passage.children[0].textContent,/R1 .*R2 .*Errors/);
assert.ok(Math.abs(Number(ids.numbers.children[0].children[2].textContent)-800)<=1);
assert.ok(Math.abs(Number(ids.numbers.children[1].children[2].textContent))<=.1);
ids.radial.value="flap_Nm";ids.radial.onchange();
assert.equal(ids.cutTools.hidden,false);
assert.match(ids.cutValue.textContent,/Root .*N m/);
const first=ids.cutDetail.textContent;
ids.stage.value="1";ids.stage.onchange();
assert.notEqual(ids.cutDetail.textContent,first);
ids.cut.value=ids.cut.max;ids.cut.oninput();
assert.match(ids.cutValue.textContent,/Tip .*0\.000 N m/);
ids.studyWake.checked=true;
ids.axisA.value="wake_steps_per_rev";ids.valuesA.value="72, 36";
await ids.runStudy.onclick();
assert.equal(ids.adjacent.hidden,false,ids.message.textContent);
assert.equal(ids.exportChanges.hidden,false);
assert.equal(ids.differenceRows.children.length,1);
assert.match(ids.studyStatus.textContent,/Numerical sensitivity/);
assert.doesNotMatch(ids.studyStatus.textContent,/power #/);
ids.studyY.value="thrust_rms_N";ids.studyY.onchange();
ids.propDiameter.value="254";
ids.propGeometry.files=[{name:"sample.PE0",text:async()=>[
  "STATION CHORD PITCH PITCH PITCH SWEEP(Y) RAKE(Z) THICKNESS TWIST",
  "(IN) (IN) (QUOTED) (LE-TE) (PRATHER) (IN) (IN) RATIO (DEG)",
  "1 0.4 3 1.108 2 0 0 0.11 10","4 0.2 4 2.199 3 0 0 0.10 5","",
  "RADIUS: 4","HUBRAD: .5","HUBTRA: 1","BLADES: 2"].join("\n")}];
await ids.propGeometry.onchange();
assert.equal(ids.radius.valueAsNumber,101.6,ids.message.textContent);
ids.propGeometry.files=[{name:"checks.txt",text:async()=>"r/R c/R beta\n.2 .12 18\n1 .05 8"}];
await ids.propGeometry.onchange();
assert.equal(ids.radius.valueAsNumber,127);
ids.propTable.files=[{name:"sample.dat",text:async()=>"RPM CT CP\n4200 .1 .05"}];
await ids.propTable.onchange();
assert.equal(ids.measurementRows.children.length,2,ids.message.textContent);
assert.match(ids.measurementSummary.textContent,/rev\/s/);
if(process.env.VORTEX_KATANA_SAMPLES){
  const file=process.env.VORTEX_KATANA_SAMPLES+"/fpv-tri-blade.katana";
  ids.csvFile.files=[{name:"blade.katana",text:async()=>readFileSync(file,"utf8")}];
  await ids.csvFile.onchange();
  assert.equal(ids.inspection.hidden,false,ids.message.textContent);
  assert.equal(ids.blade_count.valueAsNumber,3);
  assert.equal(ids.radius.valueAsNumber,64.75);
  assert.equal(ids.detachModel.hidden,false);
  ids.collective_deg.value=4;
  await ids.inspect.onclick();
  assert.equal(ids.inspection.hidden,false,ids.message.textContent);
  assert.match(ids.geometryReport.children[0].textContent,/KATANA/);
  ids.detachModel.onclick();
  assert.equal(ids.inspection.hidden,true);
}
console.log("Workbench integration passed",calls.join(" "));
