import {wake, loading, convergence} from "./plots.js";
import {viewer} from "./scene.js";
import {refresh,loadControls,readControls,stationsText,trimSettings} from "./controls.js";
import {setupStudies} from "./study.js";
import {setupMeasurements} from "./measure.js";
import {setupFlight} from "./flight.js";
import {setupOptimization} from "./optimize.js";
import {setupSchedule} from "./schedule.js";
import {loadChart} from "./spectrum.js";

const $ = id => document.getElementById(id);
import {setupResults} from "./review.js";
const scene=viewer();
const plotSignal=loadChart();
let polarGrid=null;
function useGrid(grid){
  polarGrid=grid||null;
  $("gridSource").textContent=grid?.source||"";
  $("clearGrid").hidden=!grid;
  $("saveGrid").hidden=!grid;
  $("polar").disabled=!!grid;
  $("zeroLift").disabled=!!grid;
  if(grid) $("zeroLift").value="";
  if(grid) $("polar").value="";
}
$("readGrid").onclick=()=>$("gridFile").click();
$("saveGrid").onclick=()=>download("polar.json",new Blob([JSON.stringify({grid:polarGrid})+"\n"],{type:"application/json"}));
async function generatePolar(file){
  busy(true);
  try{
    if(file?.size>500000) throw new Error("Airfoil file exceeds 500 kB.");
    const spec=file?{text:await file.text()}:{code:$("foilCode").value.trim()};
    const levels=$("foilRe").value.trim();
    const reynolds=levels ? levels.split(/[,\s]+/).map(Number) : null;
    const built=await parse("/airfoil",{...spec,reynolds,cd0:$("foilCd").valueAsNumber,quadratic:$("foilK").valueAsNumber});
    useGrid(built.grid);edit();
    message("Estimated zero-lift angle "+number(built.sections[0].alpha0,3)+"°. Run to update results.");
  }catch(e){fail(e);}
  finally{busy(false);}
}
$("foilApply").onclick=()=>generatePolar();
$("foilRead").onclick=()=>$("foilFile").click();
$("foilFile").onchange=async()=>{
  const file=$("foilFile").files[0];
  if(file) await generatePolar(file);
  $("foilFile").value="";
};
$("clearGrid").onclick=()=>{ useGrid(null); edit(); };
$("gridFile").onchange=async()=>{
  const file=$("gridFile").files[0]; if(!file) return;
  busy(true);
  try {
    if(file.size>4000000) throw new Error("Polar file exceeds 4 MB.");
    const text=await file.text();
    const payload=file.name.toLowerCase().endsWith(".json")?{grid:JSON.parse(text).grid}:{text,source:file.name,re_law:$("measuredLaw").value||"log"};
    const imported=await parse("/polar",payload);
    useGrid(imported.grid);
    if(imported.holdouts){
      const checks=imported.holdouts.filter(x=>x.samples);
      $("gridSource").textContent+=" · Common α "+imported.common_alpha_deg.join(" to ")+"° · "+
        (checks.length?"Largest held-out mean absolute errors · Cl "+
         number(Math.max(...checks.map(x=>x.cl_mae)),4)+" · Cd "+number(Math.max(...checks.map(x=>x.cd_mae)),5):
         "No interior Reynolds level with measurements in range.");
      if(checks.length && imported.interpolation==="inverse-sqrt"){
        const base=imported.log_holdouts.filter(x=>x.samples);
        $("gridSource").textContent+=" · Standard log Re on the same sweeps · Cl "+
          number(Math.max(...base.map(x=>x.cl_mae)),4)+" · Cd "+number(Math.max(...base.map(x=>x.cd_mae)),5);
      }
    }
    edit();
  } catch(e){fail(e);}
  finally{busy(false);$("gridFile").value="";}
};
const keys = ["rpm", "blade_count", "collective_deg", "axial_m_s", "density_kg_m3", "root_cutout",
  "viscosity_m2_s", "speed_of_sound_m_s", "cells_per_radius", "max_steps", "eddy_viscosity_ratio"];
let notes=[], result=null, zip=null, controller=null, live=[], exemplar="hover";
let prepared=null, view="orbit", katanaProject=null;
function attachProject(project){
  katanaProject=project;
  $("detachModel").hidden=!project;
}
$("detachModel").onclick=()=>{
  attachProject(null);clearPreparation();
  message("Kept projected stations. Check blades now uses an assumed section.");
};
function clearPreparation(){
  prepared=null;
  $("inspection").hidden=true;
  $("skin").disabled=true;
  $("solid").hidden=true;
  if(view==="solid") selectView("orbit");
}
$("dismiss").onclick=clearPreparation;
$("inspect").onclick=async()=>{
  clearPreparation();busy(true);
  message("Checking exported blade surfaces…");
  try{
    const model=readCase();
    const data=katanaProject?await parse("/katana",{project:katanaProject,case:model}):await parse("/geometry",model);
    showInspection(data,model);
  }catch(e){clearPreparation();fail(e);}
  finally{busy(false);}
};
function showInspection(data,model){
    prepared=data;
    prepared.case=model;
    const report=prepared.report, box=$("geometryReport");
    box.replaceChildren();
    function line(s,warn=false){
      const row=document.createElement("div");
      row.textContent=s;row.classList.toggle("bad",warn);box.append(row);
    }
    for(const s of report.stages){
      line("R"+s.stage+" · "+s.source+" · "+number(s.triangles,0)+" triangles · closed, outward");
      line("Area "+number(s.area_m2,4)+" m² · Solidity "+number(100*s.projected_solidity,2)+
        "% · Shortest edge "+number(1000*s.min_edge_m,4)+" mm");
    }
    if(report.axial_envelope_gap_m!=null) line("Axial envelope gap "+number(1000*report.axial_envelope_gap_m)+" mm");
    for(const w of report.warnings) line(w,true);
    line("STL in metres. Surface screening only. Self-intersection and volume mesh checks remain separate.");
    $("skin").disabled=false;
    $("inspection").hidden=false;
    $("solid").hidden=false;
    selectView("solid");
    message("Blade surfaces checked. STL bundle ready.");
}
$("skin").onclick=()=>saveArchive("vortex-geometry.zip",prepared.archive);
$("copyStations").onclick=()=>{ $("sections2").value=stationsText(readStations()); edit(); };
function plotBlade(){
  const index=Number($("stage").value);
  const cuts=result?.blade_loads?.stages[index]?.cuts;
  $("cutOptions").disabled=!cuts;
  if(result && !cuts && !( $("radial").value in result.rings )) $("radial").value="dT_dr_N_m";
  loading(result?.stages?.[index]?.rings || result?.rings,cuts);
}

function message(s, bad=false) {
  $("message").textContent=s;
  $("message").classList.toggle("bad", bad);
}
function status(s, good=false) {
  $("status").textContent=s;
  $("status").classList.toggle("ok", good);
}
function busy(on) {
  $("inputs").disabled=on;
  for (const id of ["open","save","run","studies"]) $(id).disabled=on;
  $("stop").hidden=!on || !controller;
  $("run").hidden=!$("stop").hidden;
  $("progress").hidden=$("stop").hidden;
}
function fail(e) {
  if (e.name==="AbortError") {
    message("Stopped. No partial solution saved.");
    status("Stopped");
  } else {
    message(e.message,true);
    if(!result) status("Check inputs");
  }
}
function number(value, digits=2) {
  return value == null ? "—" : value.toLocaleString("en-US",{minimumFractionDigits:digits,maximumFractionDigits:digits});
}
function coverage(report){
  $("coveragePanel").hidden=!report;
  if(!report) return;
  const pct=x=>x==null?"undefined":number(100*x,1)+"%";
  $("coverageNotes").textContent=(report.converged?"":"Unsettled solution. ")+report.stages.map(s=>
    "R"+s.stage+" · "+s.flagged+"/"+s.sections+" flagged · "+pct(s.thrust_share)+" of absolute thrust, "+
    pct(s.torque_share)+" of absolute torque · "+s.below_Re_100000+" strips below Re 100,000. "+
    (s.below_Re ? ["10000","50000","100000"].map(limit=>{
      const part=s.below_Re[limit];
      return "Below Re "+number(+limit,0)+" · "+pct(part.thrust_share)+" thrust, "+pct(part.torque_share)+" torque. ";
    }).join("") : "")+
    (s.constant_axes.length?"Constant axes "+s.constant_axes.join(", ")+". ":"")+
    "Suggested Re levels "+s.requested_grid.reynolds.join(", ")+".").join("  /  ");
  $("coverageRows").replaceChildren(...report.strips.map(row=>{
    const tr=document.createElement("tr");
    tr.className=row.review?"excluded":"";
    for(const v of [row.stage,row.r_over_R,row.Re,row.mach,row.alpha_deg,row.dT_N,row.dQ_Nm])
      tr.insertCell().textContent=Number(v.toPrecision(5)).toString();
    tr.insertCell().textContent=row.issues||"No limit hit";
    return tr;
  }));
  $("coverageSave").onclick=()=>download("polar-coverage.json",
    new Blob([JSON.stringify(report,null,2)+"\n"],{type:"application/json"}));
}
function display() {
  coverage(result?.coverage);
  const s = result?.summary;
  const power = s?.shaft_power_W, kilo = Math.abs(power)>=1000;
  const params=[
    ["Thrust",s?.thrust_N, "N",2],["Shaft torque",s?.torque_Nm,"N·m",Math.abs(s?.torque_Nm)<1?4:2],
    ["Shaft power",kilo?power/1000:power,kilo?"kW":"W",2],["Thrust coefficient",s?.CT,"Cₜ",6]
  ];
  $("numbers").replaceChildren(...params.map(([label,value,unit,digits])=>{
    const block=document.createElement("div");
    const key=document.createElement("label"), n=document.createElement("strong"), u=document.createElement("span");
    key.textContent=label; n.textContent=number(value,digits); u.textContent=unit;
    block.append(key,document.createElement("br"),n,u); return block;
  }));
  $("grid").textContent=s?number(s.grid_cells,0)+" cells · "+number(s.steps,0)+" steps":"";
  $("download").disabled=!result;
  $("metrics").replaceChildren();
  $("warnings").replaceChildren();
  $("stageInfo").replaceChildren();
  $("passage").replaceChildren();
  if(result?.trim){
    const t=result.trim;
    const item=document.createElement("div");
    item.textContent=t.settings.control==="both_collectives"?
      "R1 "+number(t.setting[0],4)+"° · R2 "+number(t.setting[1],4)+"° · "+t.trials.length+
      " trim trials · Errors "+number(t.error[0],4)+" N, "+number(t.error[1],4)+" N m":
      t.settings.control+" = "+number(t.setting,4)+" · "+t.trials.length+
      " trim trials · "+t.settings.metric+" error "+number(t.error,4);
    $("passage").append(item);
  }
  for(const stage of result?.wake?.stages || []){
    const item=document.createElement("div");
    const encounter=stage.encounter_Hz.length?" · "+number(stage.encounter_Hz[0],1)+" Hz encounter":"";
    item.textContent="Rotor "+stage.stage+" · "+number(stage.blade_passage_Hz,1)+" Hz passage"+encounter+
      " · Last turn "+number(stage.mean_thrust_N)+" N mean, "+number(stage.thrust_range_N)+" N peak to peak"+
      (stage.truncated?" · Path left domain":"")+(stage.polar_limited?" · Polar limited":"");
    $("passage").append(item);
  }
  $("stage").hidden=result?.stages?.length!==2;
  if($("stage").hidden) $("stage").value="0";
  else for(const [i,stage] of result.stages.entries()){
    const line=document.createElement("div");
    const m=stage.summary;
    line.textContent=(i?"Lower":"Upper")+"   "+number(m.thrust_N)+" N  ·  "+
      number(m.torque_Nm,4)+" N·m  ·  "+number(m.shaft_power_W,1)+" W";
    $("stageInfo").append(line);
  }
  if(s){
    const stats=["Tip Mach "+number(s.tip_mach,3),"Disk load "+number(s.disk_loading_Pa,1)+" Pa",
      "Cₚ "+number(s.CP,6), "Max |∇·u| "+s.max_divergence_s_inv.toExponential(1)+" /s"];
    if(s.figure_of_merit!=null) stats.push("Hover FM "+number(s.figure_of_merit,3));
    const ref=result.reference;
    if(ref) stats.push(ref.valid ? "Isolated BEMT "+number(ref.thrust_N)+" N · "+number(ref.torque_Nm,4)+" N·m"+(ref.polar_limited?" (polar limited)":"") : "BEMT outside positive operating branch");
    if(s.propulsive_efficiency!=null) stats.push("Propulsive η "+number(s.propulsive_efficiency,3));
    for(const [parent,list] of [["metrics",stats],["warnings",result.warnings]]){
      for(const text of list){
        const item=document.createElement("span"); item.textContent=text; $(parent).append(item);
      }
    }
  }
  plots();
}
function plotField(){
  if(!$("two").hidden) wake(result);
  scene.render(view==="solid"?prepared:result);
}
function plots(){
  plotField();
  plotBlade();
  plotSignal(result);
  convergence(result?.history||live);
}
function invalidate(){
  $("interactionPanel").hidden=true;
  $("schedulePanel").hidden=true;
  $("optimization").hidden=true;
  $("flightPanel").hidden=true;
  clearPreparation();
  const dirty = result || live.length;
  result=zip=null;
  live=[];
  if(dirty) display();
  $("probe").textContent="Move over the field to probe a cell";
  status("Ready to run");
}
function edit(){
  refresh();
  invalidate();
  if (exemplar!=="custom") {
    exemplar="custom";
    $("example").value="custom";
    $("caseTitle").textContent="Custom rotor";
  }
  message("Inputs changed. Run to update results.");
}
function station(row) {
  const tr=document.createElement("tr");
  row.forEach((v,i)=>{
    const input=document.createElement("input");
    input.type="number"; input.step="any"; input.required=true;
    input.value=i===1?Number((v*1000).toPrecision(14)):v;
    input.setAttribute("aria-label",["Radius fraction","Chord in mm","Twist in degrees"][i]);
    tr.insertCell().append(input);
  });
  const remove=document.createElement("button");
  remove.type="button"; remove.textContent="×"; remove.setAttribute("aria-label","Remove station");
  remove.onclick=()=>{
    if($("stations").rows.length<=2) return message("At least two stations are required.",true);
    tr.remove(); edit();
  };
  tr.insertCell().append(remove);
  return tr;
}

function geometry(data) {
  attachProject(null);
  $("stations").replaceChildren(...data.sections.map(station));
  notes=data.source_notes||[];
  $("zeroLift").value=data.zero_lift_deg?.map(row=>row.join(", ")).join("\n")||"";
  $("source").textContent=notes.join(" ");
}
function populate(data,kind="custom") {
  exemplar=kind;
  $("example").value=kind;
  $("caseTitle").textContent=data.name;
  for(const k of keys) $(k).value=data[k];
  $("tip_subdivisions").value=String(data.tip_subdivisions??1);
  $("eddy_viscosity_ratio").value=data.eddy_viscosity_ratio??.0005;
  $("domain_scale").value=data.domain_scale??1;
  useGrid(data.polar_grid);
  $("radius").value=Number((data.radius_m*1000).toPrecision(14));
  loadControls(data);
  $("polar").value=data.polar?.map(row=>row.join(", ")).join("\n")||"";
  geometry(data);
  invalidate();
  message("Ready for a new solve.");
}
function readStations(){
  return [...$("stations").rows].map(row=>{
    const [r,c,t]=[...row.querySelectorAll("input")].map(e=>e.valueAsNumber);
    return [r,c/1000,t];
  });
}
function readCase() {
  const inputs = Object.fromEntries(keys.map(k=>[k,$(k).valueAsNumber]));
  const sections=readStations();
  const text=$("polar").value.trim();
  const polar=text?text.split(/\r?\n/).map(line=>line.split(",").map(v=>v.trim()?Number(v):NaN)):null;
  return {...inputs, schema:"vortex.case/1", name:$("caseTitle").textContent,
    tip_subdivisions:Number($("tip_subdivisions").value),
    radius_m:$("radius").valueAsNumber/1000, sections, polar, source_notes:notes,
    zero_lift_deg:$("zeroLift").value.trim() ? $("zeroLift").value.trim().split(/\r?\n/).map(
      row=>row.split(",").map(x=>x.trim()?Number(x):NaN)) : null,
    polar_grid:polarGrid, domain_scale:$("domain_scale").valueAsNumber, ...readControls()};
}

async function post(path, data, signal) {
  const resp=await fetch(path,{method:"POST",headers:{"Content-Type":"application/json"},
    body:JSON.stringify(data),signal});
  if (!resp.ok) throw new Error("Request failed ("+resp.status+").");
  return resp;
}
async function parse(path, payload) {
  const obj=await (await post(path,payload)).json();
  if(obj.error) throw new Error(obj.error);
  return obj;
}
async function stream(route,request,receive){
  const response=await post(route,request,controller.signal);
  const reader=response.body.pipeThrough(new TextDecoderStream()).getReader();
  let buffer="";
  for(;;){
    const {done,value}=await reader.read();
    if(done) break;
    buffer+=value;
    let end;
    while((end=buffer.indexOf("\n"))>=0){
      const event=JSON.parse(buffer.slice(0,end));
      buffer=buffer.slice(end+1);
      if(event.error) throw new Error(event.error);
      receive(event);
    }
  }
  if(buffer.trim()) throw new Error("Incomplete response.");
}

async function run(trim=false) {
  invalidate();
  controller=new AbortController();
  $("progress").max=$("max_steps").valueAsNumber||1;
  $("progress").value=0;
  status("Solving"); message("Building grid…"); busy(true);
  try{
    const route=trim?"/trim":$("filaments").checked?"/wake":"/solve";
    const request=trim?{case:readCase(),settings:trimSettings()}:readCase();
    await stream(route,request,event=>{
        if(event.trial){
          $("progress").value=event.step;
          const value=Array.isArray(event.setting)?event.setting.map(x=>number(x,3)+"°").join(" / "):number(event.setting,4);
          message("Trim "+event.trial+" · setting "+value+" · step "+event.step);
        }
        if(event.wake_stage){
          $("progress").max=event.steps;
          $("progress").value=event.step;
          message("Rotor "+event.wake_stage+" · tracking tip filaments");
        }
        if(event.monitor){
          $("progress").value=event.step;
          message("Step "+event.step+" / "+$("progress").max+" · "+number(event.monitor.thrust_N,2)+" N");
          if(live.at(-1)?.step!==event.monitor.step) {
            live.push(event.monitor);
            convergence(live);
          }
        }
        if(event.result) {
          if(event.result.trim){
            const project=katanaProject;
            populate(event.result.case);attachProject(project);
          }
          result=event.result;
          const f=result.field;
          f.speed_m_s=f.axial_m_s.map((row,i)=>row.map((v,j)=>Math.hypot(v,f.radial_m_s[i][j],f.swirl_m_s[i][j])));
          zip=event.archive;
        }
    });
    if(!result) throw new Error("Connection ended before the solve completed.");
    const s=result.summary;
    status(s.converged?"Converged":"Step limit",s.converged);
    message(s.converged ? "Converged in "+s.steps+" steps." : "Step limit reached. Review drift before using results.", !s.converged);
    display();
  } catch(e) { fail(e); }
  finally { controller=null; busy(false); }
}

function download(name,blob){
  const url=URL.createObjectURL(blob);
  const link=document.createElement("a");
  link.href=url; link.download=name; link.click();
  setTimeout(()=>URL.revokeObjectURL(url),30000);
}
async function example(kind, solve=false){
  busy(true);
  try{
    const response=await fetch("/"+kind+".json");
    populate(await response.json(),kind);
    if(solve) await run();
  }catch(e){fail(e);}
  finally{busy(false);}
}
$("inputs").oninput=e=>{
  if(e.target.closest("#studySetup, #interactionSetup, #measurementSetup, #foilSetup, #flightSetup, #optSetup")) return;
  if(!["example","csvFile","gridFile","importPitch"].includes(e.target.id) && !e.target.id.startsWith("trim")) edit();
};
$("trimRun").onclick=()=>{if(!controller && $("form").reportValidity()) run(true);};
$("example").onchange=e=>example(e.target.value);
$("form").onsubmit=e=>{e.preventDefault(); if(!controller) run();};
$("stop").onclick=()=>controller?.abort();
$("add").onclick=()=>{
  const rows=$("stations").rows;
  const read=i=>[...rows[i].querySelectorAll("input")].map(node=>node.valueAsNumber);
  let index=1, space=0;
  for(let i=1;i<rows.length;i++){
    const gap=read(i)[0]-read(i-1)[0];
    if(gap>space) { index=i; space=gap; }
  }
  const lo=read(index-1), hi=read(index);
  const mid=hi.map((v,i)=>Number(((v+lo[i])/2).toPrecision(9)));
  mid[1]/=1000;
  rows[index].before(station(mid)); edit();
};
$("save").onclick=async()=>{
  try{
    const data=(await parse("/validate",readCase())).case;
    download("rotor.json",new Blob([JSON.stringify(data,null,2)+"\n"],{type:"application/json"}));
  }catch(e){ fail(e); }
};
function saveArchive(name,encoded){
  const bytes=Uint8Array.from(atob(encoded),c=>c.charCodeAt(0));
  download(name,new Blob([bytes],{type:"application/zip"}));
}
$("download").onclick=()=>saveArchive("vortex-run.zip",zip);
for(const [button,id] of [["open","caseFile"],["import","csvFile"]]){
  $(button).onclick=()=>$(id).click();
  $(id).onchange=async()=>{
    const file=$(id).files[0]; if(!file)return;
    busy(true);
    try{
      if(file.size>5500000) throw new Error("File exceeds the 5.5 MB import limit.");
      const text=await file.text();
      if(id==="caseFile") populate((await parse("/validate",JSON.parse(text))).case);
      else {
        if(file.name.toLowerCase().endsWith(".katana")){
          const project=JSON.parse(text);
          const collective=$("importPitch").value===""?null:$("importPitch").valueAsNumber;
          const data=await parse("/katana",{project,collective});
          populate(data.case);attachProject(project);
          showInspection(data,data.case);
        }else if(file.name.toLowerCase().endsWith(".dat")) {
          const data=await parse("/pyhyp",text);
          $("radius").value=Number((data.radius_m*1000).toPrecision(14));
          for(const key of ["blade_count","root_cutout","collective_deg"]) $(key).value=data[key];
          geometry(data); edit();
          $("caseTitle").textContent=data.name;
        } else {
          geometry(await parse("/stations",text)); edit();
          $("caseTitle").textContent="KATANA station study";
        }
      }
    }catch(e){ fail(e); }
    finally { $(id).value=""; busy(false); }
  };
}
$("quantity").onchange=$("vectors").onchange=plotField;
function selectView(tab){
  view=tab;
  $("two").hidden=tab!=="flat";
  $("three").hidden=tab==="flat";
  for(const id of ["solid","flat","orbit"]) $(id).setAttribute("aria-pressed",String(id===tab));
  plotField();
}
for(const tab of ["solid","flat","orbit"]) $(tab).onclick=()=>selectView(tab);
$("saveScene").onclick=()=>$("scene").toBlob(blob=>{
  if(blob) download("vortex-"+view+".png",blob);
  else message("Unable to capture the scene.",true);
});
$("stage").onchange=()=>{ $("cut").value=0; plotBlade(); };
$("radial").onchange=$("cut").oninput=plotBlade;
$("theme").onclick=()=>{ document.documentElement.classList.toggle("light"); plots(); };
setupResults(()=>result,download);
const workflow=$("workflow");
$("workflowOpen").onclick=()=>{
  const pair=$("dual").checked;
  $("flowCase").textContent=($("caseTitle").textContent||"Current case")+" · "+(pair?"Coaxial pair":"Single rotor")+
    " · "+($("blade_count").value||"–")+" blades on rotor 1 · "+($("rpm").value||"–")+" rpm";
  $("flowGeometry").textContent=katanaProject?"KATANA project attached. Check the posed blade skin and root cutout.":
    "Projected radial stations. Verify units, pitch convention and blade orientation before analysis.";
  $("flowPolar").textContent=polarGrid?"Grid attached. Check profile identity, incidence, Reynolds range and confidence.":
    $("polar").value.trim()?"Section table attached. Confirm coverage for all operating points.":
    "Generic coefficients. Supply section polars for quantitative comparison.";
  $("flowSolve").textContent=(result?.summary?.converged?"Mean field converged. Review warnings. ":
    "Run the built-in disk solver for thrust, torque and wake. ")+(pair?"Use a study to vary spacing and speeds.":
    "Compare RPM, pitch and candidate blades.");
  $("goSchedule").textContent=pair?"Operating studies →":"Controls and designs →";
  $("flowMRF").textContent=pair?"This case has two stages. The current OpenFOAM path requires an isolated rotor.":
    "Use the same case and posed sections to build an independent 3D fluid mesh for a single rotor.";
  workflow.showModal();
};
$("workflowClose").onclick=()=>workflow.close();
for(const [id,target] of [["goGeometry","inspect"],["goPolar","foilSetup"],
                         ["goMeasurements","measurementSetup"],["goSchedule","scheduleSetup"]]){
  $(id).onclick=()=>{
    const el=$(id==="goSchedule"&&$("dual").checked?"studySetup":target);
    workflow.close();
    for(let parent=el;parent;parent=parent.parentElement){
      if(parent.tagName==="DETAILS") parent.open=true;
    }
    el.scrollIntoView({block:"center"});
    (el.querySelector("summary")||el).focus({preventScroll:true});
  };
}
const api={readCase,populate,run,parse,stream,download,message,fail,busy,
  active:()=>!!controller || $("inputs").disabled,
  start:()=>{controller=new AbortController();busy(true);},
  finish:()=>{controller=null;busy(false);}
};
setupStudies(api);
setupMeasurements(api);
setupFlight(api);
setupOptimization(api);
setupSchedule(api);
new ResizeObserver(plots).observe(document.querySelector("main"));
display();
async function openProject(){
  const token=window.location?.hash.match(/^#case=([A-Za-z0-9_-]{32})$/);
  if(!token) return example("hover",true);
  busy(true);
  try{
    const response=await fetch("/startup/"+token[1]);
    if(!response.ok) throw Error("Project unavailable. Reopen the saved case.");
    populate(await response.json());
    message("Opened a project copy. Save your changes as a new case.");
  }catch(e){fail(e);}
  finally{busy(false);}
}
openProject();
