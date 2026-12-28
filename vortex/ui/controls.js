// Preserve inherited settings as omitted keys, so sweeps and trims stay linked.
const $=id=>document.getElementById(id);
const num=id=>$(id).valueAsNumber;
const fmt=x=>Number.isFinite(x)?x.toFixed(1):"—";
let saved=null;

export function stationsText(rows){
  return rows.map(([r,chord,twist])=>[r,Number((1000*chord).toPrecision(14)),twist].join(", ")).join("\n");
}

export function refresh(){
  const rpm=num("rpm"), blades=num("blade_count"), radius=num("radius")/1000;
  const mode=$("speedMode").value;
  const dual=$("dual").checked;
  const pair=$("trimControl").value==="both_collectives";
  const allowed=dual && Number($("spin").value)===-1;
  $("trimSingle").hidden=$("trimSingle").disabled=pair;
  $("trimPair").hidden=$("trimPair").disabled=!pair;
  $("trimRun").disabled=pair && !allowed;
  $("trimHint").textContent=allowed?"Sets independent pitches at fixed speeds. Torque is signed about +Z.":
    "Enable a counter-rotating pair to balance thrust and torque.";
  $("trimHint").classList.toggle("warn",!allowed);
  $("second").disabled=$("second").hidden=!dual;
  $("wakeConfig").disabled=$("wakeConfig").hidden=!$("filaments").checked;
  $("rpm2").disabled=mode==="linked";
  $("pitch2").disabled=$("matchPitch").checked;
  if(mode==="linked") $("rpm2").value=$("rpm").value;
  if($("matchPitch").checked) $("pitch2").value=$("collective_deg").value;
  $("speedLabel").textContent=mode==="ratio"?"R2 / R1":"Speed · rpm";
  const lower=mode==="ratio"?num("rpm2")*rpm:num("rpm2");
  const b2=$("blades2").value?num("blades2"):blades;
  const relative=Math.abs(rpm-Number($("spin").value)*lower)/60;
  const tip=Math.PI*radius*rpm/30;
  const mach=Math.hypot(tip,num("axial_m_s"))/num("speed_of_sound_m_s");
  $("kinematics").textContent="Tip "+fmt(tip)+" m/s · M "+(Number.isFinite(mach)?mach.toFixed(3):"—")+
    " · "+fmt(rpm*blades/60)+" Hz passage";
  $("pairInfo").textContent="R2 "+fmt(lower)+" rpm · "+fmt(num("gap")*radius*1000)+
    " mm spacing · "+fmt(relative*b2)+" Hz encounter at R1";
  const minimum=dual?Math.max(24,Math.ceil(24*lower/rpm),Math.ceil(240*relative*Math.max(blades,b2)/rpm)):24;
  $("timing").textContent=fmt(60000/rpm/num("wakeSteps"))+" ms per step · "+
    (Number.isFinite(minimum)?minimum:"—")+" minimum steps per turn";
  $("timing").classList.toggle("warn",minimum>num("wakeSteps"));
}

export function loadControls(data){
  saved=data.secondary||null;
  $("spin1").value=String(data.rotation??1);
  $("phase1").value=data.phase_deg??0;
  $("dual").checked=!!saved && saved.enabled!==false;
  $("gap").value=saved?.spacing_R??.35;
  $("phase").value=saved?.phase_deg??0;
  $("spin").value=String(saved?.rotation==null?-1:saved.rotation*Number($("spin1").value));
  $("speedMode").value=saved?.rpm_ratio!=null?"ratio":saved?.rpm!=null?"fixed":"linked";
  $("rpm2").value=saved?.rpm_ratio??saved?.rpm??data.rpm;
  $("matchPitch").checked=saved?.collective_deg==null;
  $("pitch2").value=saved?.collective_deg??data.collective_deg;
  $("blades2").value=saved?.blade_count??"";
  $("root2").value=saved?.root_cutout??"";
  $("sections2").value=stationsText(saved?.sections||[]);
  $("filaments").checked=data.wake_enabled??true;
  $("wakeSteps").value=data.wake_steps_per_rev??72;
  $("wakeTurns").value=data.wake_revolutions??4;
  $("core").value=data.wake_core_R??.04;
  refresh();
}

export function readControls(){
  const rotation=Number($("spin1").value);
  const controls={rotation,phase_deg:num("phase1"),secondary:null,wake_enabled:$("filaments").checked,
    wake_steps_per_rev:num("wakeSteps"),wake_revolutions:num("wakeTurns"),wake_core_R:num("core")};
  if(!$("dual").checked) return controls;
  const s={enabled:true,spacing_R:num("gap"),rotation:rotation*Number($("spin").value),phase_deg:num("phase")};
  // An explicit lower polar override belongs to the loaded case.
  for(const key of ["polar","polar_grid","zero_lift_deg"]) if(saved && Object.hasOwn(saved,key)) s[key]=saved[key];
  if($("speedMode").value==="ratio") s.rpm_ratio=num("rpm2");
  if($("speedMode").value==="fixed") s.rpm=num("rpm2");
  if(!$("matchPitch").checked) s.collective_deg=num("pitch2");
  if($("blades2").value!=="") s.blade_count=num("blades2");
  if($("root2").value!=="") s.root_cutout=num("root2");
  const text=$("sections2").value.trim();
  if(text) s.sections=text.split(/\r?\n/).map((row,i)=>{
    const cells=row.split(",");
    if(cells.length!==3 || cells.some(v=>!v.trim() || !Number.isFinite(Number(v)))){
      throw new Error("Lower station "+(i+1)+" needs r/R, chord in mm and twist in degrees.");
    }
    return [Number(cells[0]),Number(cells[1])/1000,Number(cells[2])];
  });
  controls.secondary=s;
  return controls;
}

export function trimSettings(){
  if($("trimControl").value==="both_collectives"){
    return {control:"both_collectives",thrust_N:num("trimThrust"),thrust_tol_N:num("trimThrustTol"),
      torque_Nm:num("trimTorque"),torque_tol_Nm:num("trimTorqueTol"),r1_low:num("trimMin1"),
      r1_high:num("trimMax1"),r2_low:num("trimMin2"),r2_high:num("trimMax2")};
  }
  return {control:$("trimControl").value,metric:$("trimMetric").value,target:num("trimTarget"),
    tolerance:num("trimTolerance"),low:num("trimLo"),high:num("trimHi")};
}

$("speedMode").onchange=()=>{
  $("rpm2").value=$("speedMode").value==="ratio"?1:$("rpm").value;
  refresh();
};
$("trimControl").onchange=()=>{
  refresh();
  const k=$("trimControl").value;
  if(k==="both_collectives") return;
  const second=k.startsWith("secondary"),speed=k.endsWith("rpm");
  const lower=$("speedMode").value==="ratio"?num("rpm2")*num("rpm"):num("rpm2");
  const x=speed?(second?lower:num("rpm")):(second?num("pitch2"):num("collective_deg"));
  $("trimLo").value=speed?Math.round(.8*x):Math.max(0,x-4);
  $("trimHi").value=speed?Math.round(1.2*x):x+6;
};
$("trimMetric").onchange=()=>{
  const torque=$("trimMetric").value==="torque_Nm";
  $("trimTarget").value=torque?0:500;
  $("trimTolerance").value=torque ? .1 : 1;
};
