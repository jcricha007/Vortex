const $=id=>document.getElementById(id);
const fmt=x=>Number(x.toPrecision(6)).toString();

function list(text){
  return text.split(",").map(v=>{
    if(!v.trim()||!Number.isFinite(Number(v))) throw new Error("Fill each field with a number.");
    return Number(v);
  });
}

function settings(){
  const conditions=$("schedulePoints").value.trim().split(/\r?\n/).map(line=>{
    const values=list(line);
    if(values.length!==4) throw new Error("Enter speed, density, thrust and duration on each line.");
    const [axial_m_s,density_kg_m3,thrust_N,duration_s]=values;
    return {axial_m_s,density_kg_m3,thrust_N,duration_s};
  });
  const plan={conditions,rpms:list($("scheduleRPM").value),
    collective_deg:[$("schLow").valueAsNumber,$("schHigh").valueAsNumber],
    tolerance_N:$("schTol").valueAsNumber,power_pct:$("schPct").valueAsNumber,
    thrust_pct:$("schThrust").valueAsNumber};
  for(const [id,key] of Object.entries({schGrid:"verify_cells_per_radius",schStep:"max_pitch_step_deg",
    schRPMstep:"max_rpm_step",schPower:"max_power_W",schTorque:"max_abs_torque_Nm",schMach:"max_tip_mach"})){
    if($(id).value.trim()) plan[key]=$(id).valueAsNumber;
  }
  return plan;
}

export function setupSchedule(api){
  const panel=$("schedulePanel"),status=$("scheduleStatus"),rows=$("scheduleRows");
  $("scheduleClose").onclick=$("scheduleSetup").oninput=()=>{panel.hidden=true;};
  function save(id,name,data,type="text/csv"){
    $(id).disabled=!data;
    $(id).onclick=()=>api.download(name,new Blob([data],{type}));
  }
  function render({report,controls,csv}){
    const selected=report.selected;
    if(!selected.length){
      const bad=report.verification.concat(report.rows).find(r=>r.status!=="eligible");
      status.textContent=report.reason+(bad?" · "+(bad.reason||bad.status):"")+" · See Trials CSV.";
    }else{
      const warnings=[...new Set(selected.map(r=>r.warnings).filter(Boolean))];
      status.textContent=fmt(report.energy_Wh)+" Wh shaft · "+fmt(report.upper_Wh)+" Wh upper · "+
        selected[0].cells_per_radius+" cells/R · "+(report.verification.length?"Pitch re-trimmed on finer grid. ":"Search grid only. ")+warnings.join(" ");
    }
    for(const r of selected){
      const tr=document.createElement("tr");
      for(const x of [r.condition,r.axial_m_s,r.density_kg_m3,r.duration_s,r.rpm,r.collective_deg,
                      r.thrust_lower_N,r.power_upper_W,r.upper_Wh]) tr.insertCell().textContent=fmt(x);
      const use=document.createElement("button");
      use.textContent="Load";use.type="button";
      use.onclick=()=>{
        if(api.active()) return;
        const {rpm,collective_deg,axial_m_s,density_kg_m3,cells_per_radius}=r;
        api.populate({...report.case,rpm,collective_deg,axial_m_s,density_kg_m3,cells_per_radius,wake_enabled:false});
      };
      tr.insertCell().append(use);rows.append(tr);
    }
    save("scheduleCSV","controls.csv",controls);
    save("scheduleTrials","trials.csv",csv);
    save("scheduleJSON","schedule.json",JSON.stringify(report,null,2)+"\n","application/json");
  }
  $("scheduleRun").onclick=async()=>{
    if(api.active()) return;
    api.start();
    panel.hidden=false;rows.replaceChildren();
    for(const id of ["scheduleCSV","scheduleTrials","scheduleJSON"]) $(id).disabled=true;
    let done=false;
    try{
      const plan=settings();
      status.textContent="Checking control ranges…";
      await api.stream("/schedule",{case:api.readCase(),plan},event=>{
        if(event.report){render(event);done=true;return;}
        status.textContent=(event.verification?"Verifying ":"Trimming ")+event.condition+"/"+plan.conditions.length+
          " · "+event.rpm+" rpm · Iteration "+event.iteration+" · Step "+event.step;
      });
      if(!done) throw new Error("Incomplete control schedule.");
      api.message("Schedule study finished.");
    }catch(error){status.textContent=error.message;api.fail(error);}
    finally{api.finish();}
  };
}
