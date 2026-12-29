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

function variants(){
  const variants=$("schVariants").value.trim().split(/\r?\n/).map(line=>{
    const fields=line.split(",");
    if(fields.length<3||fields.length>5) throw new Error("Enter chord scales and twist, optionally blade count and airfoil.");
    const [root_chord_scale,tip_chord_scale,tip_twist_deg,blade_count]=list(fields.slice(0,4).join(","));
    return {root_chord_scale,tip_chord_scale,tip_twist_deg,blade_count,airfoil:fields[4]?.trim()};
  });
  const beam={young_pa:$("schE").valueAsNumber*1e9,density_kg_m3:$("schRho").valueAsNumber};
  for(const [id,key,scale] of [["schMass","max_blade_mass_kg",.001],["schDefl","max_deflection_m",.001],
      ["schStress","max_normal_pa",1e6],["schMoment","max_grip_moment_nm",1]]){
    if($(id).value.trim()) beam[key]=$(id).valueAsNumber*scale;
  }
  if($("schFlap").value.trim()||$("schEdge").value.trim()){
    beam.grip_Nm_rad=[$("schFlap").valueAsNumber,$("schEdge").valueAsNumber];
  }
  const design={beam,variants};
  if($("schAirfoils").value.trim()) design.airfoils=JSON.parse($("schAirfoils").value);
  if($("schRotorMass").value.trim()) design.max_rotor_mass_kg=$("schRotorMass").valueAsNumber*.001;
  if(!$("elasticCheck").checked) return design;
  const elastic={axis_xc:$("elasticAxis").valueAsNumber,reference_chord_m:$("elasticChord").valueAsNumber*.001,
    reference_GJ_Nm2:$("elasticRigidity").valueAsNumber,max_twist_deg:$("elasticLimit").valueAsNumber};
  if(!Object.values(elastic).every(Number.isFinite)) throw new Error("Fill all torsion settings.");
  return {...design,elastic};
}

export function setupSchedule(api){
  const panel=$("schedulePanel"),status=$("scheduleStatus"),rows=$("scheduleRows");
  $("scheduleClose").onclick=$("scheduleSetup").oninput=()=>{panel.hidden=true;};
  $("schDesign").onchange=()=>{$("schDesignInputs").hidden=!$("schDesign").checked;};
  $("driveCheck").onchange=()=>{$("driveInputs").hidden=!$("driveCheck").checked;};
  $("elasticCheck").onchange=()=>{$("elasticInputs").hidden=!$("elasticCheck").checked;};
  function save(id,name,data,type="text/csv"){
    $(id).disabled=!data;
    $(id).onclick=()=>api.download(name,new Blob([data],{type}));
  }
  function render({report,controls,csv,design_csv,transient,drive_csv,transient_error}){
    if(transient||transient_error){
      $("driveStatus").hidden=false;
      $("driveStatus").textContent=transient_error?"Response unavailable · "+transient_error:
        "Uniform inflow replay · "+fmt(transient.drive_Wh)+" Wh drive · "+fmt(transient.saturated_s)+
        " s torque limited · "+fmt(transient.deficit_Ns)+" N s thrust deficit · "+
        fmt(Math.min(...transient.segments.map(s=>s.min_thrust_N)))+" N minimum · "+transient.warnings.join(" ");
      if(drive_csv){
        $("driveCSV").hidden=false;
        save("driveCSV","response.csv",drive_csv);
        report.transient=transient;
      }
    }
    const schedule=design_csv?(report.best?report.studies[report.best-1]:null):report;
    const selected=schedule?.selected||[];
    if(design_csv){
      $("schDesignTable").hidden=$("schDesignCSV").hidden=false;
      save("schDesignCSV","designs.csv",design_csv);
      for(const r of report.rows){
        const tr=document.createElement("tr");
        for(const [v,scale] of [[r.design,1],[r.root_chord_scale,1],[r.tip_chord_scale,1],[r.tip_twist_deg,1],[r.blade_count,1],[r.airfoil,1],[r.rotor_mass_kg,1000],
              [r.blade_mass_kg,1000],[r.deflection_m,1000],[r.peak_normal_pa,1e-6],[r.peak_twist_deg,1],[r.upper_Wh,1]]){
          tr.insertCell().textContent=v==null?"–":typeof v==="string"?v:fmt(v*scale);
        }
        tr.insertCell().textContent=r.design===report.best?"Selected":r.reason||(r.pareto?"Pareto":"Eligible");
        if(r.design===report.best) tr.className="winner";
        $("schDesignRows").append(tr);
      }
    }
    if(!selected.length){
      const bad=schedule?.verification.concat(schedule.rows).find(r=>r.status!=="eligible");
      status.textContent=(schedule?.reason||"No feasible design")+(bad?" · "+(bad.reason||bad.status):"")+" · See report.";
    }else{
      const warnings=[...new Set(selected.map(r=>r.warnings).filter(Boolean))];
      status.textContent=fmt(schedule.energy_Wh)+" Wh shaft · "+fmt(schedule.upper_Wh)+" Wh upper · "+
        selected[0].cells_per_radius+" cells/R · "+(schedule.verification.length?"Pitch re-trimmed on finer grid. ":"Search grid only. ")+warnings.join(" ");
    }
    for(const r of selected){
      const tr=document.createElement("tr");
      for(const x of [r.condition,r.axial_m_s,r.density_kg_m3,r.duration_s,r.rpm,r.collective_deg,
                      r.thrust_lower_N,r.power_upper_W,r.upper_Wh]) tr.insertCell().textContent=fmt(x);
      const use=document.createElement("button");
      use.textContent=schedule.elastic?"Load rigid case":"Load";use.type="button";
      use.onclick=()=>{
        if(api.active()) return;
        const {rpm,collective_deg,axial_m_s,density_kg_m3,cells_per_radius}=r;
        api.populate({...schedule.case,rpm,collective_deg,axial_m_s,density_kg_m3,cells_per_radius,wake_enabled:false});
      };
      tr.insertCell().append(use);rows.append(tr);
    }
    save("scheduleCSV","controls.csv",controls);
    save("scheduleTrials","trials.csv",csv);
    save("scheduleJSON",design_csv?"design.json":"schedule.json",JSON.stringify(report,null,2)+"\n","application/json");
  }
  $("scheduleRun").onclick=async()=>{
    if(api.active()) return;
    api.start();
    panel.hidden=false;rows.replaceChildren();
    $("driveStatus").hidden=$("driveCSV").hidden=true;
    $("schDesignRows").replaceChildren();
    $("schDesignCSV").hidden=$("schDesignTable").hidden=true;
    for(const id of ["scheduleCSV","scheduleTrials","scheduleJSON"]) $(id).disabled=true;
    let done=false;
    try{
      const plan=settings();
      status.textContent="Checking control ranges…";
      const request={case:api.readCase(),plan};
      if($("driveCheck").checked) request.drive={inertia_kg_m2:$("driveI").valueAsNumber,
        rpm_rate_s:$("driveRPM").valueAsNumber,pitch_rate_deg_s:$("drivePitch").valueAsNumber,
        rpm_tau_s:$("driveLag").valueAsNumber,pitch_tau_s:$("drivePitchLag").valueAsNumber,
        drive_Nm:$("driveQ").valueAsNumber,brake_Nm:$("driveBrake").valueAsNumber,step_s:$("driveDt").valueAsNumber};
      if($("schDesign").checked) request.designs=variants();
      if(request.designs?.elastic&&request.drive) throw new Error("Choose a rigid schedule for drive replay or turn off replay.");
      await api.stream("/schedule",request,event=>{
        if(event.report){render(event);done=true;return;}
        status.textContent=(event.design?"Design "+event.design+" · ":"")+
          (event.verification?"Verifying ":"Trimming ")+event.condition+"/"+plan.conditions.length+
          " · "+event.rpm+" rpm · Iteration "+event.iteration+" · Step "+event.step;
      });
      if(!done) throw new Error("Incomplete control schedule.");
      api.message("Schedule study finished.");
    }catch(error){status.textContent=error.message;api.fail(error);}
    finally{api.finish();}
  };
}
