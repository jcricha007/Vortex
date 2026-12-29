import {readMotion} from "./flight.js";
const $=id=>document.getElementById(id);
const fmt=x=>Number.isFinite(x)?Number(x.toPrecision(6)).toString():"–";

export function setupMeasurements(api){
  const panel=$("measurementPanel");
  const interaction=$("interactionPanel");
  $("closeInteraction").onclick=()=>{interaction.hidden=true;};
  function showInteraction({report,csv,profiles}){
    const pct=x=>Number.isFinite(x)?x.toFixed(2)+"%":"–";
    const eligible=report.rows.filter(r=>r.status==="eligible").length;
    const reference=report.rows.find(r=>r.upper_measured_CT!=null);
    $("interactionNote").textContent=report.case.name+" · "+eligible+" of "+report.rows.length+
      " settings eligible · "+report.solves+" solves · Ratios use summed isolated loads at fixed controls."+
      (reference?" Measured CT at the reference gap · "+reference.upper_measured_CT+" upper, "+
      reference.lower_measured_CT+" lower.":"");
    $("interactionRows").replaceChildren(...report.rows.map(r=>{
      const tr=document.createElement("tr");
      tr.title=r.reason||r.warnings;
      for(const value of [r.spacing_R,r.relative_rotation<0?"Counter":"Co",r.thrust_N,r.power_W,
        r.net_torque_Nm,r.upper_share==null?"–":pct(100*r.upper_share),r.thrust_ratio,r.power_ratio,
        r.upper_CT,r.lower_CT,pct(r.upper_error_pct),pct(r.lower_error_pct),r.status]){
        tr.insertCell().textContent=typeof value==="string"?value:fmt(value);
      }
      return tr;
    }));
    $("interactionNote").textContent+=" Minimum travel "+report.min_travel_R+" R.";
    if(report.seed_cells){
      const used=report.trials.filter(t=>t.initialization?.used).length;
      $("interactionNote").textContent+=" Used "+used+" of "+report.coarse_solves+
        " starts at "+report.seed_cells+" cells/R.";
      const passed=report.trials.filter(t=>t.start_check?.passed).length;
      $("interactionNote").textContent+=report.start_tolerance_pct?
        " "+passed+" of "+report.trials.length+" matched uniform starts within "+report.start_tolerance_pct+"%.":
        " Start sensitivity unchecked.";
    }
    const notes=report.rows.flatMap(r=>[r.reason,...r.warnings.split(" | ")]).filter(Boolean);
    for(const t of report.trials||[]){
      if(t.status!=="unsettled"||!t.history.length)continue;
      const a=t.history.at(-1);
      const label=t.role==="pair"?"Pair at "+fmt(t.spacing_R)+" R":"Isolated "+t.role;
      notes.push(label+" reached step "+a.step+" with load change "+fmt(a.load_change)+
        " and field change "+fmt(a.field_change)+(a.field_component?
        " in "+a.field_component+" flow at r/R "+fmt(a.field_r_R)+", z/R "+fmt(a.field_z_R):""));
    }
    $("interactionWarnings").textContent=[...new Set(notes)].join(" · ");
    $("interactionCSV").onclick=()=>api.download("interaction.csv",new Blob([csv],{type:"text/csv"}));
    $("interactionProfiles").disabled=!profiles;
    $("interactionProfiles").onclick=()=>api.download("radial.csv",new Blob([profiles],{type:"text/csv"}));
    $("interactionSave").onclick=()=>api.download("interaction.json",
      new Blob([JSON.stringify(report,null,2)+"\n"],{type:"application/json"}));
    interaction.hidden=false;
    interaction.scrollIntoView({block:"nearest"});
    api.message(eligible+" of "+report.rows.length+" coaxial settings eligible.");
  }
  $("runInteraction").onclick=async()=>{
    if(api.active()) return;
    api.start();
    interaction.hidden=true;
    try{
      const text=$("interactionGaps").value.trim();
      const gaps=text?text.split(",").map(x=>Number(x.trim())):null;
      const hands=$("interactionBoth").checked?[-1,1]:null;
      const seed=$("interactionSeed").value;
      const limit=$("interactionTolerance").value;
      await api.stream("/interaction",{case:api.readCase(),gaps,hands,seed_cells:seed?Number(seed):null,
        start_tolerance_pct:limit?Number(limit):null,min_travel_R:Number($("interactionTravel").value||10)},event=>{
        if(event.report) showInteraction(event);
        else{
          $("progress").max=event.total;
          $("progress").value=event.point-1;
          api.message("Interaction solve "+event.point+" / "+event.total+" · "+event.phase+" grid · step "+event.step);
        }
      });
      if(interaction.hidden) throw new Error("Incomplete interaction comparison.");
    }catch(e){api.fail(e);}
    finally{api.finish();}
  };
  function render({report,csv}){
    const flight=report.schema==="vortex.forward/1";
    const shaft=report.schema==="vortex.shaft/1";
    const sensitivity=flight && report.control_error_deg>0;
    $("measurementCorners").hidden=!sensitivity;
    $("measurementBand").textContent=shaft?"Band (lo to hi)":"Band ±";
    $("measurementAxis").textContent=flight?"Speed m/s":shaft?"Axial m/s":"J";
    const stats=Object.entries(report.statistics).map(([q,s])=>
      q+" · "+s.count+" compared · bias "+fmt(s.bias)+" · RMSE "+fmt(s.rmse));
    if(flight){
      stats.push(report.observations?"Fitted motion or inflow · "+Object.keys(report.observations.fits).length+" points":
        report.motion.inertia_kg_m2?"Hinge at "+fmt(report.motion.hinge_m*1000)+" mm · "+fmt(report.motion.inertia_kg_m2)+" kg m²":
        report.motion.flap_deg?"Flap angles "+report.motion.flap_deg.map(fmt).join(", ")+"°":"Rigid");
      const count=status=>report.rows.filter(r=>r.status===status).length;
      stats.push(count("review")+" for review · "+count("failed")+" failed");
      if(sensitivity) stats.push("Pitch ±"+fmt(report.control_error_deg)+"° · range over screened combinations only");
    }
    $("measurementSummary").textContent=[report.case.name,report.source,report.convention,...stats].filter(Boolean).join("  /  ");
    $("measurementRows").replaceChildren(...report.rows.map(r=>{
      const tr=document.createElement("tr");
      const check=r.status!=="compared"||r.within_band==null?r.status:r.within_band?"In band":"Outside band";
      tr.className=r.within_band===false||r.status!=="compared"?"excluded":"";
      tr.title=r.warnings;
      const label=shaft?r.run:r.point==null?r.sample:r.point+(r.azimuth_deg==null?"":" · "+fmt(r.azimuth_deg)+"°");
      for(const cell of [label,r.rpm,r.collective_deg,flight?r.speed_m_s:shaft?r.axial_m_s:r.J,r.quantity,r.measured,r.predicted,r.error,
        r.bias_pct,shaft?fmt(r.lower)+" to "+fmt(r.upper):r.uncertainty,check]) tr.insertCell().textContent=typeof cell==="string"?cell:fmt(cell);
      if(sensitivity){
        const cell=tr.insertCell();
        cell.textContent=r.status!=="compared"?"Skipped":r.corner_count===0?"0/8 eligible":
          fmt(r.corner_min)+" to "+fmt(r.corner_max)+" · "+r.corner_count+"/8";
      }
      return tr;
    }));
    $("measurementWarnings").textContent=[...new Set(report.rows.map(r=>r.warnings).filter(Boolean))].join(" · ");
    $("saveResiduals").onclick=()=>api.download("residuals.csv",new Blob([csv],{type:"text/csv"}));
    $("saveComparison").onclick=()=>api.download("comparison.json",
      new Blob([JSON.stringify(report,null,2)+"\n"],{type:"application/json"}));
    panel.hidden=false;
  }
  async function compare(file,propeller=false,forward=false,shaft=false){
    if(api.active()) return;
    api.start();
    try{
      if(file?.size>4000000) throw new Error("Measurement CSV exceeds 4 MB.");
      const request=file?{source:file.name,text:await file.text()}:{benchmark:true};
      if(forward){
        request.forward=true;
        request.motion=readMotion();
        const observations=$("flightObservations").files?.[0];
        if(observations){
          if(observations.size>500000) throw new Error("Choose a motion CSV under 500 kB.");
          request.observations=await observations.text();
        }
        const control=$("flightControlError");
        if(!control.reportValidity()) return;
        if(control.value!=="") request.control_error_deg=control.valueAsNumber;
      }
      if(shaft) request.shaft=true;
      if(propeller){
        request.propeller=true;
        request.rpm=$("propRPM").value.trim() ? $("propRPM").valueAsNumber : null;
      }
      let done=false;
      panel.hidden=true;
      await api.stream("/measure",{...request,case:api.readCase()},event=>{
        if(event.report){
          render(event);done=true;
          const count=event.report.rows.filter(r=>r.status==="compared").length;
          api.message(count+" of "+event.report.rows.length+" measurements compared.");
        }else{
          $("progress").max=event.total;
          $("progress").value=event.point-1;
          api.message("Measurement "+event.point+" / "+event.total+" · step "+event.step);
        }
      });
      if(!done) throw new Error("Incomplete measurement comparison.");
    }catch(e){api.fail(e);}
    finally{api.finish();}
  }
  $("compareHover").onclick=()=>compare();
  $("compareRobin").onclick=()=>compare(null,false,true);
  $("compareFlight").onclick=()=>$("flightFile").click();
  $("flightFile").onchange=async()=>{
    const file=$("flightFile").files[0];
    if(file) await compare(file,false,true);
    $("flightFile").value="";
  };
  $("shaftCompare").onclick=()=>$("shaftFile").click();
  $("shaftFile").onchange=async()=>{
    const file=$("shaftFile").files[0];
    if(file) await compare(file,false,false,true);
    $("shaftFile").value="";
  };
  $("compareFile").onclick=()=>$("measurementFile").click();
  $("measurementFile").onchange=async()=>{
    const file=$("measurementFile").files[0];
    if(file) await compare(file);
    $("measurementFile").value="";
  };
  $("closeMeasurements").onclick=()=>{panel.hidden=true;};
  $("propCompare").onclick=()=>$("propTable").click();
  $("propTable").onchange=async()=>{
    const file=$("propTable").files[0];
    if(file) await compare(file,true);
    $("propTable").value="";
  };
  $("propLoad").onclick=()=>$("propGeometry").click();
  $("propGeometry").onchange=async()=>{
    const file=$("propGeometry").files[0];
    if(!file||api.active()) return;
    api.busy(true);
    try{
      if(file.size>500000) throw new Error("Geometry table exceeds 500 kB.");
      const data=await api.parse("/prop-geometry",{text:await file.text(),name:file.name,
        diameter_m:$("propDiameter").valueAsNumber/1000,blades:$("propBlades").valueAsNumber});
      api.populate(data.case);panel.hidden=true;
      api.message(file.name.toLowerCase().endsWith(".pe0")?
        "APC geometry loaded with LE–TE twist and hub transition. Supply section data before scoring.":
        "Propeller loaded. Review air properties and section data before comparing.");
    }catch(e){api.fail(e);}
    finally{api.busy(false);$("propGeometry").value="";}
  };
}
