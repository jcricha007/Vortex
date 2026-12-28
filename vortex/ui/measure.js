import {readMotion} from "./flight.js";
const $=id=>document.getElementById(id);
const fmt=x=>Number.isFinite(x)?Number(x.toPrecision(6)).toString():"–";

export function setupMeasurements(api){
  const panel=$("measurementPanel");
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
