const $=id=>document.getElementById(id);
const fmt=x=>Number(x.toPrecision(5)).toString();
const theme=key=>getComputedStyle(document.documentElement).getPropertyValue("--"+key);

export function readMotion(){
  const model={inflow:$("flightInflow").value||"uniform"};
  model.hinge_m=$("hingeRadius").valueAsNumber/1000;
  model.harmonics=$("flapOrder").valueAsNumber;
  if(!Number.isInteger(model.harmonics)||model.harmonics<1||model.harmonics>4) throw new Error("Choose 1–4 flap harmonics.");
  if(!(model.hinge_m>=0)) throw new Error("Enter a nonnegative hinge radius.");
  if($("flapMode").value==="hinge"){
    model.inertia_kg_m2=$("flapInertia").valueAsNumber;
    if(!(model.inertia_kg_m2>0)) throw new Error("Enter per-blade flap inertia in kg m².");
    if(model.hinge_m>0){
      model.first_moment_kg_m=$("flapFirst").valueAsNumber;
      if(!(model.first_moment_kg_m>0)) throw new Error("Enter the blade first mass moment about the hinge.");
    }
  }else if($("flapMode").value==="prescribed"){
    model.flap_deg=["flapCone","flapCos","flapSin"].map(id=>$(id).valueAsNumber);
    const extra=$("flapHigher").value.trim();
    if(extra) model.flap_deg.push(...extra.split(/[,\s]+/).map(v=>v?Number(v):NaN));
    if(model.flap_deg.length!==1+2*model.harmonics) throw new Error("Enter one cosine and sine pair per harmonic.");
    if(!model.flap_deg.every(Number.isFinite)) throw new Error("Enter all three flap angles.");
  }
  return model;
}

export function setupFlight(api){
  const panel=$("flightPanel"),chart=$("flightPlot"),probe=$("flightProbe");
  let rows=[];
  function draw(){
    if(panel.hidden || !rows.length) return;
    const i=probe.valueAsNumber,r=rows[i];
    const {width:w,height:h}=chart.getBoundingClientRect(),d=window.devicePixelRatio||1;
    chart.width=Math.round(w*d);chart.height=Math.round(h*d);
    const c=chart.getContext("2d");
    c.scale(d,d);c.font="11px Consolas,monospace";c.textAlign="right";
    const t=rows.map(r=>r.thrust_N);
    let low=Math.min(...t),high=Math.max(...t);
    const pad=.08*(high-low || Math.max(1,Math.abs(low)));
    low-=pad;high+=pad;
    const x=k=>73+(w-98)*k/t.length,y=v=>10+(high-v)/(high-low)*(h-39);
    for(let j=0;j<=4;j++){
      const v=low+(high-low)*j/4;
      c.fillStyle=theme("dim");c.strokeStyle=theme("line");
      c.fillText(fmt(v)+" N",68,y(v)+4);
      c.fillText(j*90+"°",x(t.length*j/4)+9,h-8);
      c.beginPath();c.moveTo(x(0),y(v));c.lineTo(x(t.length),y(v));c.stroke();
    }
    c.strokeStyle=theme("main");c.lineWidth=1.8;c.beginPath();
    [...t,t[0]].forEach((v,k)=>c.lineTo(x(k),y(v)));c.stroke();
    c.fillStyle=theme("warm");c.beginPath();c.arc(x(i),y(r.thrust_N),4,0,2*Math.PI);c.fill();
    $("flightReadout").textContent="Blade 1 at "+fmt(r.azimuth_deg)+"° · "+fmt(r.thrust_N)+
      " N · Root flap "+fmt(r.root_flap_Nm)+" N m · Edge "+fmt(r.root_edge_Nm)+" N m"+
      " · Cyclic "+fmt(r.cyclic_deg)+"° · Flap "+fmt(r.flap_deg)+"° · Tip inflow "+
      fmt(r.tip_induced_m_s)+" m/s"+(r.limited?" · Polar limit":"");
  }
  probe.oninput=draw;
  new ResizeObserver(draw).observe(chart);
  $("flightClose").onclick=()=>{panel.hidden=true;};
  $("flightSetup").oninput=()=>{panel.hidden=true;};
  $("flapMode").onchange=()=>{
    const hinged=$("flapMode").value==="hinge";
    $("flapInputs").hidden=$("flapMode").value!=="prescribed";
    $("hingeInputs").hidden=!hinged;
    $("flightTrim").disabled=hinged;
    if(hinged) $("flightTrim").checked=false;
  };
  $("flightRun").onclick=async()=>{
    if(api.active()) return;
    api.busy(true);panel.hidden=true;
    try{
      const height=$("flightHeight").value.trim();
      const {report,csv}=await api.parse("/flight",{case:api.readCase(),speed_m_s:$("flightSpeed").valueAsNumber,
        height_R:height===""?null:Number(height),samples:$("flightSteps").valueAsNumber,motion:readMotion(),
        cos_deg:$("flightCos").valueAsNumber,sin_deg:$("flightSin").valueAsNumber,trim:$("flightTrim").checked});
      const s=report.summary;
      rows=report.azimuth;
      $("flightTitle").textContent=report.case.name+" · "+report.speed_m_s+" m/s in plane · "+
        (report.height_R===null?"Free air":report.height_R+" R clearance")+" · μ "+fmt(s.advance_ratio)+
        " · "+report.motion.inflow+" inflow · Tip "+fmt(s.tip_induced_min_m_s)+" to "+fmt(s.tip_induced_max_m_s)+
        " m/s · Flap (cone, cos/sin pairs) "+s.flap_deg.map(fmt).join(", ")+"°";
      const controls=report.controls;
      $("flightControls").textContent=(controls.trimmed?"Trimmed":"Manual")+" cyclic · Cos "+
        fmt(controls.cos_deg)+"° · Sin "+fmt(controls.sin_deg)+"° · Amplitude "+fmt(controls.amplitude_deg)+
        "° of "+fmt(controls.limit_deg)+"° · Collective "+fmt(report.case.collective_deg)+"°";
      const conditions=[["Rigid axial reference",report.free_air_axial]];
      if(report.zero_cyclic) conditions.push(["Zero cyclic",report.zero_cyclic]);
      conditions.push([controls.trimmed?"Trimmed":"Selected",s]);
      $("flightRows").replaceChildren(...conditions.map(([text,a])=>{
        const tr=document.createElement("tr");tr.insertCell().textContent=text;
        for(const n of [a.thrust_N,a.shaft_power_W,a.induced_m_s,a.torque_Nm,a.Mx_Nm,a.My_Nm,a.advancing_tip_mach]){
          tr.insertCell().textContent=fmt(n);
        }
        return tr;
      }));
      $("flightWarnings").textContent=[...new Set([...report.warnings,...report.reference_warnings])].join(" ");
      $("flightCSV").onclick=()=>api.download("azimuth.csv",new Blob([csv],{type:"text/csv"}));
      $("flightJSON").onclick=()=>api.download("flight.json",new Blob([JSON.stringify(report,null,2)+"\n"],{type:"application/json"}));
      probe.max=rows.length-1;probe.value=0;panel.hidden=false;draw();
      api.message("Forward flight comparison ready. The 3D field remains axial.");
    }catch(e){api.fail(e);}
    finally{api.busy(false);}
  };
}
