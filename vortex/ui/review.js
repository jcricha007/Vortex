const $ = id=>document.getElementById(id);
const fields=["chord_m","pitch_deg","axial_m_s","swirl_m_s","dT_dr_N_m","Re"];
const fmt = v=>Number.isFinite(v)?Number(v.toPrecision(5)).toString():"—";
const colors=["#28af9c","#df9848","#699fec","#ca7cba"];

export function capture(result){
  if(!result?.summary.converged || !result.blade_loads?.inputs_sha256)
    throw Error("Run a converged solution before pinning it.");
  const c=result.case;
  return {schema:"vortex.review/1",name:c.name,radius_m:c.radius_m,blade_count:c.blade_count,
    rpm:c.rpm,collective_deg:c.collective_deg,axial_m_s:c.axial_m_s,
    summary:result.summary,warnings:result.warnings,inputs_sha256:result.blade_loads.inputs_sha256,
    stages:result.stages.map(({rpm,blade_count,rings})=>({rpm,blade_count,
      rings:Object.fromEntries(["r_over_R",...fields].map(k=>[k,rings[k]]))}))};
}

export function checkReview(r){
  const s=r?.summary;
  if(r?.schema!=="vortex.review/1"||typeof r.name!=="string"||!Array.isArray(r.stages)||
     ![1,2].includes(r.stages.length)||s?.converged!==true||!Array.isArray(r.warnings)||
     !r.warnings.every(x=>typeof x==="string")||
     ![r.radius_m,r.rpm,r.blade_count,r.collective_deg,r.axial_m_s,s.thrust_N,s.torque_Nm,s.shaft_power_W].every(Number.isFinite))
    throw Error("Choose a converged Vortex review JSON.");
  const keys=["case.json","summary.json","rings.csv"];
  if(r.stages.length===2) keys.push("rings-2.csv");
  if(!keys.every(k=>/^[0-9a-f]{64}$/.test(r.inputs_sha256?.[k]))) throw Error("Missing run identifiers.");
  for(const stage of r.stages){
    const span=stage.rings?.r_over_R;
    if(!Array.isArray(span)||!span.length||span.length>256||
       !span.every((x,i)=>Number.isFinite(x)&&x>0&&x<=1&&(!i||x>span[i-1]))||
       !fields.every(k=>{
         const a=stage.rings[k];
         return Array.isArray(a)&&a.length===span.length&&a.every(Number.isFinite);
       })) throw Error("Invalid span or missing blade strip data.");
  }
  if(r.solid){
    const v=r.solid;
    if(v.schema!=="vortex.solid-comparison/1"||v.aero_rpm!==r.rpm||r.stages.length!==1||
       Object.keys(v.inputs_sha256||{}).length!==keys.length||
       !keys.every(k=>v.inputs_sha256[k]===r.inputs_sha256[k])||
       (v.warnings!==undefined&&(!Array.isArray(v.warnings)||!v.warnings.every(x=>typeof x==="string")))||
       !Array.isArray(v.rows)||!v.rows.length||v.rows.length>16||
       !v.rows.every(t=>[t.preload_rpm,t.beam_axial_m,t.solid_axial_m,t.beam_tangent_m,t.solid_tangent_m].every(Number.isFinite)))
      throw Error("Solid inputs must match the exact steady run and speed.");
  }
  return r;
}

function plot(items,channel,index){
  const canvas=$("comparePlot"),ctx=canvas.getContext("2d");
  const series=items.map(r=>r.stages[index]?.rings);
  const data=series.flatMap(r=>r?.[channel]||[]);
  ctx.clearRect(0,0,canvas.width,canvas.height);
  if(!data.length) return;
  const lo=Math.min(0,...data),hi=Math.max(0,...data),range=hi-lo||1;
  const y=v=>18+206*(hi-v)/range;
  ctx.lineWidth=1; ctx.font="13px monospace";
  ctx.fillStyle=getComputedStyle(canvas).getPropertyValue("--dim");
  ctx.strokeStyle=getComputedStyle(canvas).getPropertyValue("--line");
  for(let i=0;i<=4;i++){
    const v=hi-range*i/4;
    ctx.beginPath();ctx.moveTo(100,y(v));ctx.lineTo(880,y(v));ctx.stroke();
    ctx.fillText(fmt(v),8,y(v)+4);ctx.fillText(String(i/4),100+i*195-5,246);
  }
  ctx.fillText("r/R",465,262);
  series.forEach((r,i)=>{
    if(!r) return;
    ctx.strokeStyle=colors[i];ctx.lineWidth=2.6;ctx.beginPath();
    r.r_over_R.forEach((x,j)=>ctx[j?"lineTo":"moveTo"](100+780*x,y(r[channel][j])));
    ctx.stroke();
  });
}

function setupHoverMap(){
  const panel=$("hoverMapPanel"), info=$("hoverMapInfo"), detail=$("hoverMapDetail");
  const metric=$("hoverMapMetric"),body=$("hoverMapBody");
  let map=null;
  function validate(m){
    const axis=(a,n)=>Array.isArray(a)&&a.length&&a.length<=n&&
      a.every((v,i)=>Number.isFinite(v)&&(!i||v>a[i-1]));
    if(m?.schema!=="vortex.hover-map/1"||typeof m.name!=="string"||
       !axis(m.speeds,16)||!axis(m.collectives,12)||!Array.isArray(m.rows)||
       m.rows.length!==m.speeds.length*m.collectives.length||m.rows.length>100)
      throw Error("Choose a complete Vortex hover map.");
    const seen=new Set(),poses=new Map();
    for(const r of m.rows){
      const key=[r.rpm,r.collective_deg].join("/");
      const power=r.rotation*r.torque_Nm*r.rpm*Math.PI/30;
      if(!m.speeds.includes(r.rpm)||!m.collectives.includes(r.collective_deg)||seen.has(key)||
         !/^[a-f0-9]{64}$/.test(r.pose)||(poses.has(r.collective_deg)&&poses.get(r.collective_deg)!==r.pose)||
         !["eligible","review","unsettled","failed"].includes(r.status)||
         !Number.isInteger(r.queries)||r.queries<1||!Number.isInteger(r.covered)||r.covered>r.queries||r.covered<0||
         ![r.min_Re,r.max_Re].every(Number.isFinite)||r.min_Re<=0||r.min_Re>r.max_Re||
         (m.resolutions!==undefined&&(!Array.isArray(m.resolutions)||m.resolutions.length<2||
           !Array.isArray(r.resolution_status)||r.resolution_status.length!==m.resolutions.length||
           (r.status==="eligible"&&(!r.resolution_status.every(s=>s==="eligible")||
             ![r.thrust_spread_pct,r.power_spread_pct].every(v=>Number.isFinite(v)&&v>=0)))))||
         (r.status==="eligible"&&(r.review_strips!==0||r.covered!==r.queries||
           ![-1,1].includes(r.rotation)||r.rotation!==m.rotation||r.rpm<=0||
           r.reversed_strips||r.limited_strips||r.min_axial_m_s<0||
           Math.abs(power-r.power_W)>Math.max(1e-12,1e-10*r.power_W)||
           Math.abs(r.thrust_per_kW*r.power_W-1000*r.thrust_N)>1e-7*r.thrust_N||
           ![r.thrust_N,r.torque_Nm,r.power_W,r.thrust_per_kW].every(Number.isFinite)||
           r.thrust_N<=0||r.power_W<=0)))
        throw Error("Inconsistent position, pose or eligibility in hover map.");
      poses.set(r.collective_deg,r.pose);seen.add(key);
    }
    if(new Set(poses.values()).size!==poses.size) throw Error("Collectives require separate CAD poses.");
    return m;
  }
  function render(){
    if(!map)return;
    const k=metric.value, valid=map.rows.filter(r=>r.status==="eligible").map(r=>r[k]);
    const lo=Math.min(...valid),hi=Math.max(...valid);
    const head=document.createElement("tr");
    for(const label of ["Pitch / rpm",...map.speeds]){
      const th=document.createElement("th");th.textContent=String(label);head.append(th);
    }
    $("hoverMapHead").replaceChildren(head);body.replaceChildren();
    for(const pitch of map.collectives){
      const tr=document.createElement("tr"),th=document.createElement("th");
      th.textContent=fmt(pitch)+"°";tr.append(th);
      for(const rpm of map.speeds){
        const r=map.rows.find(v=>v.rpm===rpm&&v.collective_deg===pitch);
        const cell=tr.insertCell(),b=document.createElement("button"),ok=r.status==="eligible";
        b.textContent=ok?fmt(r[k]):r.status;
        b.className=ok?"level"+(hi>lo?Math.round(4*(r[k]-lo)/(hi-lo)):2):"excluded";
        b.onclick=()=>{
          const repeats=Array.isArray(map.retries)?map.retries.filter(t=>t?.rpm===rpm&&t.collective_deg===pitch):[];
          detail.textContent=[r.point,rpm+" rpm",fmt(pitch)+"°",r.status,r.reason,
            r.covered+"/"+r.queries+" covered","Re "+fmt(r.min_Re)+"–"+fmt(r.max_Re),
            ...repeats.map(t=>t.cells+" cells/R repeated from "+t.previous_steps+" to "+t.steps+" steps"),
            map.resolutions&&ok?"Thrust range "+fmt(r.thrust_spread_pct)+"%, power range "+fmt(r.power_spread_pct)+"%":"",
            "Pose "+r.pose.slice(0,10)].filter(Boolean).join(" · ");
        };
        cell.append(b);
      }
      body.append(tr);
    }
    panel.hidden=false;
    info.textContent=map.name+" · "+valid.length+"/"+map.rows.length+" eligible · Isolated screening only · "+
      (map.resolutions?"Checked "+map.resolutions.join(" / ")+". Values from first grid.":"Single numerical setting");
    detail.textContent="Darker teal indicates a larger value on this map. Review points are excluded.";
  }
  metric.onchange=render;
  $("hoverMapFile").onchange=async e=>{
    const file=e.target.files[0];if(!file)return;
    panel.hidden=true;map=null;
    try{
      if(file.size>1000000)throw Error("Choose a map below 1 MB.");
      map=validate(JSON.parse(await file.text()));render();
    }catch(error){info.textContent=error.message;}finally{e.target.value="";}
  };
}

export function setupResults(active,save){
  setupHoverMap();
  const dialog=$("resultsDesk"),items=[];
  const note=$("reviewNote");
  const redraw=()=>{
    const index=Number($("reviewStage").value);
    const list=$("reviewRows"),tips=$("tipComparison");
    list.replaceChildren(); tips.replaceChildren();
    items.forEach((r,i)=>{
      const row=document.createElement("tr"),s=r.summary;
      const label=String.fromCharCode(65+i);
      const diff=s.shaft_power_W-items[0].summary.shaft_power_W;
      for(const v of [label,r.name,r.radius_m*1000,r.blade_count,r.rpm,r.collective_deg,r.axial_m_s,
          s.thrust_N,s.torque_Nm,s.shaft_power_W,diff,r.stages[index]?"Shown":"No stage"]){
        row.insertCell().textContent=typeof v==="string"?v:fmt(v);
      }
      const remove=document.createElement("button");remove.textContent="Remove";
      remove.onclick=()=>{items.splice(i,1);redraw();};
      row.insertCell().append(remove);list.append(row);
      for(const t of r.solid?.rows||[]){
        const tr=document.createElement("tr");
        for(const v of [label,t.preload_rpm,t.solid_axial_m*1000,t.beam_axial_m*1000,
            t.solid_tangent_m*1000,t.beam_tangent_m*1000]) tr.insertCell().textContent=typeof v==="string"?v:fmt(v);
        tips.append(tr);
      }
    });
    $("reviewSave").disabled=!items.length;
    $("reviewPin").disabled=!active()?.summary.converged||items.length>=4;
    $("reviewTips").hidden=!tips.children.length;
    $("reviewEmpty").hidden=!!items.length;
    note.textContent=items.map((r,i)=>String.fromCharCode(65+i)+" · "+r.inputs_sha256["summary.json"].slice(0,10)+
      " · "+[...r.warnings,...(r.solid?.warnings||[])].join(" ")).join("\n");
    plot(items,$("reviewChannel").value,index);
  };
  function add(reviews){
    if(!Array.isArray(reviews)||!reviews.length||reviews.length+items.length>4)
      throw Error("Compare up to four solves. Remove a run to make room.");
    items.push(...reviews.map(checkReview));redraw();
  }
  $("reviewOpen").onclick=()=>{redraw();dialog.showModal();};
  $("reviewClose").onclick=()=>dialog.close();
  $("reviewPin").onclick=()=>{
    try{add([capture(active())]);}catch(e){note.textContent=e.message;}
  };
  $("reviewSave").onclick=()=>save("rotor-comparison.json",new Blob([
    JSON.stringify({schema:"vortex.comparison/1",reviews:items},null,2)],{type:"application/json"}));
  $("reviewFile").onchange=async e=>{
    const file=e.target.files[0];if(!file) return;
    try{
      if(file.size>6000000) throw Error("Choose a review below 6 MB.");
      const data=JSON.parse(await file.text());
      add(data.schema==="vortex.comparison/1"?data.reviews:[data]);
    }catch(err){note.textContent=err.message;}finally{e.target.value="";}
  };
  $("reviewStage").onchange=$("reviewChannel").onchange=redraw;
}
