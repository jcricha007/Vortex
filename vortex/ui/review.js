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

export function setupResults(active,save){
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
