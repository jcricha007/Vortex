// Study reports contain scalars and input definitions. Full fields are solved on demand.
const $=id=>document.getElementById(id);
const names={
  rpm:"R1 rpm", collective_deg:"R1 pitch °", axial_m_s:"Inflow m/s", blade_count:"R1 blades",
  spacing_R:"Spacing R", secondary_rpm:"R2 rpm", rpm_ratio:"R2/R1 speed",
  secondary_collective_deg:"R2 pitch °", secondary_blades:"R2 blades",
  secondary_phase_deg:"R2 phase °", secondary_rotation:"R2 spin ±1",
  cells_per_radius:"Cells/R", domain_scale:"Domain scale",wake_steps_per_rev:"Steps/turn",
  wake_revolutions:"Wake turns", wake_core_R:"Core R"
};
const metrics={thrust_N:"T · N",power_W:"P · W",torque_Nm:"Q · N m",N_per_kW:"N/kW",
  delta_thrust_N:"ΔT · N",delta_power_W:"ΔP · W",T1_N:"T1 · N",T2_N:"T2 · N",
  swing1_N:"R1 range · N",swing2_N:"R2 range · N",
  thrust_rms_N:"T AC RMS · N",torque_rms_Nm:"Q AC RMS · N m",thrust_peak_Hz:"T peak · Hz"};
const number=x=>Number.isFinite(x)?Number(x.toPrecision(6)).toString():"—";
export function values(text){
  const v=text.split(",").map(s=>s.trim()?Number(s):NaN);
  if(!v.every(Number.isFinite)) throw new Error("Use comma-separated numeric values in each study axis.");
  return v;
}
export function planFromInputs(){
  const a=$("axisA").value,b=$("axisB").value;
  if(a===b) throw new Error("Choose distinct variables.");
  const axes={[a]:values($("valuesA").value)};
  if(b) axes[b]=values($("valuesB").value);
  const optional=id=>$(id).value.trim()===""?null:$(id).valueAsNumber;
  return {axes,wake:$("studyWake").checked,min_thrust_N:optional("minT"),
    max_power_W:optional("maxP"),max_abs_torque_Nm:optional("maxQ")};
}

export function setupStudies(api){
  let record=null, csv=null, changes=null;
  const setup=$("studySetup"), panel=$("comparison");
  for(const [id,empty] of [["axisA",false],["axisB",true]]){
    if(empty) $(id).add(new Option("None",""));
    for(const [k,v] of Object.entries(names)) $(id).add(new Option(v,k));
  }
  function count(){
    $("secondValues").hidden=!$("axisB").value;
    try{
      const n=Object.values(planFromInputs().axes).reduce((k,v)=>k*v.length,1);
      $("pointCount").textContent=n+" operating point"+(n===1?"":"s");
    }catch(e){$("pointCount").textContent=e.message;}
  }
  setup.oninput=count;
  count();
  $("studies").onclick=()=>{
    setup.open=true;
    setup.scrollIntoView({block:"center"});
    if(record){panel.hidden=false;chart();}
  };
  $("hideStudy").onclick=()=>{panel.hidden=true;};
  $("exportCSV").onclick=()=>api.download("comparison.csv",new Blob([csv],{type:"text/csv;charset=utf-8"}));
  $("exportChanges").onclick=()=>api.download("sensitivity.csv",new Blob([changes],{type:"text/csv;charset=utf-8"}));
  $("saveStudy").onclick=()=>api.download("study.json",new Blob([JSON.stringify(record,null,2)+"\n"],
    {type:"application/json"}));
  $("loadStudy").onclick=()=>$("planFile").click();
  $("planFile").onchange=async()=>{
    const file=$("planFile").files[0];if(!file||api.active())return;
    api.busy(true);
    try{
      const data=JSON.parse(await file.text());
      if(data?.schema!=="vortex.study/1") throw new Error("Choose a Vortex study.json file.");
      const {plan,case:c}=await api.parse("/study-plan",{case:data.case,plan:data.plan});
      api.populate(c);
      const [a,b]=Object.keys(plan.axes);
      $("axisA").value=a;$("axisB").value=b||"";
      $("valuesA").value=plan.axes[a].join(", ");$("valuesB").value=b?plan.axes[b].join(", "):"";
      $("studyWake").checked=!!plan.wake;
      $("minT").value=plan.min_thrust_N??"";$("maxP").value=plan.max_power_W??"";
      $("maxQ").value=plan.max_abs_torque_Nm??"";
      record=csv=null;panel.hidden=true;count();
      api.message("Inputs restored. Run the study to refresh the comparison.");
    }catch(e){api.fail(e);}
    finally{$("planFile").value="";api.busy(false);}
  };

  function showNote(row){
    const fields=[row.reason,row.warnings].filter(Boolean);
    $("studyNotes").textContent="Point "+row.point+" · "+(fields.join(" · ")||"No screening flags.");
  }
  async function replay(point){
    if(!record||api.active())return;
    api.busy(true);
    try{
      const info=await api.parse("/study-point",{case:record.case,plan:record.plan,point});
      api.populate(info.case);
      panel.hidden=true;
      await api.run();
    }catch(e){api.fail(e);}
    finally{api.busy(false);}
  }
  function differences(){
    const pairs=record.sensitivity;
    $("adjacent").hidden=$("exportChanges").hidden=!pairs.length;
    $("differenceRows").replaceChildren();
    if(!pairs.length) return;
    const columns={change:"Variable",fixed:"Held fixed",points:"Points",status:"Check",
      delta_thrust_N:"ΔT · N",thrust_N_change_pct:"ΔT %",delta_power_W:"ΔP · W",power_W_change_pct:"ΔP %",
      delta_torque_Nm:"ΔQ · N m",delta_mean_CT:"ΔCT",delta_mean_CP:"ΔCP"};
    if(record.plan.wake) Object.assign(columns,{delta_thrust_rms_N:"ΔT AC RMS · N",
      delta_torque_rms_Nm:"ΔQ AC RMS · N m",delta_thrust_peak_Hz:"ΔT peak · Hz"});
    const head=document.createElement("tr");
    for(const name of Object.values(columns)){
      const th=document.createElement("th");th.textContent=name;head.append(th);
    }
    $("differenceHeaders").replaceChildren(head);
    for(const p of pairs){
      const tr=document.createElement("tr");
      const text={change:names[p.axis]+" "+number(p.from_value)+" → "+number(p.to_value),
        fixed:p.fixed_axis?names[p.fixed_axis]+" "+number(p.fixed_value):"–",
        points:"#"+p.from_point+" → #"+p.to_point,status:p.status};
      tr.className=p.status==="compared"?"":"excluded";
      for(const key of Object.keys(columns)) tr.insertCell().textContent=text[key]??number(p[key]);
      $("differenceRows").append(tr);
    }
  }
  function table(){
    differences();
    const axes=Object.keys(record.plan.axes);
    const columns={point:"#",...Object.fromEntries(axes.map(k=>[k,names[k]])),status:"Screen",...metrics};
    if(record.sensitivity.length){delete columns.delta_power_W;delete columns.delta_thrust_N;}
    if(!record.plan.wake){
      for(const key of ["swing1_N","swing2_N","thrust_rms_N","torque_rms_Nm","thrust_peak_Hz"]) delete columns[key];
    }
    if(!record.case.secondary || record.case.secondary.enabled===false){delete columns.T2_N;delete columns.swing2_N;}
    const head=document.createElement("tr");
    for(const label of [...Object.values(columns),"Fields"]){
      const th=document.createElement("th");th.textContent=label;head.append(th);
    }
    $("studyHeaders").replaceChildren(head);
    const rows=record.rows.map(row=>{
      const tr=document.createElement("tr");
      tr.className=row.rank===1?"winner":row.status!=="eligible"?"excluded":"";
      for(const key of Object.keys(columns)){
        const td=document.createElement("td");
        td.textContent=key==="status"?(row.rank?"Rank "+row.rank:row.status):number(row[key]);
        tr.append(td);
      }
      tr.title=row.reason||row.warnings||"";
      tr.onmouseenter=tr.onfocusin=()=>showNote(row);
      const button=document.createElement("button");
      button.textContent="Re-run";button.disabled=row.status==="failed";
      button.onclick=()=>replay(row.point);
      tr.insertCell().append(button);
      return tr;
    });
    $("studyRows").replaceChildren(...rows);
    const best=record.rows.find(r=>r.rank===1);
    const n=record.rows.filter(r=>r.status==="eligible").length;
    const baseline=record.baseline?" · Δ from #"+record.baseline:"";
    const compared=record.sensitivity.filter(p=>p.status==="compared").length;
    const basis=record.plan.wake?"Last-turn means · AC window covers final half, rounded down to whole R1 turns":record.basis;
    const summary=record.sensitivity.length?
      "Numerical sensitivity · "+compared+" of "+record.sensitivity.length+" adjacent pairs compared":
      n+" of "+record.total+" eligible"+baseline+(best?" · Lowest eligible power #"+best.point+" at "+number(best.power_W)+" W":
      " · No eligible point");
    $("studyStatus").textContent=record.case.name+" · "+basis+" · "+summary;
    showNote(best||record.rows[0]);
    $("studyChart").hidden=false;chart();
  }

  function chart(){
    if(!record||panel.hidden) return;
    const canvas=$("operatingMap"), {width:w,height:h}=canvas.getBoundingClientRect();
    if(!w||!h)return;
    const dpi=window.devicePixelRatio||1;canvas.width=w*dpi;canvas.height=h*dpi;
    const ctx=canvas.getContext("2d");ctx.scale(dpi,dpi);
    const theme=name=>getComputedStyle(document.documentElement).getPropertyValue("--"+name);
    ctx.font='12px Consolas,monospace';
    const axes=Object.keys(record.plan.axes);
    const x=record.sensitivity_axes[0]||axes[0],group=axes.find(k=>k!==x),y=$("studyY").value;
    const included=record.rows.filter(r=>Number.isFinite(r[y]) && !["failed","unsettled"].includes(r.status));
    const label=names[x]+(group?" · colors by "+names[group]:"")+" · hollow points flagged · hover for values";
    $("chartReadout").textContent=label;
    canvas.onpointermove=null;
    if(!included.length){
      ctx.fillStyle=theme("dim");ctx.fillText("No converged samples for this quantity.",18,48);return;
    }
    function range(key){
      const all=included.map(r=>r[key]);
      const a=Math.min(...all),b=Math.max(...all);
      const pad=(b-a)*.08||Math.max(1,Math.abs(b)*.05);
      return [a-pad,b+pad];
    }
    const [lo,hi]=range(y),[left,right]=range(x);
    const X=a=>84+(a-left)/(right-left)*(w-117),Y=b=>13+(hi-b)/(hi-lo)*(h-50);
    ctx.fillStyle=theme("dim");ctx.strokeStyle=theme("line");
    for(let i=0;i<=4;i++){
      const a=left+(right-left)*i/4,b=lo+(hi-lo)*i/4;
      ctx.beginPath();ctx.moveTo(84,Y(b));ctx.lineTo(w-33,Y(b));ctx.stroke();
      ctx.textAlign="right";ctx.fillText(number(b),77,Y(b)+4);
      ctx.textAlign="center";ctx.fillText(number(a),X(a),h-14);
    }
    const groups=group?record.plan.axes[group]:[null];
    for(const [i,g] of groups.entries()){
      const part=record.rows.filter(r=>!group||r[group]===g).sort((a,b)=>a[x]-b[x]);
      const paint=[theme("main"),theme("warm"),"#899fff","#d98fcb","#77b1cc"][i%5];
      ctx.strokeStyle=paint;ctx.lineWidth=1.6;ctx.beginPath();
      const drawable=row=>Number.isFinite(row[y]) && !["failed","unsettled"].includes(row.status);
      let join=false;
      for(const row of part){
        if(!drawable(row)||row.status==="review"){join=false;continue;}
        if(join) ctx.lineTo(X(row[x]),Y(row[y]));
        else ctx.moveTo(X(row[x]),Y(row[y]));
        join=true;
      }
      ctx.stroke();
      for(const row of part.filter(drawable)){
        ctx.beginPath();ctx.arc(X(row[x]),Y(row[y]),row.rank===1?5.7:3.6,0,Math.PI*2);
        ctx.fillStyle=row.status==="eligible"?paint:theme("base");ctx.fill();ctx.stroke();
      }
    }
    canvas.onpointermove=e=>{
      let hit=null,best=14;
      for(const r of included){
        const d=Math.hypot(X(r[x])-e.offsetX,Y(r[y])-e.offsetY);
        if(d<best){best=d;hit=r;}
      }
      $("chartReadout").textContent=hit?"#"+hit.point+" · "+names[x]+" "+number(hit[x])+
        (group?" · "+names[group]+" "+number(hit[group]):"")+" · "+metrics[y]+" "+number(hit[y]):label;
      if(hit) showNote(hit);
    };
    canvas.onpointerleave=()=>{$("chartReadout").textContent=label;};
  }
  $("studyY").onchange=chart;
  new ResizeObserver(chart).observe($("operatingMap"));
  $("theme").addEventListener("click",()=>requestAnimationFrame(chart));

  $("runStudy").onclick=async()=>{
    if(api.active())return;
    api.start();
    try{
      const request={case:api.readCase(),plan:planFromInputs()};
      let received=false;
      panel.hidden=false;
      $("adjacent").hidden=$("exportChanges").hidden=true;
      $("studyChart").hidden=true;$("studyHeaders").replaceChildren();$("studyRows").replaceChildren();
      $("studyNotes").textContent="";$("studyStatus").textContent="Checking study inputs…";
      $("progress").value=0;
      $("saveStudy").disabled=$("exportCSV").disabled=true;
      await api.stream("/study",request,event=>{
        if(event.study){
          record=event.study;csv=event.csv;changes=event.changes_csv;received=true;table();
          $("saveStudy").disabled=$("exportCSV").disabled=false;
          api.message("Study complete. Re-run a point to inspect its fields.");
          return;
        }
        $("progress").max=event.total;
        $("progress").value=event.point-(event.row?0:1);
        const detail=event.row?event.row.status:event.stage?"R"+event.stage+" wake "+event.step+"/"+event.steps:
          event.step?"step "+event.step:"starting";
        const msg="Point "+event.point+" / "+event.total+" · "+detail;
        $("studyStatus").textContent=msg;api.message(msg);
      });
      if(!received) throw new Error("Incomplete study.");
    }catch(e){
      api.fail(e);
      if(record){
        table();$("saveStudy").disabled=$("exportCSV").disabled=false;
        $("studyStatus").textContent="Previous completed study · "+$("studyStatus").textContent;
      }else panel.hidden=true;
    }finally{api.finish();}
  };
}
