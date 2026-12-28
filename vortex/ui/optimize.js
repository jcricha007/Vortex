const $=id=>document.getElementById(id);
const fmt=x=>Number.isFinite(x)?Number(x.toPrecision(6)).toString():"–";

function planFor(c){
  const bounds={};
  function add(key,base,id,scale=1){
    const delta=$(id).valueAsNumber*scale;
    if(!Number.isFinite(delta)||delta<0) throw new Error("Enter a nonnegative range. Use zero to hold a variable fixed.");
    if(delta) bounds[key]=[base-delta,base+delta];
  }
  add("rpm",c.rpm,"optRPM",c.rpm/100);
  add("collective_deg",c.collective_deg,"optPitch");
  add("root_chord_scale",1,"optChord",.01);
  add("tip_chord_scale",1,"optChord",.01);
  add("tip_twist_deg",0,"optTwist");
  const plan={bounds,budget:$("optBudget").valueAsNumber,min_thrust_N:$("optThrust").valueAsNumber};
  if($("optVerify").value.trim()) plan.verify_cells_per_radius=$("optVerify").valueAsNumber;
  if($("optMatch").checked){
    plan.match_thrust={bounds_deg:[$("optLow").valueAsNumber,$("optHigh").valueAsNumber],
      tolerance_N:$("optTolerance").valueAsNumber};
    if($("optErrorW").value.trim()||$("optErrorPct").value.trim()){
      plan.uncertainty={power_W:Number($("optErrorW").value),power_pct:Number($("optErrorPct").value)};
    }
  }
  for(const [id,key] of [["optPower","max_power_W"],["optTorque","max_abs_torque_Nm"],["optMach","max_tip_mach"]]){
    if($(id).value.trim()) plan[key]=$(id).valueAsNumber;
  }
  return plan;
}

export function setupOptimization(api){
  const panel=$("optimization"),status=$("optStatus"),rows=$("optRows");
  const comparison=$("optComparison");
  $("optMatch").onchange=()=>{$("optMatchInputs").hidden=!$("optMatch").checked;};
  $("optMatch").onchange();
  function showComparison(match){
    comparison.hidden=false;
    if(match.status!=="matched"){
      comparison.textContent="Equal-thrust comparison withheld. "+match.reason;
      return;
    }
    const point=p=>fmt(p.power_W)+" W at "+fmt(p.rpm)+" rpm and "+fmt(p.collective_deg)+"°";
    const {baseline,selected}=match.points;
    comparison.textContent="Equal thrust at "+fmt(match.target_N)+" N · "+match.cells_per_radius+
      " cells/R · Thrust difference "+fmt(match.mismatch_N)+" N. Baseline "+point(baseline)+
      ". Selected "+point(selected)+". Baseline minus selected "+fmt(match.saving_W)+" W ("+
      fmt(match.saving_percent)+"%). Loading the selected case keeps its original search pitch.";
  }
  function update(row){
    const tr=document.createElement("tr");
    const detail=row.reason||row.status;
    tr.title=row.warnings;
    for(const x of [row.trial,row.rpm,row.collective_deg,row.root_chord_scale,row.tip_chord_scale,
      row.tip_twist_deg,row.thrust_N,row.power_W,row.torque_Nm,row.tip_mach]){
      tr.insertCell().textContent=fmt(x);
    }
    tr.insertCell().textContent=detail;
    rows.append(tr);
  }
  function render({report,csv}){
    const winner=report.best ? (report.verification||report.rows[report.best-1]) : null;
    const count=report.rows.filter(r=>r.status==="eligible").length;
    status.textContent=count+" of "+report.rows.length+" eligible on search grid for ≥ "+report.plan.min_thrust_N+" N. "+
      (report.verification?"Verification at "+report.verification.cells_per_radius+" cells/R · "+
        (report.verification.reason||report.verification.status)+". ":"")+
      (winner?"Trial "+winner.trial+" · "+fmt(winner.thrust_N)+" N · "+fmt(winner.power_W)+" W. "+winner.warnings:
        "No design selected. Review the trial limits and convergence.");
    if(winner) rows.children[report.best-1].className="winner";
    if(report.matched_thrust) showComparison(report.matched_thrust);
    if(report.uncertainty){
      const u=report.uncertainty;
      $("optSensitivity").hidden=false;
      $("optSensitivity").textContent=u.status==="withheld"?
        "Power sensitivity withheld. "+u.rows.find(r=>r.status==="withheld").reason:
        "Power range · "+fmt(u.lower_W)+" to "+fmt(u.upper_W)+" W · "+u.status+
        " across "+u.rows.length+" comparisons. Excludes model bias.";
    }
    $("optCSV").disabled=$("optJSON").disabled=false;
    $("optCSV").onclick=()=>api.download("trials.csv",new Blob([csv],{type:"text/csv"}));
    $("optJSON").onclick=()=>api.download("optimization.json",
      new Blob([JSON.stringify(report,null,2)+"\n"],{type:"application/json"}));
    $("optUse").disabled=!winner;
    $("optUse").onclick=()=>{
      if(!winner||api.active()) return;
      api.populate(report.best_case);
      api.message("Selected steady case loaded. Recheck on a finer grid and regenerate any changed CAD.");
    };
    api.message("Search complete. Fixed variables are marked with a dash.");
  }
  $("optClose").onclick=()=>{panel.hidden=true;};
  $("optSetup").oninput=()=>{panel.hidden=true;};
  $("optRun").onclick=async()=>{
    if(api.active()) return;
    api.start();
    let done=false;
    try{
      const c=api.readCase(),plan=planFor(c);
      $("optUse").disabled=$("optCSV").disabled=$("optJSON").disabled=true;
      rows.replaceChildren();panel.hidden=false;comparison.hidden=true;
      $("optSensitivity").hidden=true;
      status.textContent="Checking constraints for "+c.name;
      await api.stream("/optimize",{case:c,plan},event=>{
        if(event.report){render(event);done=true;return;}
        if(event.matching){
          const at=event.scenario?"Scenario "+event.scenario+"/"+event.scenarios+" · "+event.grid+" cells/R · ":"";
          status.textContent=at+"Matching "+event.matching+" thrust · trim trial "+event.trial+
            " at "+fmt(event.collective_deg)+"° · solver step "+event.step;
          return;
        }
        if(event.verification){
          status.textContent="Verifying trial "+event.best+" at "+event.verification+" cells/R · step "+event.step;
          return;
        }
        if(event.row){update(event.row);return;}
        $("progress").max=event.budget;$("progress").value=event.trial-1;
        status.textContent="Trial "+event.trial+" of "+event.budget+" · solver step "+event.step+
          (event.best?" · Best so far "+event.best:"");
      });
      if(!done) throw new Error("Incomplete optimization.");
    }catch(e){
      status.textContent="Search incomplete. No design selected.";
      api.fail(e);
    }finally{api.finish();}
  };
}
