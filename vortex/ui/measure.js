const $=id=>document.getElementById(id);
const fmt=x=>Number.isFinite(x)?Number(x.toPrecision(6)).toString():"–";

export function setupMeasurements(api){
  const panel=$("measurementPanel");
  function render({report,csv}){
    const stats=Object.entries(report.statistics).map(([q,s])=>
      q+" · "+s.count+" compared · bias "+fmt(s.bias)+" · RMSE "+fmt(s.rmse));
    $("measurementSummary").textContent=[report.case.name,report.source,...stats].join("  /  ");
    $("measurementRows").replaceChildren(...report.rows.map(r=>{
      const tr=document.createElement("tr");
      const check=r.within_band==null?r.status:r.within_band?"In band":"Outside band";
      tr.className=r.within_band===false||r.status!=="compared"?"excluded":"";
      tr.title=r.warnings;
      for(const cell of [r.sample,r.rpm,r.collective_deg,r.quantity,r.measured,r.predicted,r.error,
        r.bias_pct,r.uncertainty,check]) tr.insertCell().textContent=typeof cell==="string"?cell:fmt(cell);
      return tr;
    }));
    $("measurementWarnings").textContent=[...new Set(report.rows.map(r=>r.warnings).filter(Boolean))].join(" · ");
    $("saveResiduals").onclick=()=>api.download("residuals.csv",new Blob([csv],{type:"text/csv"}));
    $("saveComparison").onclick=()=>api.download("comparison.json",
      new Blob([JSON.stringify(report,null,2)+"\n"],{type:"application/json"}));
    panel.hidden=false;
  }
  async function compare(file){
    if(api.active()) return;
    api.start();
    try{
      if(file?.size>4000000) throw new Error("Measurement CSV exceeds 4 MB.");
      const request=file?{source:file.name,text:await file.text()}:{benchmark:true};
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
  $("compareFile").onclick=()=>$("measurementFile").click();
  $("measurementFile").onchange=async()=>{
    const file=$("measurementFile").files[0];
    if(file) await compare(file);
    $("measurementFile").value="";
  };
  $("closeMeasurements").onclick=()=>{panel.hidden=true;};
}
