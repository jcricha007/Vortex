// Work from the same analysis window and FFT bins as the downloaded run.
const $=id=>document.getElementById(id);
const fmt=n=>Number(n.toPrecision(5)).toString();
const theme=name=>getComputedStyle(document.documentElement).getPropertyValue("--"+name);

function label(channel){
  const metric=channel.metric;
  const part=metric.split("_");
  const name={thrust_N:"Thrust",torque_Nm:"Torque",power_W:"Power"}[metric]||
    "Blade "+part[1]+(part[2]==="root"?" root "+part[3]:" thrust");
  return (channel.stage?"R"+channel.stage:"Assembly")+" · "+name+" ("+channel.unit+")";
}

export function loadChart(){
  const panel=$("wakeLoads"),choice=$("signal"),mode=$("signalMode");
  const chart=$("signalPlot"),slider=$("sampleIndex");
  let result=null,values=[],xs=[],low=0,high=1,channel=null,markers=[];
  function draw(){
    if(!channel) return;
    const {width:w,height:h}=chart.getBoundingClientRect();
    const d=window.devicePixelRatio||1;
    chart.width=Math.round(w*d);chart.height=Math.round(h*d);
    const c=chart.getContext("2d");
    c.scale(d,d);c.font="11px Consolas,monospace";
    const history=mode.value==="time";
    const a=history?xs[0]:0,b=xs.at(-1);
    const left=73,right=w-24,top=10,bottom=h-27;
    const x=t=>left+(t-a)/(b-a)*(right-left);
    const y=v=>bottom-(v-low)/(high-low)*(bottom-top);
    const line=(u,v,X,Y)=>{c.beginPath();c.moveTo(u,v);c.lineTo(X,Y);c.stroke();};
    c.fillStyle=theme("dim");c.strokeStyle=theme("line");
    const nt=w>560?6:3;
    for(let j=0;j<=nt;j++){
      const t=a+(b-a)*j/nt;
      c.textAlign="center";c.fillText(Number(t.toPrecision(4)).toString(),x(t),bottom+18);
    }
    for(let j=0;j<=4;j++){
      const v=low+(high-low)*j/4;
      c.textAlign="right";c.fillText(fmt(v),left-9,y(v)+4);
      line(left,y(v),right,y(v));
    }
    c.strokeStyle=theme("warm");
    c.setLineDash([3,5]);
    if(history) line(left,y(channel.mean),right,y(channel.mean));
    else for(const t of markers) if(t>0 && t<=b) line(x(t),top,x(t),bottom);
    c.setLineDash([]);
    c.strokeStyle=theme("main");c.fillStyle=theme("main");
    if(history){
      c.lineWidth=1.8;c.beginPath();
      values.forEach((v,i)=>c.lineTo(x(xs[i]),y(v)));c.stroke();
    }else{
      const width=Math.min(10,Math.max(1,.65*(right-left)/values.length));
      values.forEach((v,i)=>c.fillRect(x(xs[i])-width/2,y(v),width,bottom-y(v)));
    }
    const k=slider.valueAsNumber;
    const px=x(xs[k]),py=y(values[k]);
    c.strokeStyle=theme("warm");c.fillStyle=theme("warm");c.lineWidth=1;
    line(px,top,px,bottom);
    c.beginPath();c.arc(px,py,4,0,2*Math.PI);c.fill();
    const coordinate=history?fmt(xs[k])+" ms":fmt(result.spectrum.frequency_Hz[k])+" Hz · "+
      fmt(result.spectrum.frequency_Hz[k]/result.spectrum.primary_Hz)+"× R1";
    $("sampleValue").textContent=coordinate+" · "+(history?"":"Amplitude ")+fmt(values[k])+" "+channel.unit;
    chart.onpointermove=e=>{
      const t=a+(e.offsetX-left)/(right-left)*(b-a);
      const index=Math.min(xs.length-1,Math.max(0,Math.round((t-xs[0])/(xs[1]-xs[0]))));
      if(index!==k){slider.value=index;draw();}
    };
  }
  function select(){
    const s=result.spectrum,history=mode.value==="time";
    channel=s.channels[choice.value];
    const unit=" "+channel.unit,divisor=mode.value==="order"?s.primary_Hz:1;
    const cycles=channel.rainflow;
    $("signalCycles").textContent=cycles ? "Rainflow "+cycles.cycles+" cycles including "+
      cycles.half_cycles+" half cycles. Largest range "+fmt(cycles.max_range)+unit+
      ". Air on blade at active root." : "";
    const references=s.markers.filter(m=>!channel.stage||m.stage===channel.stage);
    markers=[...new Set(references.map(m=>m.Hz/divisor))];
    $("signalStats").textContent="Mean "+fmt(channel.mean)+unit+" · AC RMS "+fmt(channel.rms_ac)+unit+
      " · Peak to peak "+fmt(channel.peak_to_peak)+unit+" · "+
      (channel.peak_Hz?"Largest bin "+fmt(channel.peak_Hz)+" Hz":"No resolved variation");
    $("signalRefs").textContent=references.map(m=>"R"+m.stage+" "+m.kind+" "+fmt(m.Hz)+" Hz").join(" · ");
    if(history){
      const stages=result.wake.stages.filter(t=>!channel.stage||t.stage===channel.stage);
      xs=stages[0].history.slice(s.first_index).map(row=>row.time_s*1000);
      values=xs.map((_,i)=>stages.reduce((sum,t)=>sum+t.history[i+s.first_index][channel.metric],0));
      low=Math.min(...values);high=Math.max(...values);
      const pad=.09*(high-low||Math.max(1,Math.abs(low)));
      low-=pad;high+=pad;
    }else{
      xs=s.frequency_Hz.map(f=>f/divisor);values=channel.amplitude;
      low=0;high=1.08*(channel.peak_amplitude||1);
    }
    slider.max=xs.length-1;
    slider.value=history?0:values.indexOf(channel.peak_amplitude);
    draw();
  }
  slider.oninput=draw;choice.onchange=mode.onchange=select;
  return data=>{
    if(data===result) return draw();
    result=data;channel=null;chart.onpointermove=null;
    const s=data?.spectrum;
    panel.hidden=!s;
    if(!s) return;
    const before=choice.value;
    choice.replaceChildren();
    for(const [k,ch] of Object.entries(s.channels)) choice.add(new Option(label(ch),k));
    choice.value=Object.hasOwn(s.channels,before)?before:s.channels.total_thrust_N?"total_thrust_N":"R1_thrust_N";
    $("signalWindow").textContent="Final "+s.primary_turns+" R1 turn"+(s.primary_turns===1?"":"s")+
      " · "+s.samples+" samples · "+fmt(s.resolution_Hz)+" Hz per bin";
    $("signalWarning").textContent=s.warnings.join(" ");
    select();
  };
}
