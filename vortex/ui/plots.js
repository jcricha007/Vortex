// All positions come from the uniform cell-centered data returned by the solver.
const $ = id => document.getElementById(id);
const mono = '12px "Cascadia Mono", Consolas, monospace';
const theme = name => getComputedStyle(document.documentElement).getPropertyValue("--" + name);
function surface(id) {
  const node = $(id);
  const {width, height} = node.getBoundingClientRect();
  const dpr = window.devicePixelRatio || 1;
  node.width = Math.round(width * dpr);
  node.height = Math.round(height * dpr);
  const ctx = node.getContext("2d");
  ctx.scale(dpr, dpr);
  ctx.font = mono;
  return {ctx, width, height};
}

function segment(c, x, y, X, Y) {
  c.beginPath(); c.moveTo(x, y); c.lineTo(X, Y); c.stroke();
}

const palette = [
  [0, [16, 33, 57]], [.18, [22, 64, 110]], [.42, [12, 133, 164]],
  [.65, [32, 201, 176]], [.82, [169, 231, 149]], [1, [255, 188, 85]],
];
export function color(value, min, max) {
  const x = Math.max(-1,Math.min(1,value < 0 ? value / (-min || 1) : value / (max || 1)));
  const stops = x < 0 ? [[-1,[233, 109, 156]], [-.4,[101,64,135]], palette[0]] : palette;
  const i = Math.max(1, stops.findIndex(([s]) => s >= x));
  const [a, left] = stops[i-1], [b, right] = stops[i];
  const t = (x-a)/(b-a);
  return "rgb(" + left.map((v,k) => Math.round(v + (right[k]-v)*t)).join(",") + ")";
}

export function wake(result) {
  const {ctx:c, width:W, height:H} = surface("field");
  const canvas = $("field");
  canvas.onpointermove = null;
  if (!result) {
    c.fillStyle = "#a9bfce"; c.textAlign = "center";
    c.fillText("Waiting for a flow solution", W/2, H/2);
    return;
  }
  const {field:f, case:config} = result;
  const key = $("quantity").value;
  const unit = key === "pressure_Pa" ? "Pa" : "m/s";
  const odd = key === "radial_m_s" || key === "swirl_m_s";
  const n = config.cells_per_radius, nr = f.r_m.length, nz = f.z_m.length;
  const values = f[key];
  let min = Math.min(0, ...values.map(row => Math.min(...row)));
  let max = Math.max(0, ...values.map(row => Math.max(...row)));
  if (odd) { max = Math.max(-min,max); min = -max; }
  if (max === min) max = 1;
  const scale = Math.min(W/4, (H-65)/2.4);
  const cx = W/3, cy = (H-36)/2;
  const h = scale/n;
  const x0 = cx-nr*h, y0 = cy-nr*h;
  const image = document.createElement("canvas");
  image.width = nz; image.height = 2*nr;
  const g = image.getContext("2d");
  for (let i=0; i<nr; i++) {
    for (let j=0; j<nz; j++) {
      const val = values[i][j];
      g.fillStyle = color(val,min,max);
      g.fillRect(j, nr-1-i, 1, 1);
      if (odd) g.fillStyle = color(-val,min,max);
      g.fillRect(j, nr+i, 1, 1);
    }
  }
  c.save(); c.beginPath(); c.rect(0,0,W,H-36); c.clip();
  c.drawImage(image,x0,y0,nz*h,nr*2*h);
  c.fillStyle = "#cfe5f7"; c.strokeStyle = "rgba(199,230,252,0.14)";
  c.textAlign = "center";
  for (let j=-2;j<=5;j++) {
    const x = cx + scale*j;
    if (x<17 || x>W-17) continue;
    segment(c,x,0,x,H-36);
    c.fillText(j === 0 ? "DISK" : j+"R", x, 18);
  }
  for (const r of [-1,1]) segment(c,0,cy+r*scale,W,cy+r*scale);
  c.setLineDash([4,6]); c.strokeStyle = "#aacddd78";
  segment(c,0,cy,W,cy); c.setLineDash([]);
  function cell(x,y) {
    const i = Math.floor(Math.abs(y-cy)/h), j = Math.floor((x-x0)/h);
    if (i >= nr || j < 0 || j >= nz) return null;
    return [i,j,y > cy ? -1 : 1];
  }
  if ($("vectors").checked) {
    const peak = Math.max(1e-8,...f.axial_m_s.map(row => Math.max(...row.map(Math.abs))));
    c.lineWidth = 1;
    for (let x=12; x<W; x+=27) {
      for (let y=cy%24; y<H-36; y+=24) {
        const pos = cell(x,y);
        if (!pos || y<24) continue;
        const [i,j,sign] = pos;
        const u = f.axial_m_s[i][j], v = -sign*f.radial_m_s[i][j];
        const ratio = Math.sqrt(Math.min(1,Math.hypot(u,v)/peak));
        if (ratio < .035) continue;
        const len = 5+ratio*15;
        c.save(); c.translate(x,y); c.rotate(Math.atan2(v,u));
        c.strokeStyle = ratio > .77 ? "rgba(7,32,49,.75)" : "rgba(226,250,255,.63)";
        segment(c,-len/2,0,len/2,0);
        c.beginPath(); c.moveTo(len/2-3,-2); c.lineTo(len/2,0); c.lineTo(len/2-3,2); c.stroke();
        c.restore();
      }
    }
  }
  c.lineWidth=3; c.strokeStyle="#f2fffe";
  for(const [i,stage] of result.stages.entries()) {
    const x=cx+stage.origin_m[2]*scale/config.radius_m;
    c.strokeStyle=i?"#ffc475":"#f2fffe";
    for(const s of [-1,1]) {
      segment(c,x,cy+s*stage.root*scale,x,cy+s*scale);
      segment(c,x-4,cy+s*scale,x+4,cy+s*scale);
    }
  }
  c.restore();
  const left = Math.min(W*.25, 126), length = W-2*left;
  for (let k=0;k<length;k++) {
    c.fillStyle = color(min+(max-min)*k/length,min,max);
    c.fillRect(left+k,H-21,1.2,7);
  }
  c.fillStyle="#d4e8f4"; c.textAlign="right";
  c.fillText(min.toFixed(1),left-9,H-13); c.textAlign="left";
  c.fillText(max.toFixed(1)+" "+unit,left+length+9,H-13);
  if (min<0 && max>0) {
    c.strokeStyle="#eef9ff"; const zero=left+length*(-min)/(max-min);
    segment(c,zero,H-24,zero,H-11);
  }
  canvas.onpointermove = event => {
    const x = event.offsetX, y = event.offsetY;
    const hit = cell(x,y);
    if (!hit || y>H-36) return canvas.onpointerleave();
    const [i,j,s] = hit, value=values[i][j]*(odd?s:1);
    $("probe").textContent = "z/R "+(f.z_m[j]/config.radius_m).toFixed(2)+
      "   ·   r/R "+(f.r_m[i]/config.radius_m).toFixed(2)+"   ·   "+value.toFixed(3)+" "+unit;
  };
  canvas.onpointerleave = () => $("probe").textContent = "Move over the field to probe a cell";
  canvas.onpointerleave();
}

function axes(id, series, limit, log, label) {
  const {ctx:c,width:W,height:H} = surface(id);
  if (!series.length) return;
  const all = series.flatMap(s => s.points.map(p=>p[1]));
  if (!all.length) return;
  const lo = log ? -6 : Math.min(0,...all), hi = log ? Math.max(0,Math.ceil(Math.max(...all))) : Math.max(0,...all);
  const left=62, right=W-25, base=H-44, top=10;
  const X = x=>left+x/Math.max(1,limit)*(right-left);
  const Y = y=>base-(base-top)*(y-lo)/(hi-lo||1);
  c.fillStyle=theme("dim"); c.textAlign="right"; c.strokeStyle=theme("line");
  const steps = log ? 3 : 4;
  for (let i=0;i<=steps;i++) {
    const y=lo+(hi-lo||1)*i/steps;
    segment(c,left,Y(y),right,Y(y));
    const tick = log ? "1e"+y.toFixed(1).replace(/\.0$/,"") :
      (Math.abs(y)>9999 ? (y/1000).toFixed(1)+"k" : Number(y.toPrecision(3)).toString());
    c.fillText(tick,left-9,Y(y)+4);
  }
  c.textAlign="center";
  for(let i=0;i<=4;i++) {
    const x=limit*i/4;
    c.fillText(log?Math.round(x):x.toFixed(2),X(x),base+18);
  }
  c.fillText(label,(left+right)/2,H-6);
  for (const line of series) {
    c.strokeStyle=theme(line.color); c.lineWidth=2;
    c.beginPath();
    for (const [x,y] of line.points) c.lineTo(X(x),Y(y));
    c.stroke();
    if (!log) {
      c.fillStyle=c.strokeStyle;
      for (const [x,y] of line.points) {
        c.beginPath(); c.arc(X(x),Y(y),2.6,0,2*Math.PI); c.fill();
      }
    }
  }
}

export function loading(rings,cuts) {
  const key = $("radial").value;
  const section=["flap_Nm","edge_Nm","axial_N","tangent_N"].includes(key);
  $("cutTools").hidden=!section || !cuts;
  if(section && cuts){
    const slider=$("cut");
    slider.max=cuts.length-1;
    const index=Math.min(slider.valueAsNumber,cuts.length-1);
    const point=cuts[index];
    const unit=key.endsWith("_Nm")?"N m":"N";
    $("cutValue").textContent=(index===0?"Root · ":index===cuts.length-1?"Tip · ":"")+
      point.r_over_R.toFixed(3)+" R · "+point[key].toFixed(3)+" "+unit;
    $("cutDetail").textContent="Per blade · "+point.axial_N.toFixed(2)+" N axial · "+
      point.tangent_N.toFixed(2)+" N tangential · "+point.flap_Nm.toFixed(2)+" N m flap · "+
      point.edge_Nm.toFixed(2)+" N m edge";
    return axes("loading",[{color:"main",points:cuts.map(p=>[p.r_over_R,p[key]])},
      {color:"warm",points:[[point.r_over_R,point[key]]]}],1,false,"Cut radius · r/R");
  }
  if(section) return axes("loading",[],1,false,"");
  const lines = rings ? [{color:"main",points:rings.r_over_R.map((x,i)=>[x,rings[key][i]])}] : [];
  axes("loading",lines,1,false,"Radius · r/R");
}

export function convergence(history) {
  const lines = ["load_change","field_change"].map((key,i)=>({
    color:i?"warm":"main",
    points:history.filter(row=>row[key]!=null).map(row=>[row.step,Math.log10(Math.max(row[key],1e-6))])
  }));
  axes("history",lines,history.at(-1)?.step || 1,true,"Step · relative change");
}
