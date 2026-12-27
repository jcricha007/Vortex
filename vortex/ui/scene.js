// Orthographic inspection of the cylindrical mean flow and time-resolved tip paths.
import {color} from "./plots.js";

const $ = id=>document.getElementById(id);
const tau = 2*Math.PI;
const clamp = (x,lo,hi)=>Math.max(lo,Math.min(hi,x));
const spin = ([x,y,z],a)=>[x*Math.cos(a)-y*Math.sin(a), x*Math.sin(a)+y*Math.cos(a),z];
const paints = ["#dbf1ff","#ffb457"];

export function sample(field,key,x,y,z){
  const radius=Math.hypot(x,y);
  const a=(radius-field.r_m[0])/(field.r_m[1]-field.r_m[0]);
  const b=(z-field.z_m[0])/(field.z_m[1]-field.z_m[0]);
  if(a>field.r_m.length-1 || b<0 || b>field.z_m.length-1) return null;
  const i=clamp(Math.floor(a),0,field.r_m.length-2);
  const j=clamp(Math.floor(b),0,field.z_m.length-2);
  const u=Math.max(0,a-i), v=b-j;
  const grid=field[key];
  const val=(1-u)*((1-v)*grid[i][j]+v*grid[i][j+1])+u*((1-v)*grid[i+1][j]+v*grid[i+1][j+1]);
  return key==="radial_m_s" || key==="swirl_m_s" ? val*Math.min(1,radius/field.r_m[0]) : val;
}

function slice(result,key,axis,location){
  const f=result.field, R=result.case.radius_m;
  const low=Math.min(0,...f[key].map(row=>Math.min(...row)));
  const high=Math.max(0,...f[key].map(row=>Math.max(...row)));
  const maxSpeed=Math.max(1e-8,...f.speed_m_s.map(row=>Math.max(...row)));
  const start=axis===2?-1.45:-.75;
  const end=axis===2?1.45:Math.max(3,1.5+result.stages.at(-1).origin_m[2]/R);
  const at=(u,v)=>{
    const a=2.9*u-1.45,b=start+(end-start)*v;
    return [[location,a,b],[a,location,b],[a,b,location]][axis];
  };
  const texture=document.createElement("canvas");
  const n=texture.width=texture.height=128;
  const ctx=texture.getContext("2d");
  const arrows=[];
  for(let j=0;j<n;j++) for(let i=0;i<n;i++){
    const p=at((i+.5)/n,(j+.5)/n);
    const pos=p.map(v=>v*R);
    const val=sample(f,key,...pos);
    if(val==null) continue;
    ctx.fillStyle=color(val,low,high);
    ctx.fillRect(i,j,1,1);
    if(i%10===4 && j%10===4){
      const az=Math.atan2(p[1],p[0]);
      const vel=spin(["radial_m_s","swirl_m_s","axial_m_s"].map(k=>sample(f,k,...pos)),az);
      arrows.push([p,p.map((v,k)=>v+.18*vel[k]/maxSpeed)]);
    }
  }
  return {axis,location,key,texture,at,low,high,arrows};
}

function planform(stations,root,R,pitch,sign,z){
  const active=stations.filter(s=>s[0]>=root);
  if(active[0][0]>root){
    const hi=active[0],lo=stations[stations.length-active.length-1];
    const t=(root-lo[0])/(hi[0]-lo[0]);
    active.unshift(lo.map((value,i)=>value+t*(hi[i]-value)));
  }
  return active.map(([r,chord,twist])=>{
    const angle=(twist+pitch)*tau/360;
    return [-.25,.75].map(f=>[r,-sign*f*chord/R*Math.cos(angle),z+f*chord/R*Math.sin(angle)]);
  });
}

export function viewer(){
  const canvas=$("scene"), ctx=canvas.getContext("2d");
  const time=$("frame"), offset=$("offset"), plane=$("plane");
  let result=null, plate=null, az=-1.1, tilt=.55, zoom=1, drag=null, playing=false, last=0;
  function stop(){
    playing=false; $("play").textContent="Play";
  }
  function draw(){
    if($("three").hidden) return;
    const {width:W,height:H}=canvas.getBoundingClientRect();
    const dpr=window.devicePixelRatio||1;
    if(!W||!H) return;
    canvas.width=Math.round(W*dpr); canvas.height=Math.round(H*dpr);
    ctx.scale(dpr,dpr);
    ctx.font='12px "Cascadia Mono", Consolas, monospace';
    ctx.fillStyle="#afc6db";
    const axis=Number(plane.value), location=Number(offset.value);
    $("distance").textContent=location.toFixed(2)+" R";
    if(!result){
      ctx.textAlign="center"; ctx.fillText("Waiting for a flow solution",W/2,H/2);
      return;
    }
    const key=$("quantity").value, w=result.wake;
    const frame=Number(time.value), t=w?frame*w.dt_s:0;
    const c=result.case,R=c.radius_m;
    const mid=Math.max(1.05,.68+result.stages.at(-1).origin_m[2]/R/2,axis===2?location*.5:.9);
    const scale=zoom*Math.min(W/4,(H-68)/(2.5+mid*1.55));
    const ct=Math.cos(tilt),st=Math.sin(tilt),ca=Math.cos(az),sa=Math.sin(az);
    const eye=[ct*ca,ct*sa,-st];
    function project([x,y,z]){
      const d=ca*x+sa*y;
      return [W/2+scale*(-sa*x+ca*y), H/2-11+scale*((z-mid)*ct+d*st),
              d*ct-(z-mid)*st];
    }
    if(!plate||plate.key!==key||axis!==plate.axis||location!==plate.location){
      plate=slice(result,key,axis,location);
    }
    const objects=[];
    function add(points,paint,fill){
      const projected=points.map(project);
      const depth=projected.reduce((a,p)=>a+p[2],0)/points.length;
      const side=(points.reduce((a,p)=>a+p[axis],0)/points.length-location)*eye[axis];
      objects.push({projected,paint,fill,depth,front:side>=0});
    }
    for(const [i,s] of result.stages.entries()){
      const params=i?{...c,...c.secondary}:c;
      const angle=tau*(s.phase_deg/360+s.axis[2]*s.rpm*t/60);
      const z=s.origin_m[2]/R;
      const rows=planform(params.sections,s.root,R,params.collective_deg,s.axis[2],z);
      for(let b=0;b<s.blade_count;b++){
        const a=angle+tau*b/s.blade_count;
        let prev;
        for(const row of rows){
          const next=row.map(p=>spin(p,a));
          if(prev) add([prev[0],next[0],next[1],prev[1]],paints[i],true);
          prev=next;
        }
        if(w){
          const trail=w.stages[i].tip_path_m;
          const n=Math.min(frame+1,trail.length);
          let point=spin(trail[0].map(x=>x/R),a);
          for(let k=1;k<n;k++){
            const next=spin(trail[k].map(x=>x/R),a);
            add([point,next],paints[i],false); point=next;
          }
        }
      }
    }
    objects.sort((a,b)=>a.depth-b.depth);
    function layer(front){
      for(const o of objects){
        if(o.front!==front) continue;
        ctx.beginPath();
        for(const [x,y] of o.projected) ctx.lineTo(x,y);
        ctx.strokeStyle=o.paint; ctx.lineWidth=o.fill?1:1.8;
        if(o.fill){ctx.closePath();ctx.fillStyle=o.paint;ctx.fill();}
        ctx.stroke();
      }
    }
    ctx.save();
    ctx.beginPath();ctx.rect(0,0,W,H-36);ctx.clip();
    ctx.lineJoin="round";ctx.lineCap="round";
    layer(false);
    const [x,y]=project(plate.at(0,0)), [u,v]=project(plate.at(1,0)), [l,m]=project(plate.at(0,1));
    ctx.save();ctx.transform(u-x,v-y,l-x,m-y,x,y);
    ctx.globalAlpha=.86;ctx.drawImage(plate.texture,0,0,1,1);ctx.restore();
    if($("vectors").checked){
      ctx.strokeStyle="#cdeeffbb";ctx.lineWidth=1;
      for(const [a,b] of plate.arrows){
        const [px,py]=project(a),[qx,qy]=project(b);
        const ang=Math.atan2(qy-py,qx-px);
        if(Math.hypot(qx-px,qy-py)<3) continue;
        ctx.beginPath();ctx.moveTo(px,py);ctx.lineTo(qx,qy);
        for(const da of [-.5,.5]){
          ctx.moveTo(qx,qy);ctx.lineTo(qx-3*Math.cos(ang+da),qy-3*Math.sin(ang+da));
        }
        ctx.stroke();
      }
    }
    layer(true);ctx.restore();
    if(w){
      $("clock").textContent=(t*1000).toFixed(2)+" ms";
      for(const [i,s] of w.stages.entries()){
        ctx.fillStyle=paints[i];
        ctx.fillText("R"+s.stage+"   "+s.history[frame].thrust_N.toFixed(2)+" N",14,23+19*i);
      }
    }
    // Shaft-frame orientation triad.
    for(const [i,label] of ["X","Y","Z"].entries()){
      const unit=[0,0,0];unit[i]=1;
      const p=project(unit),q=project([0,0,0]);
      const dx=(p[0]-q[0])/scale,dy=(p[1]-q[1])/scale;
      ctx.fillStyle=ctx.strokeStyle=["#ff908e","#83e6bb","#8fbcff"][i];
      ctx.beginPath();ctx.moveTo(W-52,49);ctx.lineTo(W-52+dx*24,49+dy*24);ctx.stroke();
      ctx.fillText(label,W-56+dx*34,53+dy*34);
    }
    const left=Math.min(W*.26,145), width=W-2*left;
    const {low,high}=plate;
    for(let k=0;k<width;k++){
      ctx.fillStyle=color(low+(high-low)*k/width,low,high);
      ctx.fillRect(left+k,H-23,1.5,7);
    }
    ctx.fillStyle="#c9dfec";ctx.textAlign="right";
    ctx.fillText(low.toFixed(2),left-9,H-15);
    ctx.textAlign="left";ctx.fillText(high.toFixed(2)+(key==="pressure_Pa"?" Pa":" m/s"),left+width+9,H-15);
  }
  function render(data){
    if(data!==result || !data){
      result=data;plate=null;stop();
      $("playback").hidden=!data?.wake;
      $("model").textContent=data?.wake?"Modeled tip filaments":"Projected blade planform";
      time.max=data?.wake ? data.wake.steps_per_rev*data.wake.revolutions : 1;
      time.value=time.max;
    }
    if($("three").hidden) stop();
    else draw();
  }
  function tick(now){
    if(!playing) return;
    if(now-last>=32){
      time.value=(Number(time.value)+1)%(Number(time.max)+1);
      last=now;draw();
    }
    requestAnimationFrame(tick);
  }
  $("play").onclick=()=>{
    if(playing) return stop();
    if(!result?.wake) return;
    playing=true;$("play").textContent="Pause";requestAnimationFrame(tick);
  };
  canvas.onpointerdown=e=>{
    drag=[e.clientX,e.clientY];canvas.setPointerCapture(e.pointerId);
  };
  canvas.onpointermove=e=>{
    if(!drag) return;
    az-=(e.clientX-drag[0])*.009;
    tilt=clamp(tilt+(e.clientY-drag[1])*.009,-1.55,1.55);
    drag=[e.clientX,e.clientY];draw();
  };
  canvas.onpointerup=canvas.onpointercancel=canvas.onlostpointercapture=()=>{drag=null;};
  canvas.onwheel=e=>{
    e.preventDefault();zoom=clamp(zoom*Math.exp(-e.deltaY*.001),.25,6);draw();
  };
  canvas.onkeydown=e=>{
    const changes={ArrowUp:[0,.1,1],ArrowDown:[0,-.1,1],ArrowLeft:[.1,0,1],ArrowRight:[-.1,0,1],
      "+":[0,0,1.1],"-":[0,0,.9]};
    if(!Object.hasOwn(changes,e.key)) return;
    const [a,b,k]=changes[e.key];
    az+=a;tilt=clamp(tilt+b,-1.55,1.55);zoom=clamp(zoom*k,.25,6);
    e.preventDefault();draw();
  };
  $("home3d").onclick=()=>{az=-1.1;tilt=.55;zoom=1;plane.value="2";plane.onchange();};
  plane.onchange=()=>{
    const across=plane.value==="2";
    offset.max=across?5.8:2.8;offset.value=across?1.3:0;draw();
  };
  time.oninput=()=>{stop();draw();};
  offset.oninput=draw;
  return {render};
}
