"use strict";
(() => {
const $=id=>document.getElementById(id);
const S=JSON.parse($("scene").textContent), reciprocal=S.kind==="reciprocal";
const stage=$("stage"),canvas=$("overlay"),ctx=canvas.getContext("2d");
const nodes=S.nodes,unit=reciprocal?"Å⁻¹":"Å";
let gpu=null;
try{gpu=crystalRenderer($("solid"))}catch(err){console.warn("Using the projected canvas renderer",err)}
const rgb=value=>[1,3,5].map(i=>parseInt(value.slice(i,i+2),16)/255);
const text=(tag,s,css)=>{const e=document.createElement(tag);e.textContent=s;if(css)e.className=css;return e};
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const norm=a=>Math.sqrt(dot(a,a));
const mul=(a,k)=>[a[0]*k,a[1]*k,a[2]*k];
const add=(a,b)=>[a[0]+b[0],a[1]+b[1],a[2]+b[2]];
const sub=(a,b)=>[a[0]-b[0],a[1]-b[1],a[2]-b[2]];
const unitv=a=>mul(a,1/Math.max(1e-18,norm(a)));
const center=pts=>mul(pts.reduce(add,[0,0,0]),1/pts.length);
const identity=[[1,0,0],[0,1,0],[0,0,1]];
const rot=(m,p)=>[dot(m[0],p),dot(m[1],p),dot(m[2],p)];
const transpose=m=>m[0].map((_,i)=>m.map(v=>v[i]));
const mult=(a,b)=>transpose(transpose(b).map(col=>rot(a,col)));
const combine=(basis,h)=>rot(transpose(basis),h);
const clamp=(v,a,b)=>Math.max(a,Math.min(v,b));
const fmt=(v,n=4)=>Number.isFinite(v)?Number(v.toFixed(n)).toString():"—";
const symbol=n=>reciprocal?"("+n.hkl.join(" ")+")":n.atom;
const H=n=>n.element==="H"||n.element==="D";
function camera(axis,up=S.basis[0]){
    const z=unitv(axis);
    let x=sub(up,mul(z,dot(z,up)));
    if(norm(x)<1e-9)x=cross(Math.abs(z[2])<.8?[0,0,1]:[0,1,0],z);
    x=unitv(x);
    return [x,cross(z,x),z];
}
function angle(a,b){
    const d=norm(a)*norm(b);
    return d<1e-12?null:Math.acos(clamp(dot(a,b)/d,-1,1))*180/Math.PI;
}
function torsion(a,b,c,d){
    const axis=unitv(sub(c,b)),n=cross(sub(b,a),axis),m=cross(axis,sub(d,c));
    if(norm(n)<1e-10||norm(m)<1e-10)return null;
    return Math.atan2(dot(axis,cross(n,m)),dot(n,m))*180/Math.PI;
}
// Invert the CDF of sqrt(chi-square_3) for the requested probability.
function quantile(percent){
    if(percent===S.probability)return S.adp_quantile;
    let a=0,b=8;
    for(let i=0;i<42;i++){
        const q=(a+b)/2,x=q/Math.sqrt(2),t=1/(1+.3275911*x),e=Math.exp(-x*x);
        const erf=1-(((((1.061405429*t-1.453152027)*t)+1.421413741)*t-.284496736)*t+.254829592)*t*e;
        if(erf-Math.sqrt(2/Math.PI)*q*e<percent/100)a=q;else b=q;
    }
    return (a+b)/2;
}
function vectorName(n){
    if(reciprocal)return symbol(n)+"  ·  "+(S.overlap?"D"+n.domain+"  ·  ":"")+"#"+n.group;
    return n.selector||n.atom+"  "+n.symop+"  "+n.translation.join(",");
}
function description(n){
    if(reciprocal)return (n.width>1?"组总强度 ":"I ")+fmt(n.I_total,3)+(n.sigma>0?" ± "+fmt(n.sigma,5):"")+
        "   d "+fmt(n.d_A,4)+" Å"+(n.forbidden?"  ·  消光位置":"")+(n.width>1?"\n同组 "+n.width+" 个贡献":"")+(n.line?" · 记录 "+n.line:"");
    return n.symop+"    ["+n.translation.join(" ")+"]\n"+n.fractional.map(x=>fmt(x,5)).join("  ")+"    occ "+fmt(n.occupancy);
}
function dotIcon(color){
    const e=text("i","","dot");e.style.background=color;return e;
}
let W,Ht,dpr,rotm=S.camera,zoom=1,pan=[0,0],origin=[0,0,0],extent=1,scale=1;
let zone=S.zone,selected=[],hovered=null,visible=[],shown=new Set(),pos=[],link=[],pending=0;
const corners=Array.from({length:8},(_,i)=>combine(S.basis,[i&1,(i>>1)&1,(i>>2)&1]));
const byGroup=new Map();
if(reciprocal)for(const n of nodes){
    if(!byGroup.has(n.group))byGroup.set(n.group,[]);
    byGroup.get(n.group).push(n.id);
}
let latest={};
function visibleNodes(){
    if(!reciprocal){
        const showShell=$("style").value==="polyhedra",showH=$("hydrogens").checked;
        return nodes.filter(n=>(showShell||!n.coordination_image)&&(showH||!H(n)));
    }
    const group=$("class").value,domain=$("domain").value,layer=+$("layer").value,slice=$("slice").checked;
    return nodes.filter(n=>(!slice||dot(zone,n.hkl)===layer)&&(domain==="all"||n.domain===+domain)&&
       (group==="all"||group==="forbidden"&&n.forbidden||group==="negative"&&n.I_total<0||group==="overlap"&&n.width>1));
}
function syncVisibility(refit=false){
    visible=visibleNodes();shown=new Set(visible.map(n=>n.id));
    if(!reciprocal){
        link=S.bonds.filter(b=>shown.has(b[0])&&shown.has(b[1]));
        const bad=visible.filter(n=>n.non_positive).length;
        const ell=visible.filter(n=>n.axes).length;
        $("adpstatus").textContent=$("style").value==="ortep"?
            (ell+" 个椭球 · "+(visible.length-ell)+" 个球形标记"+(bad?" · 非正定位移 "+bad:"")):
            ($("style").value==="polyhedra"?S.polyhedra.length+" 个完整配位多面体 · "+(nodes.length-S.base_images)+" 个补入的配位像":"");
        $("adpstatus").hidden=!$("adpstatus").textContent;
    }else{
        $("equation").textContent="层面  ["+zone.join(" ")+"] · [h k l] = "+(+$("layer").value);
        $("layer").disabled=!$("slice").checked;
    }
    const type=reciprocal?" 个倒易点":" 个原子像";
    $("summary").textContent=[S.space_group,visible.length.toLocaleString()+type,
        reciprocal?new Set(visible.map(n=>n.group)).size.toLocaleString()+" 组":link.length+" 条键"].filter(Boolean).join("  ·  ");
    selected=selected.filter(i=>shown.has(i));
    hovered=null;$("hover").hidden=true;
    if(refit)fit();
    rebuild();panel();schedule();
}
function fit(){
    const all=visible.length?visible:nodes;
    let low=[Infinity,Infinity,Infinity],hi=mul(low,-1);
    const include=p=>{for(let j=0;j<3;j++){low[j]=Math.min(low[j],p[j]);hi[j]=Math.max(hi[j],p[j])}};
    for(const n of all)include(n.p);
    if(!reciprocal&&$("cell").checked)corners.forEach(include);
    origin=reciprocal?[0,0,0]:mul(add(low,hi),.5);
    extent=reciprocal?.01:.8;
    for(const n of all)extent=Math.max(extent,norm(sub(n.p,origin))+n.radius*1.2);
    if(!reciprocal&&$("cell").checked)for(const p of corners)extent=Math.max(extent,norm(sub(p,origin)));
    zoom=1;
    pan=[0,0];
}
function rebuild(){
    const spheres=[],bonds=[],faces=[];
    const style=$("style").value;
    const ell=!reciprocal&&style==="ortep",wire=style==="wire";
    $("probability").hidden=!ell;$("percent").textContent=$("prob").value+"%";
    const factor=ell?quantile(+$("prob").value):1;
    for(const n of visible){
        const use=ell&&n.axes;
        const radius=wire?.065:n.radius;
        const axes=use?n.axes.map(v=>mul(v,factor)):[[radius,0,0],[0,radius,0],[0,0,radius]];
        n.shape=axes;n.width3=Math.max(norm(axes[0]),norm(axes[1]),norm(axes[2]));
        if(gpu)spheres.push(...n.p,...axes[0],...axes[1],...axes[2],...rgb(n.color),use&&n.axes&&n.U_cart?1:0);
    }
    if(!reciprocal&&$("bonds").checked)for(const [i,j]of link){
        const a=nodes[i],b=nodes[j],middle=mul(add(a.p,b.p),.5);
        const width=wire?.025:(H(a)||H(b)?.043:.069);
        for(const x of [a,b])bonds.push(...x.p,...middle,...rgb(x.color),width);
    }
    if(style==="polyhedra")for(const h of S.polyhedra){
        if(!shown.has(h.center)||!h.neighbors.every(i=>shown.has(i)))continue;
        const color=rgb(nodes[h.center].color);
        for(const face of h.faces){
            const v=face.vertices.map(i=>nodes[h.neighbors[i]].p);
            for(let i=2;i<v.length;i++)for(const p of [v[0],v[i-1],v[i]])faces.push(...p,...color);
        }
    }
    if(gpu)gpu.set({spheres,bonds,faces});
}
function xy(p){
    const v=rot(rotm,sub(p,origin));
    return [W/2+scale*v[0]+pan[0],Ht/2-scale*v[1]+pan[1]+6,v[2]];
}
function line(a,b,color,width){
    ctx.strokeStyle=color;ctx.lineWidth=width;ctx.beginPath();ctx.moveTo(a[0],a[1]);ctx.lineTo(b[0],b[1]);ctx.stroke();
}
function highlight(p,rad,color,width){
    ctx.strokeStyle=color;ctx.lineWidth=width;ctx.beginPath();ctx.arc(p[0],p[1],rad,0,Math.PI*2);ctx.stroke();
}
function projectEllipse(n){
    const u=n.shape.map(a=>rot(rotm,a));
    const [x,y]=transpose(u);
    const a=dot(x,x),b=-dot(x,y),c=dot(y,y),d=Math.hypot(a-c,2*b);
    return [Math.sqrt(Math.max(0,(a+c+d)/2))*scale,Math.sqrt(Math.max(0,(a+c-d)/2))*scale,Math.atan2(2*b,a-c)/2];
}
function fallback(){
    // Orthographic projection of each Cartesian covariance, used without WebGL.
    if(!reciprocal&&$("bonds").checked)for(const [i,j]of link){
        const v=mul(add(pos[i],pos[j]),.5);
        for(const id of [i,j])line(pos[id],v,nodes[id].color,Math.max(1,scale*($("style").value==="wire"?.04:.11)));
    }
    if($("style").value==="polyhedra")for(const h of S.polyhedra){
        if(!shown.has(h.center)||!h.neighbors.every(i=>shown.has(i)))continue;
        for(const f of h.faces){
            ctx.beginPath();
            for(const k of f.vertices){const a=pos[h.neighbors[k]];ctx.lineTo(a[0],a[1])}
            ctx.closePath();ctx.fillStyle=nodes[h.center].color+"30";ctx.fill();
        }
    }
    const sorted=[...visible].sort((a,b)=>pos[a.id][2]-pos[b.id][2]);
    for(const n of sorted){
        const [x,y]=pos[n.id];
        const [u,v,t]=projectEllipse(n);
        if(x+u<0||x-u>W||y+u<0||y-u>Ht)continue;
        ctx.save();ctx.translate(x,y);ctx.rotate(t);ctx.scale(Math.max(.5,u),Math.max(.5,v));
        const fill=ctx.createRadialGradient(-.34,-.45,.01,0,0,1);
        fill.addColorStop(0,"#f8f8ff");fill.addColorStop(.52,n.color);fill.addColorStop(1,"#334655");
        ctx.fillStyle=fill;ctx.beginPath();ctx.arc(0,0,1,0,Math.PI*2);ctx.fill();
        if($("style").value==="ortep"&&n.axes){
            ctx.lineWidth=1/u;ctx.strokeStyle="#1b203866";ctx.beginPath();ctx.ellipse(0,0,.37,1,0,0,Math.PI*2);ctx.stroke();
        }
        ctx.restore();
    }
}
function label(s,p,color="#292d49",font="12px system-ui"){
    ctx.font=font;ctx.lineWidth=3;ctx.strokeStyle="#ffffffdc";ctx.lineJoin="round";ctx.strokeText(s,p[0],p[1]);
    ctx.fillStyle=color;ctx.fillText(s,p[0],p[1]);
}
function axisWidget(){
    const base=reciprocal?S.reciprocal_basis:S.basis,start=[60,Ht-67];
    for(let i=0;i<3;i++){
        const dir=rot(rotm,unitv(base[i])),color=["#be573e","#9252bb","#446bb8"][i];
        const p=[start[0]+dir[0]*34,start[1]-dir[1]*34];
        line(start,p,color,2);highlight(p,2,color,2);
        label("abc"[i]+(reciprocal?"*":""),[p[0]+4,p[1]-4],color,"bold 13px system-ui");
    }
    const target=Math.max(48,Math.min(98,W*.16))/scale;
    const tick=Math.pow(10,Math.floor(Math.log10(target)));
    const length=[5,2,1].find(x=>x*tick<=target)*tick;
    const x=W-27,y=Ht-50;
    line([x,y],[x-length*scale,y],"#505675",1.7);
    for(const t of [x,x-length*scale])line([t,y-3],[t,y+3],"#505675",1.6);
    ctx.textAlign="right";label(fmt(length,6)+" "+unit,[x,y-8],"#505675");ctx.textAlign="left";
}
function frame(){
    pending=0;
    scale=Math.min(W*.455,Ht*.414)/extent*zoom;
    ctx.clearRect(0,0,W,Ht);
    for(const n of visible)pos[n.id]=xy(n.p);
    if(gpu){
        const shift=sub([pan[0]/scale,-(pan[1]+6)/scale,0],rot(rotm,origin));
        gpu.render(transpose(rotm).flat(),[2*scale/W,2*scale/Ht,-1/(extent*4+norm(origin)+1)],shift);
    }else fallback();
    if(!reciprocal&&$("cell").checked){
        const p=corners.map(xy);ctx.setLineDash([4,4]);
        for(let i=0;i<8;i++)for(const mask of [1,2,4])if(!(i&mask))line(p[i],p[i|mask],"#6b829599",1.15);
        ctx.setLineDash([]);
    }
    if(!reciprocal&&$("labels").checked){
        const used=[];
        const candidates=visible.filter(n=>S.labels==="all"||!H(n)).sort((a,b)=>Number(b.metal)-Number(a.metal)||pos[b.id][2]-pos[a.id][2]);
        for(const n of candidates){
            if(S.labels!=="all"&&used.length>=130)break;
            const p=pos[n.id],x=p[0]+scale*n.width3*.68+2,y=p[1]-scale*n.width3*.68-2;
            const w=8*n.atom.length;
            if(x<0||x>W||y<12||y>Ht)continue;
            if(S.labels!=="all"&&used.some(([u,v,width])=>Math.abs(y-v)<14&&x<u+width&&x+w>u))continue;
            label(n.atom,[x,y]);if(S.labels!=="all")used.push([x,y,w]);
        }
    }
    for(let i=1;i<selected.length;i++){
        const a=pos[selected[i-1]],b=pos[selected[i]];
        line(a,b,"#fffb",4);ctx.setLineDash([5,3]);line(a,b,"#c65722",2);ctx.setLineDash([]);
    }
    if(reciprocal&&selected.length){
        const group=nodes[selected.at(-1)].group;
        for(const i of byGroup.get(group))if(shown.has(i)&&!selected.includes(i))highlight(pos[i],Math.max(7,scale*nodes[i].width3+3),"#a5552d",1.8);
    }
    for(const [k,i] of selected.entries()){
        const p=pos[i],r=Math.max(7,nodes[i].width3*scale+3);
        highlight(p,r,"#fff",4);highlight(p,r,"#c6531b",2.3);
        label((k+1)+" · "+symbol(nodes[i]),[p[0]+r+3,p[1]-4],"#a24316","bold 13px system-ui");
    }
    if(hovered!==null&&shown.has(hovered))highlight(pos[hovered],Math.max(6,scale*nodes[hovered].width3+2),"#5345b0",2);
    axisWidget();
    if(!visible.length)label("当前筛选条件下没有匹配的点",[W/2-85,Ht/2]);
}
function schedule(){if(!pending)pending=requestAnimationFrame(frame)}
function resize(){
    W=stage.clientWidth;Ht=stage.clientHeight;
    dpr=Math.min(2.5,window.devicePixelRatio||1);
    for(const c of [canvas,$("solid")]){c.width=Math.round(W*dpr);c.height=Math.round(Ht*dpr)}
    ctx.setTransform(dpr,0,0,dpr,0,0);schedule();
}
function measurement(){
    const v=selected.map(i=>nodes[i].p),a=selected.map(i=>nodes[i]);
    const lengths=v.slice(1).map((x,i)=>norm(sub(x,v[i])));
    const angles=v.slice(2).map((x,i)=>angle(sub(v[i],v[i+1]),sub(x,v[i+1])));
    const output={schema:"ariadne.selection/1",source:S.input,block:S.name,kind:S.kind,unit,
        points:a.map(n=>reciprocal?{group:n.group,hkl:n.hkl,domain:n.domain,cartesian:n.p,d_A:n.d_A,I_total:n.I_total,sigma:n.sigma,
             source_row:n.line,members:byGroup.get(n.group).map(j=>({domain:nodes[j].domain,hkl:nodes[j].hkl}))}:
            {atom:n.atom,selector:n.selector,symop:n.symop,translation:n.translation,cartesian:n.p,fractional:n.fractional,line:n.line}),
        distances:lengths,angles_deg:angles,torsion_deg:v.length===4?torsion(...v):null};
    if(!reciprocal&&a.length>=2&&a.every(n=>n.selector)){
        output.mcp={tool:"ariadne_measure",arguments:{path:S.input,block:S.name,atoms:a.map(n=>n.selector).join(",")}};
    }
    return output;
}
function panel(){
    const pick=$("selected"),reading=$("readout");
    $("pickbuttons").hidden=$("clear").disabled=!selected.length;
    $("empty").hidden=selected.length>0;
    pick.replaceChildren();reading.replaceChildren();
    const rows=[];
    selected.forEach((idx,j)=>{
        const n=nodes[idx],row=text("div","","pick"),column=text("div","","fill");
        column.append(text("b",vectorName(n)),text("small",description(n)));
        const remove=text("button","×");
        remove.setAttribute("aria-label","移除 "+symbol(n));remove.onclick=()=>select(idx);
        row.append(text("span",String(j+1),"badge"),column,remove);pick.append(row);
        if(n.coordination_image)rows.push(n.atom+" 位于相邻晶胞，用于补齐配位层。");
        if(n.disordered_shell)rows.push(n.atom+" 的配位层含互斥无序组，需分构型检查。");
        if(n.non_positive)rows.push(n.atom+" 的 U 张量非正定，以球形标记。");
    });
    latest=measurement();
    const values=[];
    if(selected.length===1){
        const n=nodes[selected[0]];
        if(reciprocal){
            if(n.sigma>0)values.push(["I / σ",fmt(n.I_total/n.sigma,2)]);
            const mates=byGroup.get(n.group).filter(j=>j!==n.id);
            if(mates.length)rows.push("同组贡献  "+mates.map(i=>vectorName(nodes[i])).join(" · "));
        }else{
            const h=S.polyhedra.find(v=>v.center===n.id);
            if(h)values.push(["配位体积",fmt(h.volume_A3,3)+" Å³"]);
            if(n.U_cart)values.push(["Ueq",fmt(n.U_cart.reduce((s,a,i)=>s+a[i],0)/3,5)+" Å²"]);
            if(n.line)values.push(["源文件","第 "+n.line+" 行"]);
        }
    }
    latest.distances.forEach((x,i)=>values.push([(i+1)+"–"+(i+2),fmt(x,5)+" "+unit]));
    latest.angles_deg.forEach((x,i)=>values.push(["∠ "+(i+1)+"–"+(i+2)+"–"+(i+3),Number.isFinite(x)?fmt(x,3)+"°":"未定义"]));
    if(selected.length===4)values.push(["二面角",Number.isFinite(latest.torsion_deg)?fmt(latest.torsion_deg,3)+"°":"未定义"]);
    const disorder=selected.map(j=>nodes[j].disorder).filter(g=>g&&g[1]&&g[1]!=="0");
    if(disorder.some(g=>disorder.some(h=>g[0]===h[0]&&g[1]!==h[1])))rows.push("所选点包含互斥无序组。");
    const domains=new Set(selected.map(i=>nodes[i].domain));
    if(reciprocal&&domains.size>1)rows.push("不同晶畴按各自的倒易基底叠放。跨晶畴间隔为指标空间比较。");
    for(const [name,val]of values){
        const row=text("div","","row");row.append(text("span",name),text("strong",val));reading.append(row);
    }
    reading.hidden=!values.length;
    $("note").textContent=rows.join("\n");
}
function select(i){
    if(selected.includes(i))selected=selected.filter(j=>i!==j);
    else{if(selected.length===4)selected=[];selected.push(i)}
    panel();schedule();
}
function clear(){
    selected=[];$("find").value="";$("results").hidden=true;
    panel();schedule();
}
function search(){
    const area=$("results"),value=$("find").value.trim().toLowerCase();
    area.replaceChildren();area.hidden=!value;
    if(!value)return;
    const query=value.replace(/[(),]/g," ").replace(/\s+/g," ").trim();
    let results=[];
    for(const n of visible){
        const target=reciprocal?n.hkl.join(" "):n.atom.toLowerCase();
        const full=reciprocal?"#"+n.group:vectorName(n).toLowerCase();
        let rank=-1;
        if(target===query||full===value)rank=0;
        else if(target.startsWith(query)||full.startsWith(value))rank=1;
        else if(!reciprocal&&full.includes(value))rank=2;
        if(rank>=0)results.push([rank,n]);
        if(results.length>=200&&results[0][0]===0)break;
    }
    results.sort((a,b)=>a[0]-b[0]);
    for(const [,n] of results.slice(0,30)){
        const btn=text("button","");
        btn.append(dotIcon(n.color),text("span",vectorName(n)));
        btn.onclick=()=>{select(n.id);area.hidden=true;$("find").value="";$("find").focus()};
        area.append(btn);
    }
    if(!results.length)area.append(text("p","当前视图没有匹配的点"));
}
function pickAt(x,y){
    let chosen=null,front=-Infinity,best=Infinity,closest=null;
    for(const n of visible){
        const p=pos[n.id];if(!p)continue;
        const u=x-p[0],v=y-p[1],d=u*u+v*v;
        if(d>Math.pow(Math.max(8,n.width3*scale),2))continue;
        if(d<best&&d<=64){closest=n.id;best=d}
        const dx=mul(rotm[0],u/scale),dy=mul(rotm[1],-v/scale);
        const point=add(dx,dy);
        let a=0,b=0,c=-1;
        for(const e of n.shape){
            const l2=dot(e,e),f=dot(point,e)/l2,g=dot(rotm[2],e)/l2;
            a+=g*g;b+=f*g;c+=f*f;
        }
        const det=b*b-a*c;
        if(det>=0){
            const z=p[2]+(Math.sqrt(det)-b)/a;
            if(z>front){chosen=n.id;front=z}
        }
    }
    return chosen??closest;
}
function rotate(dx,dy){
    const x=dx*.008,y=dy*.008,c=Math.cos(x),s=Math.sin(x),e=Math.cos(y),f=Math.sin(y);
    rotm=mult([[c,0,s],[f*s,e,-f*c],[-e*s,f,e*c]],rotm);
    $("bar").querySelectorAll("button").forEach(b=>b.classList.remove("active"));
    schedule();
}
function zoomAt(x,y,k){
    const old=zoom;
    zoom=clamp(zoom*k,.12,90);
    const r=zoom/old;
    pan=[pan[0]*r+(x-W/2)*(1-r),pan[1]*r+(y-Ht/2-6)*(1-r)];
    schedule();
}
function setView(name){
    if(name==="初始"){
        rotm=S.camera;zone=S.zone;
    }else{
        const id="abc".indexOf(name[0]),star=name.length>1;
        const basis=star?S.reciprocal_basis:S.basis;
        rotm=camera(basis[id],basis[(id+1)%3]);
        if(reciprocal)zone=identity[id];
    }
    $("bar").querySelectorAll("button").forEach(b=>b.classList.toggle("active",b.textContent===name));
    syncVisibility(true);
}
function download(blob,suffix){
    const href=URL.createObjectURL(blob);
    const a=document.createElement("a");a.download=(S.name||"crystal").replace(/[^\w.-]+/g,"_")+suffix;a.href=href;a.click();
    setTimeout(()=>URL.revokeObjectURL(href),3000);
}
function snapshot(){
    frame();
    const c=document.createElement("canvas");c.width=canvas.width;c.height=canvas.height;
    const v=c.getContext("2d");v.fillStyle="#fff";v.fillRect(0,0,c.width,c.height);
    if(gpu)v.drawImage($("solid"),0,0);v.drawImage(canvas,0,0);
    c.toBlob(blob=>{if(blob)download(blob,".png")},"image/png");
}
function focusSelected(){
    if(!selected.length)return;
    const pivot=center(selected.map(i=>nodes[i].p)),q=xy(pivot);
    pan=[pan[0]+W/2-q[0],pan[1]+Ht/2-q[1]];
    let span=reciprocal?.06:1.8;
    for(const idx of selected)span=Math.max(span,norm(sub(nodes[idx].p,pivot))+nodes[idx].width3);
    const f=clamp(extent/span*.69,.25,30);
    zoomAt(W/2,Ht/2,f/zoom);
}
let press=null;
const pointers=new Map();
const distance=()=>{const [a,b]=[...pointers.values()];return Math.hypot(a[0]-b[0],a[1]-b[1])};
canvas.onpointerdown=e=>{
    if(e.button!==0&&e.button!==1)return;
    canvas.setPointerCapture(e.pointerId);
    pointers.set(e.pointerId,[e.offsetX,e.offsetY]);
    press={x:e.offsetX,y:e.offsetY,total:pointers.size>1?10:0,pan:e.shiftKey||e.button===1};
    $("hover").hidden=true;hovered=null;
};
canvas.onpointermove=e=>{
    const x=e.offsetX,y=e.offsetY;
    if(press&&pointers.has(e.pointerId)){
        if(pointers.size>1){
            const prev=distance();pointers.set(e.pointerId,[x,y]);
            if(prev>1)zoomAt(W/2,Ht/2,distance()/prev);
            return;
        }
        const dx=x-press.x,dy=y-press.y;
        press.x=x;press.y=y;press.total+=Math.abs(dx)+Math.abs(dy);
        pointers.set(e.pointerId,[x,y]);
        if(press.pan){pan[0]+=dx;pan[1]+=dy;schedule()}
        else if(press.total>3)rotate(dx,dy);
    }else if(e.pointerType!=="touch"){
        const id=pickAt(x,y),tip=$("hover");
        if(id!==hovered){hovered=id;schedule()}
        tip.hidden=id===null;
        if(id!==null){
            const n=nodes[id];
            tip.textContent=vectorName(n)+"\n"+description(n);
            tip.style.left=Math.max(4,Math.min(W-tip.offsetWidth-7,x+15))+"px";
            tip.style.top=Math.max(4,Math.min(Ht-tip.offsetHeight-7,y+15))+"px";
        }
    }
};
canvas.onpointerleave=()=>{hovered=null;$("hover").hidden=true;schedule()};
canvas.onpointercancel=()=>{pointers.clear();press=null};
canvas.onpointerup=e=>{
    if(!pointers.has(e.pointerId))return;
    if(press&&press.total<=3){
        const id=pickAt(e.offsetX,e.offsetY);
        if(id!==null)select(id);
    }
    pointers.delete(e.pointerId);
    if(!pointers.size)press=null;
    else{const [x,y]=pointers.values().next().value;press={x,y,total:8}}
};
canvas.addEventListener("wheel",e=>{
    e.preventDefault();zoomAt(e.offsetX,e.offsetY,Math.exp(-.0016*e.deltaY));
},{passive:false});
document.addEventListener("keydown",e=>{
    if(["INPUT","SELECT"].includes(e.target.tagName)){
        if(e.key==="Escape"){$("results").hidden=true;e.target.blur()}
        return;
    }
    if(e.ctrlKey||e.metaKey||e.altKey)return;
    const key=e.key.toLowerCase();
    if(key==="escape")clear();
    else if(key==="r")setView("初始");
    else if(key==="+"||key==="="||key==="-")zoomAt(W/2,Ht/2,key==="-"?.8:1.25);
    else if(key.startsWith("arrow")){
        e.preventDefault();rotate(key==="arrowleft"?-16:key==="arrowright"?16:0,key==="arrowup"?-16:key==="arrowdown"?16:0);
    }
});
$("reset").onclick=()=>setView("初始");
$("clear").onclick=clear;
$("focus").onclick=focusSelected;
$("snapshot").onclick=snapshot;
$("export").onclick=()=>download(new Blob([JSON.stringify(latest,null,2)+"\n"],{type:"application/json"}),"-selection.json");
$("copy").onclick=async()=>{
    const msg=JSON.stringify(latest.mcp||latest,null,2);
    try{await navigator.clipboard.writeText(msg);$("status").textContent=latest.mcp?"已复制 MCP 测量参数":"已复制选点信息"}
    catch{const t=document.createElement("textarea");t.value=msg;$("pickbuttons").after(t);t.focus();t.select();t.onblur=()=>t.remove()}
};
$("find").oninput=search;
$("find").onkeydown=e=>{
    if(e.key==="Enter"){$("results").querySelector("button")?.click();e.preventDefault()}
    if(e.key==="ArrowDown"){$("results").querySelector("button")?.focus();e.preventDefault()}
};
document.addEventListener("pointerdown",e=>{if(!$("searcharea").contains(e.target))$("results").hidden=true});
for(const field of ["style","cell","hydrogens","labels","bonds","domain","slice","layer","class","prob"]){
    $(field).oninput=()=>{syncVisibility(field==="cell"||field==="style");search()};
}
document.title=S.name+" · Ariadne Do";
$("type").textContent=reciprocal?"倒易空间":"晶体结构";
$("name").textContent=S.name&&S.name!==S.input?S.input+" · "+S.name:S.input;
for(const [i,k]of ["a","b","c","α","β","γ"].entries()){
    const entry=text("span","");
    entry.append(text("b",k),fmt(S.cell[i],i>2?3:5)+(i>2?"°":" Å"));
    $("cells").append(entry);
}
$("render").textContent=gpu?"WebGL 2":"Canvas";
$("direct").hidden=reciprocal;$("reciprocal").hidden=!reciprocal;
$("style").value=reciprocal?"ball":S.style;
$("prob").value=S.probability;
$("cell").checked=S.packing;
$("hydrogen").hidden=!nodes.some(H);
$("labels").checked=!reciprocal&&(S.labels==="all"||(S.labels==="auto"&&nodes.length<70&&!S.packing));
if(reciprocal){
    $("find").placeholder="输入 h k l 或 #观测组号";
    $("origin").textContent=S.origin;
    $("domainrow").hidden=!S.overlap;
    $("class").querySelector('[value="overlap"]').hidden=!S.overlap;
    $("obsnote").textContent=S.overlap?"各晶畴按自身指标叠放。点大小表示观测组总强度，选点同步标出同组贡献。":"点大小按强度绝对值缩放，保留强度符号。";
    $("layer").value=S.layer;
    $("slice").checked=S.layer!==0;
    for(const d of [...new Set(nodes.map(n=>n.domain))].sort((a,b)=>a-b)){
        const option=text("option","晶畴 "+d);option.value=d;$("domain").append(option);
    }
}
const reflectionKey=[[S.overlap?"晶畴 1":"正强度","#7251c5"]];
if(S.overlap){
    reflectionKey.push(["晶畴 2","#367cce"]);
    if(nodes.some(n=>n.domain>2))reflectionKey.push(["其余晶畴","#ba7d15"]);
}
reflectionKey.push(["负强度","#b55c8e"],["消光位置","#c63c25"]);
for(const [name,color] of reciprocal?reflectionKey:
        [...new Map(nodes.map(n=>[n.element,n.color])).entries()].sort(([a],[b])=>a.localeCompare(b))){
    const item=text("span",name);item.prepend(dotIcon(color));$("legend").append(item);
}
for(const name of reciprocal?["初始","a","b","c"]:["初始","a","b","c","a*","b*","c*"]){
    const btn=text("button",name);btn.onclick=()=>setView(name);$("bar").append(btn);
}
new ResizeObserver(resize).observe(stage);
$("solid").addEventListener("webglcontextlost",e=>{e.preventDefault();gpu=null;$("render").textContent="Canvas";schedule()});
resize();setView("初始");
})();
