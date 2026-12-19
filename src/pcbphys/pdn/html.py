"""Standalone, offline, read-only report. No browser access to the design file."""

from ..review import json_for_html
from .contract import verify


def render_html(report: dict) -> str:
    verify(report)
    if report["probes"] and "frequency_hz" not in report:
        raise ValueError("Render from a report with frequency curves")
    return _PAGE.replace("__DATA__", json_for_html(report))


_PAGE = r"""<!doctype html>
<html lang="zh-CN"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; script-src 'unsafe-inline'; style-src 'unsafe-inline'; base-uri 'none'; form-action 'none'">
<title>PCBPhys · 电源网络频域评测</title>
<style>
:root{--ink:#132d38;--dim:#516974;--teal:#007568;--red:#bb4129;--line:#d7e2e0;
 --bg:#f4f7f6;--blue:#2857aa;--amber:#87531b;--paper:#fff}
*{box-sizing:border-box}body{margin:0;color:var(--ink);background:var(--bg);
 font:15px/1.55 "Segoe UI","Microsoft YaHei",sans-serif;font-variant-numeric:tabular-nums}
main{max-width:1250px;margin:auto;padding:28px clamp(14px,3vw,40px)}
header,.row,nav,.legend{display:flex;align-items:center;justify-content:space-between;gap:12px;flex-wrap:wrap}
header{padding-bottom:18px;border-bottom:1px solid #bccfcc}
.brand{display:flex;gap:12px;align-items:center;color:var(--teal);font-weight:700;font-size:20px}
.brand svg{width:36px;height:36px}.tag{font-size:13px;letter-spacing:.045em;font-weight:600;color:var(--dim)}
#verdict{padding:6px 13px;font-size:14px;border-radius:4px;background:#e7eeef;font-weight:650}
#verdict.fail{background:#fbe6e0;color:var(--red)}#verdict.pass{background:#d8f0eb;color:#006558}
h1,h2,p{margin:0;overflow-wrap:anywhere}h1{font-size:clamp(22px,3vw,32px);line-height:1.34;margin:22px 0 5px}
h2{font-size:17px;font-weight:650}p,.sub,footer,.legend{color:var(--dim);font-size:14px}
nav{justify-content:flex-start;margin:20px 0 16px;gap:8px}
button{color:var(--ink);background:var(--paper);border:1px solid #bbcfcf;border-radius:6px;cursor:pointer;
 font:inherit;overflow-wrap:anywhere;padding:7px 13px;min-height:38px}
button[aria-pressed="true"]{background:var(--ink);border-color:var(--ink);color:white}
button:hover{box-shadow:inset 0 0 0 1px var(--teal)}button:focus-visible{outline:3px solid #4082cf}
.grid{display:grid;grid-template-columns:minmax(0,1.8fr) minmax(300px,1fr);gap:15px;align-items:stretch}
section,.card{background:var(--paper);border-radius:10px;border:1px solid var(--line);padding:20px;min-width:0}
.stats{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:12px;margin:18px 0}
.stat{border-left:2px solid var(--line);padding-left:12px;min-width:0}
.stat:first-child{border-color:var(--teal)}strong{display:block;font:600 clamp(18px,2.2vw,26px)/1.5 "Segoe UI",sans-serif}
.small,.stat span{font-size:13px;color:var(--dim);overflow-wrap:anywhere}
.fail{color:var(--red)}.pass{color:var(--teal)}.inconclusive{color:var(--amber)}
.legend{justify-content:flex-start;gap:17px;font-size:13px}
.legend i{display:inline-block;width:19px;margin-right:5px;border-top:3px solid var(--teal);vertical-align:middle}
.legend i.dash{border-top:2px dashed var(--blue)}.legend i.fill{border:0;background:#fbd9ce;height:10px}
svg.plot{display:block;width:100%;overflow:visible}#chart{cursor:crosshair;touch-action:pan-y}#board{margin:10px 0}
input[type=range]{accent-color:var(--teal);width:100%;margin:8px 0 4px}
#cursor{font-size:14px;line-height:1.7;background:var(--bg);border-radius:5px;padding:9px 12px;overflow-wrap:anywhere}
#loc{padding:10px 0;border-top:1px solid var(--line);overflow-wrap:anywhere}
#loc b{display:block;margin-bottom:4px}#bands{margin-top:15px}#list{display:grid;gap:6px;margin:14px 0 4px}
#list button{display:flex;text-align:left;flex-wrap:wrap;justify-content:space-between;gap:6px;padding:9px 13px}
footer{margin:16px 0 4px;line-height:1.8}.row>*,#origin{overflow-wrap:anywhere}
details{margin-top:14px}summary{cursor:pointer;font-weight:600}
pre{white-space:pre-wrap;word-break:break-all;max-height:400px;overflow:auto;font-size:12px;background:white;padding:15px}
[hidden]{display:none!important}@media(max-width:850px){.grid{grid-template-columns:1fr}#board{max-width:450px;margin:12px auto}}
@media(max-width:540px){main{padding:16px 12px}section,.card{padding:15px 13px}.stat{padding-left:6px}
 .stats{gap:4px}.stat span,.small{font-size:12px}.tag{font-size:11px}.legend{gap:10px}strong{font-size:17px}
 nav button{padding:6px 9px;font-size:14px}.brand{font-size:18px}.row{gap:8px}.stat strong{overflow-wrap:anywhere}}
@media print{body{background:white}main{padding:0}nav,input,details{display:none}.grid{grid-template-columns:1.7fr 1fr}}
</style></head>
<body><main>
<header><div class="brand"><svg viewBox="0 0 40 40" aria-hidden="true"><rect width="40" height="40" rx="9" fill="#007568"/>
<path d="M5 24H12L17 10L23 30L28 16H35" stroke="white" fill="none" stroke-width="3" stroke-linejoin="round"/></svg>
PCBPhys <span class="tag">电源完整性</span></div><span id="verdict"></span></header>
<h1 id="title"></h1><p id="summary"></p>
<nav id="probes" aria-label="观测端口"></nav>
<div id="analysis"><div class="grid">
<section><div class="row"><h2 id="curveTitle">阻抗幅值</h2><span id="mode" class="sub"></span></div>
<div class="stats">
<div class="stat"><span>最大超限比</span><strong id="ratio"></strong></div>
<div class="stat"><span>对应频率</span><strong id="frequency"></strong></div>
<div class="stat"><span>对应阻抗</span><strong id="value"></strong></div>
</div>
<div class="legend"><span><i></i>计算幅值</span><span><i class="dash"></i>目标阻抗</span><span><i class="fill"></i>名义超标</span></div>
<svg class="plot" id="chart" role="img" aria-label="双对数阻抗曲线"></svg>
<div id="cursor" aria-live="polite"></div>
<input id="index" type="range" aria-label="按频率查看采样点" min="0" step="1">
<div class="row small"><span id="first"></span><span>拖动查看频点</span><span id="last"></span></div>
</section>
<section><div class="row"><h2>观测位置</h2><span id="layers" class="sub"></span></div>
<svg class="plot" id="board" role="img" aria-label="平面对与端口投影"></svg>
<div id="loc"></div><p id="explanation"></p></section></div>
<section id="bands"><div class="row"><h2>名义超标频段</h2><span class="sub">选择频段查看峰值</span></div><div id="list"></div>
<p class="small">起止取实际采样点。仅当至少一个频点扣除空间截断上界和数值余量后仍超标，才标记观测端口。</p>
</section></div>
<div class="card" id="refusal" hidden></div>
<footer><p id="quality"></p><p id="origin"></p>
相邻矩形平面对 · 均匀端口 · 磁壁边界 · 线性无源端接。离散扫频可能遗漏窄峰，结果不含芯片、稳压器闭环或实测校准。
<details><summary>输入参数和计算依据</summary><pre id="details"></pre></details>
</footer><noscript>请允许本地 JavaScript 以查看交互曲线。</noscript>
</main>
<script type="application/json" id="report">__DATA__</script>
<script>
'use strict';
const el=id=>document.getElementById(id), put=(id,v)=>{el(id).textContent=v};
const r=JSON.parse(el('report').textContent), t=r.task, pl=t.plane, F=r.frequency_hz;
const verdict={fail:'检测到超标',pass:'采样点通过',inconclusive:'暂不判定'};
const fmt=(v,n=4)=>v===null?'未收敛':Number(v.toPrecision(n)).toString();
const hz=x=>x>=1e9?fmt(x/1e9)+' GHz':x>=1e6?fmt(x/1e6)+' MHz':x>=1e3?fmt(x/1e3)+' kHz':fmt(x)+' Hz';
const ohm=x=>x>=1000?fmt(x/1000)+' Ω':fmt(x)+' mΩ';
const svg=(parent,tag,attrs,text)=>{
 let a=document.createElementNS('http://www.w3.org/2000/svg',tag);
 for(const [key,v] of Object.entries(attrs))a.setAttribute(key,v);
 if(text!==undefined)a.textContent=text;parent.append(a);return a;
};
const line=(p,a,b,c,d,color,w=1)=>svg(p,'line',{x1:a,y1:b,x2:c,y2:d,stroke:color,'stroke-width':w});
const label=(p,x,y,text,anchor='middle',color='#516974',size=13)=>svg(p,'text',{x,y,'text-anchor':anchor,fill:color,'font-size':size},text);
const port=id=>t.ports.find(p=>p.id===id);
put('title',r.name);put('verdict',verdict[r.verdict]);el('verdict').className=r.verdict;
put('summary',pl.power_net+' / '+pl.return_net+'　·　'+pl.size_mm.map(x=>fmt(x,5)).join(' × ')+' mm　·　介质厚 '+fmt(pl.dielectric_mm)+' mm　·　'+t.ports.length+' 个端口');
const layerName=id=>r.board?.layer_order?.includes(Number(id))?'L'+(1+r.board.layer_order.indexOf(Number(id)))+' (ID '+id+')':id;
put('layers',pl.layers.map(layerName).join(' / '));put('origin',r.board?'嘉立创 EDA · '+r.board.title+' · 焊盘为平面投影端口，未推断实际电气连接。'+pl.source:pl.source);
put('details',JSON.stringify({task:t,quality:r.quality,backend:r.backend,task_sha256:r.task_sha256,board:r.board},null,2));
let picked=0, readAt;
function board(probe){
 let box=el('board'); box.replaceChildren(); box.setAttribute('viewBox','0 0 360 246');
 const [a,b]=pl.size_mm,[ox,oy]=pl.origin_mm,k=Math.min(290/a,178/b),w=k*a,h=k*b,x0=(360-w)/2,y0=(226-h)/2;
 const up=r.board?.y_axis==='up',x=m=>x0+(m-ox)*k,y=m=>y0+(up?b-m+oy:m-oy)*k;
 svg(box,'rect',{x:x0,y:y0,width:w,height:h,rx:2,fill:'#e7f4f0',stroke:'#277c70','stroke-width':1.4});
 for(let i=1;i<5;i++){
  line(box,x0+i*w/5,y0,x0+i*w/5,y0+h,'#c8ded8');line(box,x0,y0+i*h/5,x0+w,y0+i*h/5,'#c8ded8');
 }
 label(box,180,y0-9,fmt(a)+' mm');label(box,180,y0+h+25,'X →　Y '+(up?'↑':'↓')+'　·　'+fmt(a)+' × '+fmt(b)+' mm');
 let points=t.ports.slice().sort((p,q)=>Number(p.id===probe.observe)-Number(q.id===probe.observe));
 for(let p of points){
  const cx=x(p.at_mm[0]),cy=y(p.at_mm[1]),isRx=p.id===probe.observe,isTx=p.id===probe.drive;
  const ink=isRx?(probe.verdict==='fail'?'#bb4129':'#007568'):isTx?'#2857aa':'#6e8589';
  const g=svg(box,'g',{});svg(g,'title',{},p.id+' · '+p.at_mm.join(', ')+' mm');
  svg(g,'rect',{x:cx-k*p.size_mm[0]/2,y:cy-k*p.size_mm[1]/2,width:k*p.size_mm[0],height:k*p.size_mm[1],fill:ink,opacity:.3});
  if(isRx)svg(g,'circle',{cx,cy,r:12,fill:'none',stroke:ink,'stroke-width':1.7});
  svg(g,'circle',{cx,cy,r:isRx||isTx?5.8:3.4,fill:ink,stroke:'white','stroke-width':1.5});
  if(isRx||isTx){
   const side=cx>185?-1:1;
   const tip=label(g,cx+15*side,cy+5,p.id.length>14?p.id.slice(0,12)+'…':p.id,side>0?'start':'end',ink,14);
   tip.setAttribute('font-weight',650);tip.setAttribute('paint-order','stroke');tip.setAttribute('stroke','#e7f4f0');tip.setAttribute('stroke-width',3);
  }
 }
 const rx=port(probe.observe),tx=port(probe.drive),loc=el('loc');loc.replaceChildren();
 const coord=p=>p.id+' ('+p.at_mm.map(x=>fmt(x,7)).join(', ')+') mm';
 const b1=document.createElement('b');b1.className=probe.verdict;b1.textContent='观测　'+coord(rx);loc.append(b1);
 loc.append(document.createTextNode(probe.drive===probe.observe?'在同一端口注入电流':'注入　'+coord(tx)));
 put('explanation',probe.verdict==='fail'?'圆环表示观测到超标的位置。此结果不能单独确定哪颗元件导致超标。':'圆环标注当前观测端口。坐标基于输入平面的投影。');
}
function chart(probe){
 const s=el('chart'), curve=probe.curve, z=curve.abs_mohm, g=curve.target_mohm;
 s.replaceChildren(); const mobile=s.clientWidth<490,W=mobile?380:674,H=mobile?260:306,L=mobile?64:78,T=32,R=W-17,B=H-37;
 s.setAttribute('viewBox','0 0 '+W+' '+H);
 const log=Math.log10, l0=log(F[0]),l1=log(F.at(-1)),X=f=>L+(log(f)-l0)/(l1-l0)*(R-L);
 const positive=z.concat(g).filter(v=>v>0);
 const bottom=log(Math.min(...positive)),top=log(Math.max(...positive)),pad=Math.max(.12,(top-bottom)*.09);
 const y0=bottom-pad,y1=top+pad,Y=v=>B-(Math.max(y0,log(v))-y0)/(y1-y0)*(B-T);
 label(s,L,T-12,'|Z|  /  mΩ','start');label(s,R,T-12,'f  /  Hz','end');
 for(let i=0;i<=5;i++){
  const val=10**(y0+(y1-y0)*i/5),y=Y(val);line(s,L,y,R,y,'#dce6e5');label(s,L-8,y+4,fmt(val,3),'end');
 }
 const count=mobile?3:5;
 for(let i=0;i<=count;i++){
  const v=10**(l0+(l1-l0)*i/count),xx=X(v);
  line(s,xx,T,xx,B,'#e5edeb');label(s,xx,B+22,hz(v).replace(' Hz','').replace('Hz',''),i===0?'start':i===count?'end':'middle');
 }
 const path=values=>F.map((f,i)=>(i?'L':'M')+X(f).toFixed(2)+' '+Y(values[i]).toFixed(2)).join('');
 const excess=z.map((a,i)=>Math.max(g[i],a));
 const area=path(excess)+F.map((_,j)=>'L'+X(F[F.length-j-1]).toFixed(2)+' '+Y(g[g.length-j-1]).toFixed(2)).join('')+'Z';
 svg(s,'path',{d:area,fill:'#fbd9ce',opacity:.84});
 svg(s,'path',{d:path(g),fill:'none',stroke:'#2857aa','stroke-width':2,'stroke-dasharray':'6 4'});
 svg(s,'path',{d:path(z),fill:'none',stroke:'#007568','stroke-width':2.6,'stroke-linejoin':'round'});
 const guide=line(s,0,T,0,B,'#667b85');guide.setAttribute('stroke-dasharray','3 3');
 const cursor=svg(s,'circle',{r:5.2,stroke:'white','stroke-width':2});
 const input=el('index');input.max=F.length-1;
 readAt=i=>{
  input.value=i;const ratio=z[i]/g[i],f=F[i],x=X(f),y=Y(z[i]),bound=curve.spatial_bound_mohm[i];
  guide.setAttribute('x1',x);guide.setAttribute('x2',x);cursor.setAttribute('cx',x);cursor.setAttribute('cy',y);
  cursor.setAttribute('fill',ratio>1?'#bb4129':'#007568');
  put('cursor',hz(f)+'　|Z| '+ohm(z[i])+'　目标 '+ohm(g[i])+'　比值 '+fmt(ratio)+'×　空间截断上界 '+(bound===null?'未收敛':ohm(bound)));
  input.setAttribute('aria-valuetext',el('cursor').textContent);
 };
 input.oninput=()=>readAt(Number(input.value));
 const seek=e=>{
  const x=new DOMPoint(e.clientX,e.clientY).matrixTransform(s.getScreenCTM().inverse()).x;
  const q=l0+(x-L)/(R-L)*(l1-l0);let lo=0,hi=F.length-1;
  while(lo<hi){const mid=(lo+hi)>>1;if(log(F[mid])<q)lo=mid+1;else hi=mid;}
  readAt(lo>0&&Math.abs(log(F[lo-1])-q)<Math.abs(log(F[lo])-q)?lo-1:lo);
 };
 s.onpointermove=e=>{if(e.pointerType==='mouse'||e.buttons)seek(e)};s.onpointerdown=seek;
 put('first',hz(F[0]));put('last',hz(F.at(-1)));readAt(F.indexOf(probe.worst_hz));
}
function show(which){
 picked=which;
 const p=r.probes[which];Array.from(el('probes').children).forEach((b,i)=>b.setAttribute('aria-pressed',i===which));
 put('mode',(p.kind==='self'?'自阻抗':'转移阻抗')+' · '+verdict[p.verdict]);
 put('ratio',fmt(p.worst_ratio)+'×');el('ratio').className=p.verdict;
 put('frequency',hz(p.worst_hz));put('value',ohm(p.at_worst_mohm));chart(p);board(p);
 const list=el('list');list.replaceChildren();
 for(const band of p.sampled_excess_bands){
  const b=document.createElement('button'),span=document.createElement('span');
  b.append(document.createTextNode(hz(band.first_sample_hz)+' – '+hz(band.last_sample_hz)));
  span.textContent=fmt(band.max_ratio)+'× @ '+hz(band.peak_ratio_hz)+(band.confirmed_samples?'':' · 待复核');
  span.className=band.confirmed_samples?'fail':'inconclusive';b.append(span);
  b.onclick=()=>readAt(F.indexOf(band.peak_ratio_hz));list.append(b);
 }
 if(!list.children.length)put('list',p.verdict==='pass'?'所查采样点均在目标以内。':'采样点未发现明确超标，数值余量仍需复核。');
}
if(r.probes.length){
 const q=r.quality;put('quality',q.points+' 个频点　·　最高空间模态 '+q.highest_mode_xy.join(' × ')+'　·　最大相对残差 '+q.max_scaled_residual.toExponential(2));
 r.probes.forEach((p,i)=>{const b=document.createElement('button');b.textContent=p.drive+' → '+p.observe+'　'+(p.verdict==='fail'?'超标':p.verdict==='pass'?'通过':'待复核');b.onclick=()=>show(i);el('probes').append(b)});
 show(0);let last=el('chart').clientWidth;
 window.addEventListener('resize',()=>{const w=el('chart').clientWidth;if(w!==last){last=w;const j=Number(el('index').value);chart(r.probes[picked]);readAt(j)}});
}else{
 el('analysis').hidden=true;el('refusal').hidden=false;put('refusal','评测已停止 · '+r.reason+'　'+(r.detail||''));
}
</script></body></html>"""
