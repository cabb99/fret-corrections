"use client";

import { useEffect, useMemo, useState } from "react";

type Geometry = "sphere" | "shell";
type Unit = "nm" | "Å";
type Ensemble = {
  qmc: number; quadrature: number; mean: number; sd: number;
  bins: number[]; maxR: number; difference: number;
};

const fret = (r:number, r0:number) => 1/(1+Math.pow(r/r0,6));
const clamp = (x:number,a:number,b:number) => Math.max(a,Math.min(b,x));

function halton(index:number, base:number) {
  let f=1, x=0, i=index;
  while(i>0){f/=base;x+=f*(i%base);i=Math.floor(i/base)}
  return x;
}
function direction(u:number,v:number){
  const z=2*u-1, a=2*Math.PI*v, q=Math.sqrt(Math.max(0,1-z*z));
  return [q*Math.cos(a),q*Math.sin(a),z];
}
function makeRadialSampler(kind:Geometry,radius:number,sigma:number){
  if(kind==="sphere") return (u:number)=>radius*Math.cbrt(u);
  const n=320,max=radius+5*sigma,cdf=Array(n);let total=0;
  for(let i=0;i<n;i++){
    const r=max*(i+.5)/n;
    total+=r*r*Math.exp(-.5*((r-radius)/sigma)**2);
    cdf[i]=total;
  }
  return (u:number)=>{
    const target=u*total;let lo=0,hi=n-1;
    while(lo<hi){const mid=(lo+hi)>>1;if(cdf[mid]<target)lo=mid+1;else hi=mid}
    return max*(lo+.5)/n;
  };
}

function qmcEnsemble(kind:Geometry,radius:number,sigma:number,d:number,r0:number,n=6500){
  const sample=makeRadialSampler(kind,radius,sigma);
  let sumE=0,sumR=0,sumR2=0; const distances=Array(n);
  for(let i=1;i<=n;i++){
    const rd=sample(halton(i,2));
    const ra=sample(halton(i,3));
    const ud=direction(halton(i,5),halton(i,7));
    const ua=direction(halton(i,11),halton(i,13));
    const dx=d+ra*ua[0]-rd*ud[0],dy=ra*ua[1]-rd*ud[1],dz=ra*ua[2]-rd*ud[2];
    const r=Math.sqrt(dx*dx+dy*dy+dz*dz);
    distances[i-1]=r;sumE+=fret(r,r0);sumR+=r;sumR2+=r*r;
  }
  return {efficiency:sumE/n,mean:sumR/n,sd:Math.sqrt(sumR2/n-(sumR/n)**2),distances};
}

function fretPrimitive(x:number){
  return Math.log(x+1)/3-Math.log(x*x-x+1)/6+
    Math.atan((2*x-1)/Math.sqrt(3))/Math.sqrt(3);
}
function angularAverage(d:number,q:number,r0:number){
  if(d*q<1e-10)return fret(Math.sqrt(d*d+q*q),r0);
  const y0=(d-q)*(d-q)/(r0*r0),y1=(d+q)*(d+q)/(r0*r0);
  return r0*r0*(fretPrimitive(y1)-fretPrimitive(y0))/(4*d*q);
}
function radialNodes(kind:Geometry,radius:number,sigma:number,nr:number){
  const max=kind==="sphere"?radius:radius+5*sigma;
  const raw=Array(nr).fill(0).map((_,i)=>{
    const r=max*(i+.5)/nr;
    const w=kind==="sphere"?r*r:r*r*Math.exp(-.5*((r-radius)/sigma)**2);
    return {r,w};
  });
  const z=raw.reduce((s,x)=>s+x.w,0);raw.forEach(x=>x.w/=z);
  return raw;
}

// Independent deterministic reference integral. The final orientation
// integral is evaluated exactly with the antiderivative of 1/(1+x³).
function quadratureEfficiency(kind:Geometry,radius:number,sigma:number,d:number,r0:number){
  const nr=kind==="sphere"?24:20,nc=20,raw=radialNodes(kind,radius,sigma,nr);
  let total=0;
  for(const a of raw)for(const b of raw)for(let ic=0;ic<nc;ic++){
    const c=-1+2*(ic+.5)/nc;
    const q=Math.sqrt(Math.max(0,a.r*a.r+b.r*b.r-2*a.r*b.r*c));
    total+=a.w*b.w*angularAverage(d,q,r0)/nc;
  }
  return total;
}

function correctedCurve(kind:Geometry,radius:number,sigma:number,r0:number,maxD:number){
  const nD=121;
  return Array(nD).fill(0).map((_,j)=>{
    const d=maxD*j/(nD-1);
    return {d,e:quadratureEfficiency(kind,radius,sigma,d,r0)};
  });
}

function curveMaximum(r0:number,_kind:Geometry,_radius:number,_sigma:number){
  return 3*r0;
}

function ResponseChart({kind,radius,sigma,r0,separation,unit}:{kind:Geometry;radius:number;sigma:number;r0:number;separation:number;unit:Unit}){
  const factor=unit==="nm"?1:10,maxD=curveMaximum(r0,kind,radius,sigma);
  const corrected=useMemo(()=>correctedCurve(kind,radius,sigma,r0,maxD),[kind,radius,sigma,r0,maxD]);
  const w=720,h=300,l=48,rr=18,t=18,b=42;
  const X=(d:number)=>l+(w-l-rr)*d/maxD,Y=(e:number)=>t+(h-t-b)*(1-e);
  const majorTicks=[0,1,2,3].map(x=>x*r0);
  const minorTicks=[.5,1.5,2.5].map(x=>x*r0);
  const raw=Array(150).fill(0).map((_,i)=>{const d=maxD*i/149;return`${X(d)},${Y(fret(d,r0))}`}).join(" ");
  const corr=corrected.map(x=>`${X(x.d)},${Y(x.e)}`).join(" ");
  const current=corrected.reduce((best,x)=>Math.abs(x.d-separation)<Math.abs(best.d-separation)?x:best,corrected[0]);
  return <div className="chartWrap">
    <svg className="responseChart" viewBox={`0 0 ${w} ${h}`} role="img" aria-label="Raw and geometry-corrected FRET response functions">
      {[0,.25,.5,.75,1].map(v=><g key={v}><line x1={l} x2={w-rr} y1={Y(v)} y2={Y(v)} className="gridline"/><text x={l-9} y={Y(v)+4} textAnchor="end">{v.toFixed(v===0||v===1?0:2)}</text></g>)}
      <line x1={l} x2={w-rr} y1={Y(0)} y2={Y(0)} className="xAxis"/>
      {minorTicks.map(d=><line key={`minor-${d}`} x1={X(d)} x2={X(d)} y1={Y(0)} y2={Y(0)+5} className="minorTick"/>)}
      {majorTicks.map((d,i)=><g key={`major-${d}`}><line x1={X(d)} x2={X(d)} y1={Y(0)} y2={Y(0)+9} className="majorTick"/><text x={X(d)} y={Y(0)+22} textAnchor={i===0?"start":i===3?"end":"middle"}>{(d*factor).toFixed(unit==="nm"?1:0)}</text></g>)}
      <polyline points={raw} className="rawCurve"/><polyline points={corr} className="correctedCurve"/>
      <line x1={X(separation)} x2={X(separation)} y1={Y(0)} y2={Y(current.e)} className="currentLine"/>
      <circle cx={X(separation)} cy={Y(current.e)} r="6" className="currentDot"/>
      <text x={(l+w-rr)/2} y={h-7} textAnchor="middle">Anchor separation ({unit})</text>
      <text x="13" y="145" textAnchor="middle" transform="rotate(-90 13 145)">Expected efficiency</text>
    </svg>
    <div className="legend"><span className="rawKey">Point dyes · E(D)</span><span className="corrKey">Accessible-volume corrected · ⟨E⟩(D)</span></div>
  </div>
}

function DragGeometry({kind,radius,sigma,r0,separation,efficiency,onLive,onDrop}:{kind:Geometry;radius:number;sigma:number;r0:number;separation:number;efficiency:number;onLive:(d:number)=>void;onDrop:(d:number)=>void}){
  const W=900,H=360,maxD=curveMaximum(r0,kind,radius,sigma);
  // The diagonal of the box is exactly the maximum x-axis distance.
  const scale=Math.sqrt(W*W+H*H)/maxD;
  const initialY=H/2;
  const [centers,setCenters]=useState<[[number,number],[number,number]]>([[W/2-separation*scale/2,initialY],[W/2+separation*scale/2,initialY]]);
  const [drag,setDrag]=useState<0|1|null>(null);
  useEffect(()=>{if(drag===null)setCenters([[W/2-separation*scale/2,initialY],[W/2+separation*scale/2,initialY]])},[separation,scale,drag]);
  const cloudR=Math.max(4,radius*scale),band=Math.max(3,sigma*scale*2.2);
  const liveD=Math.hypot(centers[1][0]-centers[0][0],centers[1][1]-centers[0][1])/scale;
  function localField(idx:number){
    const [cx,cy]=centers[idx],other=centers[1-idx];
    if(kind==="shell"){
      return Array(112).fill(0).map((_,i)=>{
        const a=2*Math.PI*i/112,x=cx+cloudR*Math.cos(a),y=cy+cloudR*Math.sin(a);
        const e=fret(Math.hypot(x-other[0],y-other[1])/scale,r0);
        return <circle key={`h${idx}-${i}`} cx={x} cy={y} r={Math.max(3,band*.32)}
          className={idx?"acceptorHeat":"donorHeat"} style={{opacity:.002+.62*Math.pow(e,1.15)}}/>;
      });
    }
    const step=cloudR/10,cells=[];
    for(let ix=-10;ix<=10;ix++)for(let iy=-10;iy<=10;iy++){
      const dx=ix*step,dy=iy*step;
      if(dx*dx+dy*dy>cloudR*cloudR)continue;
      const x=cx+dx,y=cy+dy,e=fret(Math.hypot(x-other[0],y-other[1])/scale,r0);
      cells.push(<circle key={`h${idx}-${ix}-${iy}`} cx={x} cy={y} r={step*.72}
        className={idx?"acceptorHeat":"donorHeat"} style={{opacity:.003+.66*Math.pow(e,.95)}}/>);
    }
    return cells;
  }
  function move(e:React.PointerEvent<SVGCircleElement>,idx:0|1){
    if(drag!==idx)return;
    e.preventDefault();
    const svg=e.currentTarget.ownerSVGElement;if(!svg)return;
    const rect=svg.getBoundingClientRect();
    const x=clamp((e.clientX-rect.left)*W/rect.width,0,W);
    const y=clamp((e.clientY-rect.top)*H/rect.height,0,H);
    const next:[[number,number],[number,number]]=[[...centers[0]],[...centers[1]]] as [[number,number],[number,number]];
    next[idx]=[x,y];setCenters(next);
    onLive(Math.hypot(next[1][0]-next[0][0],next[1][1]-next[0][1])/scale);
  }
  function up(e:React.PointerEvent<SVGCircleElement>,idx:0|1){
    if(drag!==idx)return;e.currentTarget.releasePointerCapture(e.pointerId);setDrag(null);
    onDrop(liveD);
  }
  return <div className="dragStage" style={{"--eff":efficiency} as React.CSSProperties}>
    <svg viewBox={`0 0 ${W} ${H}`} role="img" aria-label="Two draggable fluorophore accessible regions">
      <defs>
        <filter id="heatSoft"><feGaussianBlur stdDeviation="4"/></filter>
      </defs>
      <line x1={centers[0][0]} y1={centers[0][1]} x2={centers[1][0]} y2={centers[1][1]} className="measureLine"/>
      <rect x={(centers[0][0]+centers[1][0])/2-48} y={(centers[0][1]+centers[1][1])/2-12} width="96" height="24" rx="12" className="distancePill"/>
      <text x={(centers[0][0]+centers[1][0])/2} y={(centers[0][1]+centers[1][1])/2+4} textAnchor="middle" className="distanceText">{liveD.toFixed(2)} nm</text>
      {centers.map(([cx,cy],idx)=><g key={idx} className="dragCloud">
        {kind==="sphere"?<circle cx={cx} cy={cy} r={cloudR} className={idx?"acceptorVolume":"donorVolume"}/>:<>
          <circle cx={cx} cy={cy} r={cloudR} className={idx?"acceptorShell":"donorShell"} style={{strokeWidth:band}}/>
          <circle cx={cx} cy={cy} r={Math.max(3,cloudR-band/2)} className="shellHole"/>
        </>}
        <g filter="url(#heatSoft)" className="localFretField">{localField(idx)}</g>
        {Array(48).fill(0).map((_,i)=>{const a=i*2.399+idx*.6,q=kind==="sphere"?cloudR*Math.sqrt((i+1)/49):cloudR+Math.sin(i*3.7)*band*.22;return <circle key={i} cx={cx+Math.cos(a)*q*.86} cy={cy+Math.sin(a)*q*.6} r="2.2" className={idx?"acceptorParticle":"donorParticle"}/>})}
        <circle cx={cx} cy={cy} r="9" className={idx?"acceptorAnchor":"donorAnchor"}/>
        <text x={cx} y={clamp(cy+cloudR+28,20,H-12)} textAnchor="middle" className="dragLabel">{idx?"ACCEPTOR":"DONOR"} · DRAG</text>
        <circle cx={cx} cy={cy} r={Math.max(34,cloudR+18)} className="hitArea"
          onPointerDown={e=>{e.preventDefault();e.currentTarget.setPointerCapture(e.pointerId);setDrag(idx as 0|1)}}
          onPointerMove={e=>move(e,idx as 0|1)} onPointerUp={e=>up(e,idx as 0|1)} onPointerCancel={e=>up(e,idx as 0|1)}/>
      </g>)}
    </svg>
    <div className="liveEfficiency"><span>Live corrected response</span><b>{(efficiency*100).toFixed(1)}%</b></div>
  </div>
}

function Histogram({bins,maxR,unit}:{bins:number[];maxR:number;unit:Unit}){
  const f=unit==="nm"?1:10,w=620,h=205,l=35,r=10,t=12,b=32,max=Math.max(...bins,1),bw=(w-l-r)/bins.length;
  return <svg className="histogram" viewBox={`0 0 ${w} ${h}`} role="img" aria-label="Quasi-random pair-distance ensemble">
    {bins.map((v,i)=><rect key={i} x={l+i*bw+.5} y={t+(h-t-b)*(1-v/max)} width={Math.max(1,bw-1)} height={(h-t-b)*v/max} className="histBar"/>)}
    <line x1={l} x2={w-r} y1={h-b} y2={h-b} className="axis"/><text x={l} y={h-10}>0</text><text x={w-r} y={h-10} textAnchor="end">{(maxR*f).toFixed(1)} {unit}</text>
  </svg>
}

export default function Home(){
  const [kind,setKind]=useState<Geometry>("shell"),[unit,setUnit]=useState<Unit>("nm");
  const [r0,setR0]=useState(5.1),[sphereRadius,setSphereRadius]=useState(2),[shellMean,setShellMean]=useState(2),[sigma,setSigma]=useState(.45);
  const [sphereMode,setSphereMode]=useState<"radius"|"volume">("radius"),[volume,setVolume]=useState(33.51);
  const [separation,setSeparation]=useState(6.5),[ensemble,setEnsemble]=useState<Ensemble|null>(null),[running,setRunning]=useState(false);
  const [copied,setCopied]=useState(false);
  useEffect(()=>{if(separation>3*r0){setSeparation(3*r0);setEnsemble(null)}},[r0,separation]);
  const effectiveRadius=kind==="shell"?shellMean:(sphereMode==="volume"?Math.cbrt(3*volume/(4*Math.PI)):sphereRadius);
  const maxDistance=curveMaximum(r0,kind,effectiveRadius,sigma);
  const liveCurve=useMemo(()=>correctedCurve(kind,effectiveRadius,sigma,r0,maxDistance),[kind,effectiveRadius,sigma,r0,maxDistance]);
  const liveEfficiency=liveCurve.reduce((best,x)=>Math.abs(x.d-separation)<Math.abs(best.d-separation)?x:best,liveCurve[0]).e;
  const f=unit==="nm"?1:10;
  const radialFormula=kind==="sphere"
    ? `p(r) = 3r^2/${effectiveRadius.toFixed(3)}^3, 0 <= r <= ${effectiveRadius.toFixed(3)}`
    : `p(r) = r^2 exp(-(r-${effectiveRadius.toFixed(3)})^2/(2*${sigma.toFixed(3)}^2))/Z, r >= 0`;
  const copyFormula=`E(r) = 1/(1+(r/${r0.toFixed(3)})^6)
${radialFormula}
q^2 = rD^2+rA^2-2*rD*rA*c
R^2 = ${separation.toFixed(3)}^2+q^2+2*${separation.toFixed(3)}*q*t
<E> = integral_0^inf integral_0^inf p(rD)p(rA) integral_-1^1 integral_-1^1 E(R) dt/2 dc/2 drA drD
F(x) = ln(x+1)/3 - ln(x^2-x+1)/6 + atan((2x-1)/sqrt(3))/sqrt(3)
angular_average(D,q) = ${r0.toFixed(3)}^2/(4*D*q) * [F((D+q)^2/${r0.toFixed(3)}^2)-F((D-q)^2/${r0.toFixed(3)}^2)]
${ensemble?`Current result: <E> = ${ensemble.quadrature.toFixed(8)} (quadrature), ${ensemble.qmc.toFixed(8)} (QMC)`:``}`;
  function invalidate(){setEnsemble(null)}
  function run(d=separation){
    setRunning(true);
    requestAnimationFrame(()=>requestAnimationFrame(()=>{
      const q=qmcEnsemble(kind,effectiveRadius,sigma,d,r0);
      const ref=quadratureEfficiency(kind,effectiveRadius,sigma,d,r0);
      const maxR=Math.max(...q.distances)*1.025,bins=Array(48).fill(0);
      q.distances.forEach(x=>bins[Math.min(47,Math.floor(x/maxR*48))]++);
      setEnsemble({qmc:q.efficiency,quadrature:ref,mean:q.mean,sd:q.sd,bins,maxR,difference:Math.abs(q.efficiency-ref)});
      setRunning(false);
    }));
  }
  const slider=(label:string,value:number,setter:(x:number)=>void,min:number,max:number,step:number)=> <label className="control">
    <span><b>{label}</b><output>{(value*f).toFixed(2)} {unit}</output></span>
    <input type="range" min={min} max={max} step={step} value={value} onChange={e=>{setter(Number(e.target.value));invalidate()}}/>
  </label>;
  return <main>
    <header>
      <div><p className="eyebrow">AN INTERACTIVE FRET EXPLAINER</p><h1>What changes when<br/>the dyes can <em>move?</em></h1></div>
      <div className="headerAside"><span className="asideLabel">In one sentence</span><p>This site shows how flexible fluorophore linkers turn one donor–acceptor distance into a range of possible distances—and how that changes the FRET response.</p><div className="unitToggle" aria-label="Length unit"><button className={unit==="nm"?"active":""} onClick={()=>setUnit("nm")}>nm</button><button className={unit==="Å"?"active":""} onClick={()=>setUnit("Å")}>Å</button></div></div>
    </header>

    <section className="introParagraph" aria-label="Why flexible linkers matter">
      <p>For two fixed dyes, a single donor–acceptor distance <i>r</i> determines the transfer efficiency through <i>E(r)=1/[1+(r/R₀)⁶]</i>. A flexible linker changes the problem: even when the attachment points remain fixed, each dye can explore a three-dimensional region, producing many possible dye–dye distances. Because the FRET response is nonlinear, evaluating the equation only at the average distance is not enough. This site instead averages <i>E(r)</i> over all allowed positions in the selected sphere or Gaussian-shell model; the green curve below shows that corrected response.</p>
    </section>

    <section className="topGrid">
      <aside className="panel modelPanel">
        <div className="panelTitle"><h2>Distribution parameters</h2></div>
        <div className="segmented"><button className={kind==="sphere"?"active":""} onClick={()=>{setKind("sphere");invalidate()}}>Solid sphere</button><button className={kind==="shell"?"active":""} onClick={()=>{setKind("shell");invalidate()}}>Gaussian shell</button></div>
        {slider("Förster radius R₀",r0,setR0,2,9,.05)}
        {kind==="sphere"?<>
          <div className="miniToggle"><button className={sphereMode==="radius"?"active":""} onClick={()=>{setSphereMode("radius");invalidate()}}>Radius</button><button className={sphereMode==="volume"?"active":""} onClick={()=>{setVolume(4*Math.PI*sphereRadius**3/3);setSphereMode("volume");invalidate()}}>Volume</button></div>
          {sphereMode==="radius"?slider("Sphere radius",sphereRadius,setSphereRadius,.1,5,.05):<label className="control"><span><b>Sphere volume</b><output>{volume.toFixed(1)} nm³</output></span><input type="range" min=".1" max="523.6" step=".1" value={volume} onChange={e=>{setVolume(Number(e.target.value));invalidate()}}/></label>}
        </>:<>{slider("Shell radius μ",shellMean,setShellMean,.1,5,.05)}{slider("Shell width σ",sigma,setSigma,.05,2,.025)}</>}
        <div className="equationNote"><b>{kind==="sphere"?"Uniform volume":"Gaussian shell density"}</b><p>{kind==="sphere"?"p(r)=3r²/R³,  0≤r≤R":"p(r) ∝ r² exp[−(r−μ)²/(2σ²)]"}</p></div>
      </aside>
      <section className="panel responsePanel">
        <div className="panelTitle"><h2>Predicted transfer response</h2><small>fixed point vs accessible-volume average</small></div>
        <ResponseChart kind={kind} radius={effectiveRadius} sigma={sigma} r0={r0} separation={separation} unit={unit}/>
      </section>
    </section>

    <section className="panel experimentPanel">
      <div className="panelTitle"><h2>Spatial model</h2><small>drag either attachment point · release to sample</small></div>
      <DragGeometry kind={kind} radius={effectiveRadius} sigma={sigma} r0={r0} separation={separation} efficiency={liveEfficiency}
        onLive={d=>{setSeparation(d);setEnsemble(null)}} onDrop={d=>{setSeparation(d);run(d)}}/>
      <div className="experimentBar">
        <div><span>Anchor separation</span><b>{(separation*f).toFixed(2)} {unit}</b></div>
        <p>The directional brightness field shows local transfer propensity: each displayed point follows E(r) relative to the opposite anchor. Release either dye to sample 6,500 independent position pairs.</p>
        <button className="runButton" onClick={()=>run()} disabled={running}>{running?"Calculating…":"Calculate ensemble"}</button>
      </div>
    </section>

    <section className={`results ${ensemble?"shown":""}`}>
      <article className="panel resultCard">
        <div className="panelTitle"><h2>Integrated response</h2></div>
        {ensemble?<><div className="bigResult"><span>Quasi-random ⟨E⟩</span><strong>{(ensemble.qmc*100).toFixed(2)}<i>%</i></strong></div>
          <div className="threeStats"><div><span>Mean distance</span><b>{(ensemble.mean*f).toFixed(2)} {unit}</b></div><div><span>Spread</span><b>{(ensemble.sd*f).toFixed(2)} {unit}</b></div><div><span>E(mean r)</span><b>{(fret(ensemble.mean,r0)*100).toFixed(2)}%</b></div></div></>:<Empty text="Release a dye to calculate the ensemble."/>}
      </article>
      <article className="panel ensembleCard">
        <div className="panelTitle"><h2>Pair-distance ensemble</h2><small>6,500 samples</small></div>
        {ensemble?<Histogram bins={ensemble.bins} maxR={ensemble.maxR} unit={unit}/>:<Empty text="The sampled pair distances will appear here."/>}
      </article>
      <article className="panel validationCard">
        <div className="panelTitle"><h2>Integration test</h2></div>
        {ensemble?<><div className={`testBadge ${ensemble.difference<.005?"pass":"warn"}`}>{ensemble.difference<.005?"PASS":"CHECK"}</div>
          <div className="validationRows"><p><span>Semi-analytical quadrature</span><b>{(ensemble.quadrature*100).toFixed(3)}%</b></p><p><span>Quasi-random estimate</span><b>{(ensemble.qmc*100).toFixed(3)}%</b></p><p><span>Absolute difference</span><b>{(ensemble.difference*100).toFixed(3)} pp</b></p></div>
          <small>Pass criterion: |QMC − quadrature| &lt; 0.50 percentage points.</small></>:<Empty text="The independent quadrature check runs with the ensemble."/>}
      </article>
    </section>
    <section className="formulaGrid">
      <article className="panel formulaCard">
        <div className="panelTitle"><h2>Mathematical model</h2><button className="copyButton" onClick={async()=>{await navigator.clipboard.writeText(copyFormula);setCopied(true);setTimeout(()=>setCopied(false),1400)}}>{copied?"Copied":"Copy equations"}</button></div>
        <div className="formulaBody">
          <div className="mathLead">
            <h3>Quantity being predicted</h3>
            <p>The observable is the expectation of the instantaneous Förster efficiency over all allowed donor and acceptor positions—not the efficiency evaluated at a mean distance.</p>
            <p className="formulaLine">E(r) = 1 / [1 + (r/R₀)⁶]</p>
          </div>

          <div className="mathSteps">
            <section><b>1</b><div><h3>Radial probability</h3><p>{kind==="sphere"?<>For a point uniformly distributed per unit volume inside a sphere of radius R, the normalized radial density already includes the spherical Jacobian:</>:<>For a Gaussian shell, the radial density is a Gaussian in radius multiplied by the spherical Jacobian and normalized by Z:</>}</p><p className="formulaLine">{kind==="sphere"?<>p(r) = 3r²/R³, &nbsp;0 ≤ r ≤ R</>:<>p(r) = r²e<sup>−(r−μ)²/(2σ²)</sup>/Z, &nbsp;r ≥ 0</>}</p></div></section>
            <section><b>2</b><div><h3>Relative displacement of the dyes</h3><p>Let r<sub>D</sub> and r<sub>A</sub> be distances from the attachment points. With c = cos γ, where γ is the angle between their displacement vectors, the magnitude q of their difference vector is</p><p className="formulaLine">q² = r<sub>D</sub>² + r<sub>A</sub>² − 2r<sub>D</sub>r<sub>A</sub>c.</p></div></section>
            <section><b>3</b><div><h3>Instantaneous donor–acceptor distance</h3><p>Let D be the anchor–anchor distance and t = cos θ, where θ is the angle between the anchor vector and the dye difference vector. Then</p><p className="formulaLine">ℛ² = D² + q² + 2Dqt.</p></div></section>
          </div>

          <div className="masterBlock">
            <h3>Accessible-volume-corrected efficiency</h3>
            <p className="masterFormula">⟨E⟩(D) = ∫<sub>0</sub><sup>∞</sup>dr<sub>D</sub> p(r<sub>D</sub>) ∫<sub>0</sub><sup>∞</sup>dr<sub>A</sub> p(r<sub>A</sub>) · ½∫<sub>−1</sub><sup>1</sup>dc · ½∫<sub>−1</sub><sup>1</sup>dt · E(ℛ)</p>
            <p>The factors ½ arise because c and t are uniformly distributed on [−1,1] for independent isotropic three-dimensional orientations. For the solid sphere, the radial integrals terminate at R rather than infinity.</p>
          </div>

          <div className="analyticReduction">
            <h3>Semi-analytical reduction used by this site</h3>
            <p>For fixed D and q, define x = ℛ²/R₀². Since E(ℛ)=1/(1+x³), the t integral has an exact antiderivative:</p>
            <p className="formulaLine">F(x) = ⅓ ln(x+1) − ⅙ ln(x²−x+1) + 1/√3 tan⁻¹[(2x−1)/√3]</p>
            <p className="formulaLine">½∫<sub>−1</sub><sup>1</sup>E(ℛ)dt = R₀²/[4Dq] · [F((D+q)²/R₀²) − F((D−q)²/R₀²)].</p>
            <p>The application evaluates this angular dimension analytically and applies deterministic quadrature only to r<sub>D</sub>, r<sub>A</sub>, and c. The 6,500-pair quasi-random calculation is separate: it produces the distance histogram and checks the reduced integral.</p>
          </div>

          <div className="assumptions">
            <h3>Model assumptions</h3>
            <ul><li>Donor and acceptor positions are independent.</li><li>Each distribution is isotropic around its attachment point.</li><li>The same radial model is used for both dyes.</li><li>R₀ contains the assumed orientational factor; κ² is not integrated separately.</li><li>Macromolecular excluded volume and dye–surface interactions are not included.</li></ul>
          </div>
        </div>
        <div className="parameterStrip"><span>R₀ = {r0.toFixed(2)} nm</span><span>D = {separation.toFixed(2)} nm</span><span>{kind==="sphere"?`R = ${effectiveRadius.toFixed(2)} nm`:`μ = ${effectiveRadius.toFixed(2)} nm · σ = ${sigma.toFixed(2)} nm`}</span><b>{ensemble?`⟨E⟩ = ${(ensemble.quadrature*100).toFixed(3)}%`:"Run the ensemble for a result"}</b></div>
      </article>
      <aside className="panel referenceCard">
        <div className="panelTitle"><h2>Related approaches</h2></div>
        <div className="referenceList">
          <a href="https://pubs.acs.org/doi/10.1021/ja105725e" target="_blank" rel="noreferrer"><b>Sindbert et al., 2011</b><span>Accessible-volume dye/linker geometry for quantitative FRET.</span></a>
          <a href="https://pubs.rsc.org/en/content/articlelanding/2014/cp/c4cp01222d" target="_blank" rel="noreferrer"><b>Walczewska-Szewc & Corry, 2014</b><span>Dye diffusion and orientation with three computational models.</span></a>
          <a href="https://academic.oup.com/bioinformatics/article/37/21/3953/6363783" target="_blank" rel="noreferrer"><b>Steffen et al., 2021 · FRETraj</b><span>Accessible-contact volumes and FRET-distribution prediction.</span></a>
          <div className="futureNote"><b>Possible next correction: excluded volume</b><p>AV/ACV methods exclude dye positions that clash with the labeled biomolecule and may reweight a surface-contact layer. That needs the macromolecular surface and attachment geometry, so it is intentionally not folded into this simple isotropic correction.</p></div>
        </div>
      </aside>
    </section>
    <footer><span>FRET GEOMETRY EXPLORER</span><p>Two independent isotropic dye distributions · κ² represented through R₀</p></footer>
  </main>
}

function Empty({text}:{text:string}){return <div className="empty"><div className="emptyOrb"/><p>{text}</p></div>}
