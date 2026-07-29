"use client";

import { useMemo, useState } from "react";

type Geometry = "sphere" | "shell";
type Unit = "nm" | "A";
type Ensemble = {
  qmc: number; quadrature: number; mean: number; sd: number;
  bins: number[]; analyticBins: number[]; maxR: number; difference: number;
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
// integral is evaluated exactly with the antiderivative of 1/(1+x^3).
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

function pairDistanceBins(
  kind:Geometry,
  radius:number,
  sigma:number,
  d:number,
  maxR:number,
  bins:number,
  samples:number,
){
  const nr=kind==="sphere"?40:34,nc=72,raw=radialNodes(kind,radius,sigma,nr);
  const expected=Array(bins).fill(0);
  const binWidth=maxR/bins;
  for(const donor of raw)for(const acceptor of raw)for(let ic=0;ic<nc;ic++){
    const c=-1+2*(ic+.5)/nc;
    const q=Math.sqrt(Math.max(
      0,
      donor.r*donor.r+acceptor.r*acceptor.r-2*donor.r*acceptor.r*c,
    ));
    const weight=donor.w*acceptor.w/nc;

    if(d*q<1e-10){
      const rho=Math.sqrt(d*d+q*q);
      const bin=Math.floor(rho/binWidth);
      if(bin>=0&&bin<bins)expected[bin]+=weight;
      continue;
    }

    const low=Math.abs(d-q),high=d+q;
    const first=clamp(Math.floor(low/binWidth),0,bins-1);
    const last=clamp(Math.floor(high/binWidth),0,bins-1);
    for(let bin=first;bin<=last;bin++){
      const binLow=bin*binWidth,binHigh=(bin+1)*binWidth;
      const lo=Math.max(low,binLow),hi=Math.min(high,binHigh);
      if(hi>lo)expected[bin]+=weight*(hi*hi-lo*lo)/(4*d*q);
    }
  }
  return expected.map(x=>x*samples);
}

function correctedCurve(kind:Geometry,radius:number,sigma:number,r0:number,maxD:number){
  const nD=121;
  return Array(nD).fill(0).map((_,j)=>{
    const d=maxD*j/(nD-1);
    return {d,e:quadratureEfficiency(kind,radius,sigma,d,r0)};
  });
}

function curveMaximum(r0:number){
  return 3*r0;
}

function ResponseChart({kind,radius,sigma,r0,separation,unit}:{kind:Geometry;radius:number;sigma:number;r0:number;separation:number;unit:Unit}){
  const factor=unit==="nm"?1:10,maxD=curveMaximum(r0);
  const corrected=useMemo(()=>correctedCurve(kind,radius,sigma,r0,maxD),[kind,radius,sigma,r0,maxD]);
  const w=720,h=300,l=48,rr=18,t=18,b=42;
  const X=(d:number)=>l+(w-l-rr)*d/maxD,Y=(e:number)=>t+(h-t-b)*(1-e);
  const majorTicks=[0,1,2,3].map(x=>x*r0);
  const minorTicks=[.5,1.5,2.5].map(x=>x*r0);
  const raw=Array(150).fill(0).map((_,i)=>{const d=maxD*i/149;return`${X(d)},${Y(fret(d,r0))}`}).join(" ");
  const corr=corrected.map(x=>`${X(x.d)},${Y(x.e)}`).join(" ");
  const current=corrected.reduce((best,x)=>Math.abs(x.d-separation)<Math.abs(best.d-separation)?x:best,corrected[0]);
  return (
    <div className="chartWrap">
      <svg
        className="responseChart"
        viewBox={`0 0 ${w} ${h}`}
        role="img"
        aria-label="Raw and geometry-corrected FRET response functions"
      >
        {[0,.25,.5,.75,1].map(v=>(
          <g key={v}>
            <line
              x1={l}
              x2={w-rr}
              y1={Y(v)}
              y2={Y(v)}
              className="gridline"
            />
            <text x={l-9} y={Y(v)+4} textAnchor="end">
              {v.toFixed(v===0||v===1?0:2)}
            </text>
          </g>
        ))}

        <line x1={l} x2={w-rr} y1={Y(0)} y2={Y(0)} className="xAxis"/>

        {minorTicks.map(d=>(
          <line
            key={`minor-${d}`}
            x1={X(d)}
            x2={X(d)}
            y1={Y(0)}
            y2={Y(0)+5}
            className="minorTick"
          />
        ))}

        {majorTicks.map((d,i)=>(
          <g key={`major-${d}`}>
            <line
              x1={X(d)}
              x2={X(d)}
              y1={Y(0)}
              y2={Y(0)+9}
              className="majorTick"
            />
            <text
              x={X(d)}
              y={Y(0)+22}
              textAnchor={i===0?"start":i===3?"end":"middle"}
            >
              {(d*factor).toFixed(unit==="nm"?1:0)}
            </text>
          </g>
        ))}

        <polyline points={raw} className="rawCurve"/>
        <polyline points={corr} className="correctedCurve"/>
        <line
          x1={X(separation)}
          x2={X(separation)}
          y1={Y(0)}
          y2={Y(current.e)}
          className="currentLine"
        />
        <circle cx={X(separation)} cy={Y(current.e)} r="6" className="currentDot"/>

        <text x={(l+w-rr)/2} y={h-7} textAnchor="middle">
          Anchor separation ({unit})
        </text>
        <text x="13" y="145" textAnchor="middle" transform="rotate(-90 13 145)">
          Expected efficiency
        </text>
      </svg>

      <div className="legend">
        <span className="rawKey">Point dyes - E(D)</span>
        <span className="corrKey">Accessible-volume corrected - &lt;E&gt;(D)</span>
      </div>
    </div>
  );
}

function DragGeometry({kind,radius,sigma,r0,separation,efficiency,onLive,onDrop}:{kind:Geometry;radius:number;sigma:number;r0:number;separation:number;efficiency:number;onLive:(d:number)=>void;onDrop:(d:number)=>void}){
  const W=900,H=360,maxD=curveMaximum(r0);
  // The diagonal of the box is exactly the maximum x-axis distance.
  const scale=Math.sqrt(W*W+H*H)/maxD;
  const initialY=H/2;
  const defaultCenters:[[number,number],[number,number]]=[
    [W/2-separation*scale/2,initialY],
    [W/2+separation*scale/2,initialY],
  ];
  const [dragCenters,setDragCenters]=useState<[[number,number],[number,number]]>(defaultCenters);
  const [drag,setDrag]=useState<0|1|null>(null);
  const centers=drag===null?defaultCenters:dragCenters;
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
    next[idx]=[x,y];setDragCenters(next);
    onLive(Math.hypot(next[1][0]-next[0][0],next[1][1]-next[0][1])/scale);
  }
  function up(e:React.PointerEvent<SVGCircleElement>,idx:0|1){
    if(drag!==idx)return;e.currentTarget.releasePointerCapture(e.pointerId);
    const droppedD=liveD;
    setDrag(null);
    onDrop(droppedD);
  }
  return (
    <div className="dragStage" style={{"--eff":efficiency} as React.CSSProperties}>
      <svg
        viewBox={`0 0 ${W} ${H}`}
        role="img"
        aria-label="Two draggable fluorophore accessible regions"
      >
        <defs>
          <filter id="heatSoft">
            <feGaussianBlur stdDeviation="4"/>
          </filter>
        </defs>

        <line
          x1={centers[0][0]}
          y1={centers[0][1]}
          x2={centers[1][0]}
          y2={centers[1][1]}
          className="measureLine"
        />
        <rect
          x={(centers[0][0]+centers[1][0])/2-48}
          y={(centers[0][1]+centers[1][1])/2-12}
          width="96"
          height="24"
          rx="12"
          className="distancePill"
        />
        <text
          x={(centers[0][0]+centers[1][0])/2}
          y={(centers[0][1]+centers[1][1])/2+4}
          textAnchor="middle"
          className="distanceText"
        >
          {liveD.toFixed(2)} nm
        </text>

        {centers.map(([cx,cy],idx)=>(
          <g key={idx} className="dragCloud">
            {kind==="sphere"?(
              <circle
                cx={cx}
                cy={cy}
                r={cloudR}
                className={idx?"acceptorVolume":"donorVolume"}
              />
            ):(
              <>
                <circle
                  cx={cx}
                  cy={cy}
                  r={cloudR}
                  className={idx?"acceptorShell":"donorShell"}
                  style={{strokeWidth:band}}
                />
                <circle
                  cx={cx}
                  cy={cy}
                  r={Math.max(3,cloudR-band/2)}
                  className="shellHole"
                />
              </>
            )}

            <g filter="url(#heatSoft)" className="localFretField">
              {localField(idx)}
            </g>

            {Array(48).fill(0).map((_,i)=>{
              const a=i*2.399+idx*.6;
              const q=kind==="sphere"
                ? cloudR*Math.sqrt((i+1)/49)
                : cloudR+Math.sin(i*3.7)*band*.22;

              return (
                <circle
                  key={i}
                  cx={cx+Math.cos(a)*q*.86}
                  cy={cy+Math.sin(a)*q*.6}
                  r="2.2"
                  className={idx?"acceptorParticle":"donorParticle"}
                />
              );
            })}

            <circle cx={cx} cy={cy} r="9" className={idx?"acceptorAnchor":"donorAnchor"}/>
            <text
              x={cx}
              y={clamp(cy+cloudR+28,20,H-12)}
              textAnchor="middle"
              className="dragLabel"
            >
              {idx?"ACCEPTOR":"DONOR"} - DRAG
            </text>
            <circle
              cx={cx}
              cy={cy}
              r={Math.max(34,cloudR+18)}
              className="hitArea"
              onPointerDown={e=>{
                e.preventDefault();
                e.currentTarget.setPointerCapture(e.pointerId);
                setDragCenters(centers);
                setDrag(idx as 0|1);
              }}
              onPointerMove={e=>move(e,idx as 0|1)}
              onPointerUp={e=>up(e,idx as 0|1)}
              onPointerCancel={e=>up(e,idx as 0|1)}
            />
          </g>
        ))}
      </svg>

      <div className="liveEfficiency">
        <span>Live corrected response</span>
        <b>{(efficiency*100).toFixed(1)}%</b>
      </div>
    </div>
  );
}

function Histogram({
  bins,
  analyticBins,
  maxR,
  unit,
}:{
  bins:number[];
  analyticBins:number[];
  maxR:number;
  unit:Unit;
}){
  const f=unit==="nm"?1:10,w=620,h=205,l=35,r=10,t=12,b=32;
  const max=Math.max(...bins,...analyticBins,1),bw=(w-l-r)/bins.length;
  const y=(v:number)=>t+(h-t-b)*(1-v/max);
  const curve=analyticBins.map((v,i)=>`${l+(i+.5)*bw},${y(v)}`).join(" ");
  return (
    <svg
      className="histogram"
      viewBox={`0 0 ${w} ${h}`}
      role="img"
      aria-label="Quasi-random pair-distance ensemble with deterministic density overlay"
    >
      {bins.map((v,i)=>(
        <rect
          key={i}
          x={l+i*bw+.5}
          y={y(v)}
          width={Math.max(1,bw-1)}
          height={h-b-y(v)}
          className="histBar"
        />
      ))}
      <polyline points={curve} className="analyticHistLine"/>
      <g className="histOverlayKey">
        <line x1={w-173} x2={w-137} y1={25} y2={25}/>
        <text x={w-130} y={28}>deterministic density</text>
      </g>

      <line x1={l} x2={w-r} y1={h-b} y2={h-b} className="axis"/>
      <text x={l} y={h-10}>0</text>
      <text x={w-r} y={h-10} textAnchor="end">
        {(maxR*f).toFixed(1)} {unit}
      </text>
    </svg>
  );
}

function R0(){
  return <var>R<sub>0</sub></var>;
}

function RD(){
  return <var>r<sub>D</sub></var>;
}

function RA(){
  return <var>r<sub>A</sub></var>;
}

function Rho(){
  return <var>&rho;</var>;
}

function Mu(){
  return <var>&mu;</var>;
}

function Sigma(){
  return <var>&sigma;</var>;
}

function Kappa(){
  return <var>&kappa;</var>;
}

function Gamma(){
  return <var>&gamma;</var>;
}

function Theta(){
  return <var>&theta;</var>;
}

function Density({arg}:{arg:React.ReactNode}){
  return (
    <span className="eqGroup">
      <Rho/><span>(</span>{arg}<span>)</span>
    </span>
  );
}

function TextMath({label,children}:{label:string;children:React.ReactNode}){
  return <Equation className="textMath" label={label}>{children}</Equation>;
}

function Power({base,exponent}:{base:React.ReactNode;exponent:React.ReactNode}){
  return <span className="eqPower">{base}<sup>{exponent}</sup></span>;
}

function Fraction({top,bottom,compact=false}:{
  top: React.ReactNode;
  bottom: React.ReactNode;
  compact?: boolean;
}){
  return (
    <span className={`eqFraction ${compact?"compactFraction":""}`}>
      <span className="eqTop">{top}</span>
      <span className="eqBottom">{bottom}</span>
    </span>
  );
}

function BoundedInt({
  lower,
  upper,
  label,
}:{
  lower:React.ReactNode;
  upper:React.ReactNode;
  label:string;
}){
  return (
    <span className="boundedOp" aria-label={label}>
      <span className="boundUpper">{upper}</span>
      <span className="boundOperator">&int;</span>
      <span className="boundLower">{lower}</span>
    </span>
  );
}

function Equation({
  className,
  label,
  children,
}:{
  className:string;
  label:string;
  children:React.ReactNode;
}){
  return (
    <span className={className} role="math" aria-label={label}>
      {children}
    </span>
  );
}

function ForsterEquation({className="inlineMath"}:{className?:string}){
  if(className==="inlineMath"){
    return (
      <Equation
        className={className}
        label="E of r equals one over one plus r over R0 to the sixth"
      >
        <var>E</var><span>(</span><var>r</var><span>)</span>
        <span className="eqOp">=</span>
        <span>1 / [1 + (</span>
        <var>r</var>
        <span>/</span>
        <R0/>
        <span>)</span>
        <sup>6</sup>
        <span>]</span>
      </Equation>
    );
  }

  return (
    <Equation
      className={className}
      label="E of r equals one over one plus r over R0 to the sixth"
    >
      <var>E</var><span>(</span><var>r</var><span>)</span>
      <span className="eqOp">=</span>
      <Fraction
        top="1"
        bottom={
          <>
            <span>1 + </span>
            <span>(</span>
            <Fraction top={<var>r</var>} bottom={<R0/>} compact/>
            <span>)</span>
            <sup>6</sup>
          </>
        }
      />
    </Equation>
  );
}

function RadialDensityEquation({kind,className="displayMath"}:{kind:Geometry;className?:string}){
  return (
    <Equation className={className} label={`${kind} radial probability density`}>
      {kind==="sphere"?(
        <>
          <Density arg={<var>r</var>}/>
          <span className="eqOp">=</span>
          <Fraction
            top={<><span>3</span><Power base={<var>r</var>} exponent="2"/></>}
            bottom={<Power base={<var>R</var>} exponent="3"/>}
          />
          <span className="eqText">, 0 &le; <var>r</var> &le; <var>R</var></span>
        </>
      ):(
        <>
          <Density arg={<var>r</var>}/>
          <span className="eqOp">=</span>
          <Fraction
            top={
              <>
                <Power base={<var>r</var>} exponent="2"/>
                <span className="eqFunc">exp</span>
                <span>(&minus;</span>
                <Fraction
                  top={
                    <Power
                      base={<span className="eqGroup">(<var>r</var> &minus; <Mu/>)</span>}
                      exponent="2"
                    />
                  }
                  bottom={<span>2<Power base={<Sigma/>} exponent="2"/></span>}
                  compact
                />
                <span>)</span>
              </>
            }
            bottom={<var>Z</var>}
          />
          <span className="eqText">, <var>r</var> &ge; 0</span>
        </>
      )}
    </Equation>
  );
}

function DisplacementEquation(){
  return (
    <Equation
      className="displayMath"
      label="q squared equals rD squared plus rA squared minus two rD rA c"
    >
      <Power base={<var>q</var>} exponent="2"/>
      <span className="eqOp">=</span>
      <Power base={<RD/>} exponent="2"/>
      <span className="eqOp">+</span>
      <Power base={<RA/>} exponent="2"/>
      <span className="eqOp">&minus;</span>
      <span>2</span><RD/><RA/><var>c</var>
    </Equation>
  );
}

function InstantDistanceEquation(){
  return (
    <Equation
      className="displayMath"
      label="rho squared equals D squared plus q squared plus two D q t"
    >
      <Power base={<Rho/>} exponent="2"/>
      <span className="eqOp">=</span>
      <Power base={<var>D</var>} exponent="2"/>
      <span className="eqOp">+</span>
      <Power base={<var>q</var>} exponent="2"/>
      <span className="eqOp">+</span>
      <span>2</span><var>D</var><var>q</var><var>t</var>
    </Equation>
  );
}

function AverageEquation(){
  return (
    <Equation
      className="displayMath wideMath"
      label="Expected E as nested integrals over rD, rA, c, and t"
    >
      <span>&lt;</span><var>E</var><span>&gt;</span><span>(</span><var>D</var><span>)</span>
      <span className="eqOp">=</span>
      <BoundedInt lower="0" upper={<>&infin;</>} label="integral from 0 to infinity"/>
      <Density arg={<RD/>}/>
      <span>d</span><RD/>
      <BoundedInt lower="0" upper={<>&infin;</>} label="integral from 0 to infinity"/>
      <Density arg={<RA/>}/>
      <span>d</span><RA/>
      <Fraction top="1" bottom="2" compact/>
      <BoundedInt lower={<>&minus;1</>} upper="1" label="integral from minus 1 to 1"/>
      <span>d</span><var>c</var>
      <Fraction top="1" bottom="2" compact/>
      <BoundedInt lower={<>&minus;1</>} upper="1" label="integral from minus 1 to 1"/>
      <var>E</var><span>(</span><Rho/><span>)</span><span>d</span><var>t</var>
    </Equation>
  );
}

function PrimitiveEquation(){
  return (
    <Equation className="displayMath" label="F of x antiderivative">
      <var>F</var><span>(</span><var>x</var><span>)</span>
      <span className="eqOp">=</span>
      <Fraction
        top={<><span className="eqFunc">ln</span><span>(</span><var>x</var><span> + 1)</span></>}
        bottom="3"
      />
      <span className="eqOp">&minus;</span>
      <Fraction
        top={
          <>
            <span className="eqFunc">ln</span>
            <span>(</span>
            <Power base={<var>x</var>} exponent="2"/>
            <span> &minus; </span><var>x</var><span> + 1)</span>
          </>
        }
        bottom="6"
      />
      <span className="eqOp">+</span>
      <Fraction
        top={
          <>
            <span className="eqFunc">tan</span><sup>-1</sup>
            <span>(</span>
            <Fraction
              top={<><span>2</span><var>x</var><span> &minus; 1</span></>}
              bottom={<><span>&radic;</span><span>3</span></>}
              compact
            />
            <span>)</span>
          </>
        }
        bottom={<><span>&radic;</span><span>3</span></>}
      />
    </Equation>
  );
}

function AngularAverageEquation(){
  return (
    <Equation className="displayMath wideMath" label="angular average equation">
      <Fraction top="1" bottom="2" compact/>
      <BoundedInt lower={<>&minus;1</>} upper="1" label="integral from minus 1 to 1"/>
      <var>E</var><span>(</span><Rho/><span>)</span><span>d</span><var>t</var>
      <span className="eqOp">=</span>
      <Fraction
        top={<Power base={<R0/>} exponent="2"/>}
        bottom={<><span>4</span><var>D</var><var>q</var></>}
      />
      <span>[</span>
      <var>F</var>
      <span>(</span>
      <Fraction
        top={<Power base={<span className="eqGroup">(<var>D</var> + <var>q</var>)</span>} exponent="2"/>}
        bottom={<Power base={<R0/>} exponent="2"/>}
        compact
      />
      <span>)</span>
      <span className="eqOp">&minus;</span>
      <var>F</var>
      <span>(</span>
      <Fraction
        top={<Power base={<span className="eqGroup">(<var>D</var> &minus; <var>q</var>)</span>} exponent="2"/>}
        bottom={<Power base={<R0/>} exponent="2"/>}
        compact
      />
      <span>)]</span>
    </Equation>
  );
}

function VariableDiagram(){
  return (
    <figure className="variableDiagram">
      <svg
        viewBox="0 0 760 292"
        role="img"
        aria-labelledby="variableDiagramTitle variableDiagramDesc"
      >
        <title id="variableDiagramTitle">Variables in the FRET distance model</title>
        <desc id="variableDiagramDesc">
          Diagram of two anchor points, donor and acceptor dye positions, linker
          offsets, anchor separation, dye-dye distance, and angular variables.
        </desc>

        <rect x="0" y="0" width="760" height="292" className="diagramBackground"/>
        <rect x="536" y="18" width="198" height="256" className="diagramInset"/>

        <text x="26" y="33" className="diagramHeading">Position geometry</text>
        <text x="556" y="43" className="diagramHeading">Angle definitions</text>

        <circle cx="136" cy="166" r="78" className="diagramDonorCloud"/>
        <circle cx="432" cy="166" r="78" className="diagramAcceptorCloud"/>

        <line x1="136" y1="166" x2="432" y2="166" className="diagramAnchorLine"/>
        <text x="279" y="154" className="diagramLabel">D</text>

        <line x1="136" y1="166" x2="196" y2="104" className="diagramVector"/>
        <text x="151" y="125" className="diagramLabel">
          r<tspan baselineShift="sub" fontSize="9">D</tspan>
        </text>

        <line x1="432" y1="166" x2="384" y2="224" className="diagramVector diagramVectorAccent"/>
        <text x="409" y="205" className="diagramLabel">
          r<tspan baselineShift="sub" fontSize="9">A</tspan>
        </text>

        <line x1="196" y1="104" x2="384" y2="224" className="diagramRhoLine"/>
        <text x="288" y="150" className="diagramRhoLabel">&rho;</text>

        <line x1="196" y1="104" x2="492" y2="104" className="diagramConstructionLine"/>
        <line x1="492" y1="104" x2="384" y2="224" className="diagramQLine"/>
        <text x="443" y="160" className="diagramLabel">q</text>
        <text x="334" y="94" className="diagramSmallLabel">translated D</text>

        <circle cx="136" cy="166" r="6" className="diagramAnchorPoint"/>
        <circle cx="432" cy="166" r="6" className="diagramAnchorPoint"/>
        <circle cx="196" cy="104" r="7" className="diagramDonorPoint"/>
        <circle cx="384" cy="224" r="7" className="diagramAcceptorPoint"/>
        <circle cx="492" cy="104" r="4" className="diagramConstructPoint"/>

        <text x="101" y="263" className="diagramSmallLabel">donor anchor</text>
        <text x="395" y="263" className="diagramSmallLabel">acceptor anchor</text>
        <text x="184" y="84" className="diagramSmallLabel">donor dye</text>
        <text x="359" y="248" className="diagramSmallLabel">acceptor dye</text>

        <g className="diagramMini">
          <line x1="588" y1="96" x2="686" y2="96" className="diagramAnchorLine"/>
          <line x1="588" y1="96" x2="654" y2="138" className="diagramQLine"/>
          <path d="M619 96 A31 31 0 0 1 614 115" className="diagramAngleArc"/>
          <text x="630" y="113" className="diagramLabel">&theta;</text>
          <text x="682" y="88" className="diagramLabel">D</text>
          <text x="657" y="143" className="diagramLabel">q</text>
          <text x="566" y="165" className="diagramSmallLabel">t = cos(&theta;)</text>
        </g>

        <g className="diagramMini">
          <circle cx="596" cy="220" r="3" className="diagramConstructPoint"/>
          <line x1="596" y1="220" x2="644" y2="169" className="diagramVector"/>
          <line x1="596" y1="220" x2="682" y2="229" className="diagramVector diagramVectorAccent"/>
          <line x1="644" y1="169" x2="682" y2="229" className="diagramQLine"/>
          <path d="M616 199 A29 29 0 0 1 625 223" className="diagramAngleArc"/>
          <text x="629" y="207" className="diagramLabel">&gamma;</text>
          <text x="618" y="178" className="diagramLabel">
            r<tspan baselineShift="sub" fontSize="9">D</tspan>
          </text>
          <text x="663" y="219" className="diagramLabel">
            r<tspan baselineShift="sub" fontSize="9">A</tspan>
          </text>
          <text x="674" y="197" className="diagramLabel">q</text>
          <text x="566" y="262" className="diagramSmallLabel">c = cos(&gamma;)</text>
        </g>
      </svg>
    </figure>
  );
}

export default function Home(){
  const [kind,setKind]=useState<Geometry>("shell"),[unit,setUnit]=useState<Unit>("nm");
  const [r0,setR0]=useState(5.1),[sphereRadius,setSphereRadius]=useState(2),[shellMean,setShellMean]=useState(2),[sigma,setSigma]=useState(.45);
  const [sphereMode,setSphereMode]=useState<"radius"|"volume">("radius"),[volume,setVolume]=useState(33.51);
  const [separation,setSeparation]=useState(6.5),[ensemble,setEnsemble]=useState<Ensemble|null>(null),[running,setRunning]=useState(false);
  const [copied,setCopied]=useState(false);
  const boundedSeparation=Math.min(separation,3*r0);
  const effectiveRadius=kind==="shell"?shellMean:(sphereMode==="volume"?Math.cbrt(3*volume/(4*Math.PI)):sphereRadius);
  const maxDistance=curveMaximum(r0);
  const liveCurve=useMemo(()=>correctedCurve(kind,effectiveRadius,sigma,r0,maxDistance),[kind,effectiveRadius,sigma,r0,maxDistance]);
  const liveEfficiency=liveCurve.reduce((best,x)=>Math.abs(x.d-boundedSeparation)<Math.abs(best.d-boundedSeparation)?x:best,liveCurve[0]).e;
  const f=unit==="nm"?1:10;
  const radialFormula=kind==="sphere"
    ? `rho(r) = 3r^2 / ${effectiveRadius.toFixed(3)}^3, 0 <= r <= ${effectiveRadius.toFixed(3)}`
    : `rho(r) = r^2 * exp(-(r - ${effectiveRadius.toFixed(3)})^2 / (2 * ${sigma.toFixed(3)}^2)) / Z, r >= 0`;
  const copyFormula=`E(r) = 1/(1+(r/${r0.toFixed(3)})^6)
${radialFormula}
q^2 = rD^2 + rA^2 - 2*rD*rA*c
rho^2 = ${boundedSeparation.toFixed(3)}^2 + q^2 + 2*${boundedSeparation.toFixed(3)}*q*t
<E> = integral_0^inf integral_0^inf rho(rD)*rho(rA) integral_-1^1 integral_-1^1 E(rho) dt/2 dc/2 drA drD
F(x) = ln(x+1)/3 - ln(x^2-x+1)/6 + atan((2x-1)/sqrt(3))/sqrt(3)
angular_average(D,q) = ${r0.toFixed(3)}^2/(4*D*q) * [F((D+q)^2/${r0.toFixed(3)}^2)-F((D-q)^2/${r0.toFixed(3)}^2)]
${ensemble?`Current result: <E> = ${ensemble.quadrature.toFixed(8)} (quadrature), ${ensemble.qmc.toFixed(8)} (QMC)`:``}`;
  function invalidate(){setEnsemble(null)}
  function run(d=boundedSeparation){
    setRunning(true);
    requestAnimationFrame(()=>requestAnimationFrame(()=>{
      const q=qmcEnsemble(kind,effectiveRadius,sigma,d,r0);
      const ref=quadratureEfficiency(kind,effectiveRadius,sigma,d,r0);
      const binCount=48,sampleCount=q.distances.length;
      const maxR=Math.max(...q.distances)*1.025,bins=Array(binCount).fill(0);
      q.distances.forEach(x=>bins[Math.min(binCount-1,Math.floor(x/maxR*binCount))]++);
      const analyticBins=pairDistanceBins(
        kind,
        effectiveRadius,
        sigma,
        d,
        maxR,
        binCount,
        sampleCount,
      );
      setEnsemble({
        qmc:q.efficiency,
        quadrature:ref,
        mean:q.mean,
        sd:q.sd,
        bins,
        analyticBins,
        maxR,
        difference:Math.abs(q.efficiency-ref),
      });
      setRunning(false);
    }));
  }
  const slider=(
    label:React.ReactNode,
    value:number,
    setter:(x:number)=>void,
    min:number,
    max:number,
    step:number,
  )=>(
    <label className="control">
      <span>
        <b>{label}</b>
        <output>{(value*f).toFixed(2)} {unit}</output>
      </span>
      <input
        type="range"
        min={min}
        max={max}
        step={step}
        value={value}
        onChange={e=>{
          setter(Number(e.target.value));
          invalidate();
        }}
      />
    </label>
  );

  return <main>
    <header>
      <div>
        <p className="eyebrow">AN INTERACTIVE FRET CALCULATOR</p>
        <h1>
          Corrected FRET efficiency calculations
          <br/>
          for dyes with flexible linkers
        </h1>
      </div>

      <div className="headerAside">
        <span className="asideLabel">Objective</span>
        <p>
          Estimate FRET efficiency from the distance between donor and acceptor
          anchors, while accounting for dyes that move on flexible linkers.
        </p>
        <div className="unitToggle" aria-label="Length unit">
          <button className={unit==="nm"?"active":""} onClick={()=>setUnit("nm")}>
            nm
          </button>
          <button className={unit==="A"?"active":""} onClick={()=>setUnit("A")}>
            A
          </button>
        </div>
      </div>
    </header>

    <section className="introParagraph" aria-label="Why flexible linkers matter">
      <p>
        For two fixed dyes, one donor-acceptor distance <var>r</var> determines
        transfer efficiency through <ForsterEquation/>. Flexible
        linkers change the problem. Even when the attachment points stay fixed,
        each dye explores a three-dimensional region, producing many possible
        dye-dye distances. Because the FRET response is nonlinear, evaluating
        the equation at only the average distance is not enough. Here we
        average <var>E</var>(<var>r</var>) over every allowed position. We
        assume that the dye may explore the entire volume of the selected sphere
        or may follow a Gaussian-shell model. In the following plot the green curve
        shows that corrected response, while the dotted curve shows the naive evaluation at the anchor separation.
      </p>
    </section>

    <section className="topGrid">
      <aside className="panel modelPanel">
        <div className="panelTitle">
          <h2>Distribution parameters</h2>
        </div>

        <div className="segmented">
          <button
            className={kind==="sphere"?"active":""}
            onClick={()=>{
              setKind("sphere");
              invalidate();
            }}
          >
            Solid sphere
          </button>
          <button
            className={kind==="shell"?"active":""}
            onClick={()=>{
              setKind("shell");
              invalidate();
            }}
          >
            Gaussian shell
          </button>
        </div>

        {slider(<>Forster radius <R0/></>,r0,setR0,2,9,.05)}

        {kind==="sphere"?(
          <>
            <div className="miniToggle">
              <button
                className={sphereMode==="radius"?"active":""}
                onClick={()=>{
                  setSphereMode("radius");
                  invalidate();
                }}
              >
                Radius
              </button>
              <button
                className={sphereMode==="volume"?"active":""}
                onClick={()=>{
                  setVolume(4*Math.PI*sphereRadius**3/3);
                  setSphereMode("volume");
                  invalidate();
                }}
              >
                Volume
              </button>
            </div>

            {sphereMode==="radius"?(
              slider("Sphere radius",sphereRadius,setSphereRadius,.1,5,.05)
            ):(
              <label className="control">
                <span>
                  <b>Sphere volume</b>
                  <output>{volume.toFixed(1)} nm^3</output>
                </span>
                <input
                  type="range"
                  min=".1"
                  max="523.6"
                  step=".1"
                  value={volume}
                  onChange={e=>{
                    setVolume(Number(e.target.value));
                    invalidate();
                  }}
                />
              </label>
            )}
          </>
        ):(
          <>
            {slider(<>Shell radius <Mu/></>,shellMean,setShellMean,.1,5,.05)}
            {slider(<>Shell width <Sigma/></>,sigma,setSigma,.05,2,.025)}
          </>
        )}

        <div className="equationNote">
          <b>{kind==="sphere"?"Uniform volume":"Gaussian shell density"}</b>
          <RadialDensityEquation kind={kind} className="compactMath"/>
        </div>
      </aside>

      <section className="panel responsePanel">
        <div className="panelTitle">
          <h2>Predicted transfer response</h2>
          <small>fixed point vs accessible-volume average</small>
        </div>
        <ResponseChart
          kind={kind}
          radius={effectiveRadius}
          sigma={sigma}
          r0={r0}
          separation={boundedSeparation}
          unit={unit}
        />
      </section>
    </section>

    <section className="panel experimentPanel">
      <div className="panelTitle">
        <h2>Spatial model</h2>
        <small>drag either attachment point - release to sample</small>
      </div>
      <DragGeometry
        kind={kind}
        radius={effectiveRadius}
        sigma={sigma}
        r0={r0}
        separation={boundedSeparation}
        efficiency={liveEfficiency}
        onLive={d=>{
          setSeparation(d);
          setEnsemble(null);
        }}
        onDrop={d=>{
          setSeparation(d);
          run(d);
        }}
      />
      <div className="experimentBar">
        <div>
          <span>Anchor separation</span>
          <b>{(boundedSeparation*f).toFixed(2)} {unit}</b>
        </div>
        <p>
          The brightness field shows local transfer propensity. Each displayed
          point follows E(r) relative to the opposite anchor. Release either dye
          to sample 6,500 independent position pairs.
        </p>
        <button className="runButton" onClick={()=>run()} disabled={running}>
          {running?"Calculating...":"Calculate ensemble"}
        </button>
      </div>
    </section>

    <section className={`results ${ensemble?"shown":""}`}>
      <article className="panel resultCard">
        <div className="panelTitle">
          <h2>Integrated response</h2>
        </div>

        {ensemble?(
          <>
            <div className="bigResult">
              <span>Quasi-random &lt;E&gt;</span>
              <strong>{(ensemble.qmc*100).toFixed(2)}<i>%</i></strong>
            </div>
            <div className="threeStats">
              <div>
                <span>Mean distance</span>
                <b>{(ensemble.mean*f).toFixed(2)} {unit}</b>
              </div>
              <div>
                <span>Spread</span>
                <b>{(ensemble.sd*f).toFixed(2)} {unit}</b>
              </div>
              <div>
                <span>E(mean r)</span>
                <b>{(fret(ensemble.mean,r0)*100).toFixed(2)}%</b>
              </div>
            </div>
          </>
        ):(
          <Empty text="Release a dye to calculate the ensemble."/>
        )}
      </article>

      <article className="panel ensembleCard">
        <div className="panelTitle">
          <h2>Pair-distance ensemble</h2>
          <small>Samples + deterministic density</small>
        </div>
        {ensemble?(
          <Histogram
            bins={ensemble.bins}
            analyticBins={ensemble.analyticBins}
            maxR={ensemble.maxR}
            unit={unit}
          />
        ):(
          <Empty text="The sampled pair distances will appear here."/>
        )}
      </article>

      <article className="panel validationCard">
        <div className="panelTitle">
          <h2>Integration test</h2>
        </div>

        {ensemble?(
          <>
            <div className={`testBadge ${ensemble.difference<.005?"pass":"warn"}`}>
              {ensemble.difference<.005?"PASS":"CHECK"}
            </div>
            <div className="validationRows">
              <p>
                <span>Semi-analytical quadrature</span>
                <b>{(ensemble.quadrature*100).toFixed(3)}%</b>
              </p>
              <p>
                <span>Quasi-random estimate</span>
                <b>{(ensemble.qmc*100).toFixed(3)}%</b>
              </p>
              <p>
                <span>Absolute difference</span>
                <b>{(ensemble.difference*100).toFixed(3)} pp</b>
              </p>
            </div>
            <small>
              Pass criterion: |QMC - quadrature| &lt; 0.50 percentage points.
            </small>
          </>
        ):(
          <Empty text="The independent quadrature check runs with the ensemble."/>
        )}
      </article>
    </section>
    <section className="formulaGrid">
      <details className="panel formulaCard collapsiblePanel">
        <summary className="panelTitle">
          <h2>Mathematical model</h2>
          <small>
            <span className="closedText">Show</span>
            <span className="openText">Hide</span>
          </small>
        </summary>

        <div className="formulaBody">
          <div className="formulaActions">
            <button
              className="copyButton"
              onClick={async()=>{
                await navigator.clipboard.writeText(copyFormula);
                setCopied(true);
                setTimeout(()=>setCopied(false),1400);
              }}
            >
              {copied?"Copied":"Copy equations"}
            </button>
          </div>

          <div className="mathLead">
            <h3>Quantity being predicted</h3>
            <p>
              The observable is the expectation of the instantaneous Forster
              efficiency over all allowed donor and acceptor positions, rather
              than the efficiency evaluated at a mean distance.
            </p>
            <div className="formulaLine">
              <ForsterEquation className="displayMath"/>
            </div>
          </div>

          <VariableDiagram/>

          <div className="mathSteps">
            <section>
              <b>1</b>
              <div>
                <h3>Radial probability</h3>
                <p>
                  {kind==="sphere"?(
                    <>
                      For a point uniformly distributed per unit volume inside
                      a sphere of radius <var>R</var>, the normalized radial
                      density{" "}<Density arg={<var>r</var>}/>{" "}already includes
                      the spherical Jacobian:
                    </>
                  ):(
                    <>
                      For a Gaussian shell, the radial density
                      {" "}<Density arg={<var>r</var>}/>{" "}is a Gaussian centered at
                      {" "}<Mu/> with width <Sigma/>, multiplied by the spherical
                      Jacobian and normalized by <var>Z</var>:
                    </>
                  )}
                </p>
                <div className="formulaLine">
                  <RadialDensityEquation kind={kind}/>
                </div>
              </div>
            </section>

            <section>
              <b>2</b>
              <div>
                <h3>Relative displacement of the dyes</h3>
                <p>
                  Let <RD/> and <RA/> be distances from the attachment points.
                  With{" "}
                  <TextMath label="c equals cosine gamma">
                    <var>c</var><span className="eqOp">=</span>
                    <span className="eqFunc">cos</span>
                    <span>(</span><Gamma/><span>)</span>
                  </TextMath>
                  <span>, where </span><Gamma/> is the angle between their displacement
                  vectors, the magnitude <var>q</var> of their difference vector
                  is:
                </p>
                <div className="formulaLine">
                  <DisplacementEquation/>
                </div>
              </div>
            </section>

            <section>
              <b>3</b>
              <div>
                <h3>Instantaneous donor-acceptor distance</h3>
                <p>
                  Let <var>D</var> be the anchor-anchor distance and{" "}
                  <TextMath label="t equals cosine theta">
                    <var>t</var><span className="eqOp">=</span>
                    <span className="eqFunc">cos</span>
                    <span>(</span><Theta/><span>)</span>
                  </TextMath>
                  <span>, where </span><Theta/> is the angle between the anchor vector and
                  the dye difference vector. The instantaneous donor-acceptor
                  distance is <Rho/>:
                </p>
                <div className="formulaLine">
                  <InstantDistanceEquation/>
                </div>
              </div>
            </section>
          </div>

          <div className="masterBlock">
            <h3>Accessible-volume-corrected efficiency</h3>
            <div className="equationBlock masterFormula">
              <AverageEquation/>
            </div>
            <p>
              The factors 1/2 arise because c and t are uniformly distributed
              on{" "}
              <TextMath label="closed interval from minus one to one">
                <span>[&minus;1, 1]</span>
              </TextMath>
              {" "}for independent isotropic three-dimensional orientations. For
              the solid sphere, the radial integrals terminate at <var>R</var>{" "}
              rather than infinity.
            </p>
          </div>

          <div className="analyticReduction">
            <h3>Semi-analytical reduction used by this site</h3>
            <p>
              For fixed <var>D</var> and <var>q</var>, define{" "}
              <TextMath label="x equals rho squared over R0 squared">
                <var>x</var><span className="eqOp">=</span>
                <Fraction
                  top={<Power base={<Rho/>} exponent="2"/>}
                  bottom={<Power base={<R0/>} exponent="2"/>}
                  compact
                />
              </TextMath>
              <span>. Since </span>
              <TextMath label="E of rho equals one over one plus x cubed">
                <var>E</var><span>(</span><Rho/><span>)</span>
                <span className="eqOp">=</span>
                <Fraction
                  top="1"
                  bottom={<><span>1 + </span><Power base={<var>x</var>} exponent="3"/></>}
                  compact
                />
              </TextMath>
              <span>, the </span><var>t</var> integral has an exact antiderivative:
            </p>
            <div className="equationBlock">
              <PrimitiveEquation/>
            </div>
            <div className="equationBlock">
              <AngularAverageEquation/>
            </div>
            <p>
              This is why the solution is semi-analytical rather than fully
              analytical: the <var>t</var> integral is closed form, while
              {" "}<RD/>, <RA/>, and {" "}<var>c</var> are still evaluated by
              deterministic quadrature. A fully analytical solution would carry
              those remaining integrals to closed form for each radial density.
            </p>
          </div>

          <div className="assumptions">
            <h3>Model assumptions</h3>
            <ul>
              <li>Donor and acceptor positions are independent.</li>
              <li>Each distribution is isotropic around its attachment point.</li>
              <li>The same radial model is used for both dyes.</li>
              <li><R0/> contains the assumed orientational factor.</li>
              <li><Power base={<Kappa/>} exponent="2"/> is not integrated separately.</li>
              <li>Excluded volume and dye-surface interactions are not included.</li>
            </ul>
          </div>
        </div>

        <div className="parameterStrip">
          <span><R0/> = {r0.toFixed(2)} nm</span>
          <span>D = {boundedSeparation.toFixed(2)} nm</span>
          <span>
            {kind==="sphere"?(
              <>R = {effectiveRadius.toFixed(2)} nm</>
            ):(
              <>
                &mu; = {effectiveRadius.toFixed(2)} nm - &sigma; = {sigma.toFixed(2)} nm
              </>
            )}
          </span>
          <b>
            {ensemble
              ? `<E> = ${(ensemble.quadrature*100).toFixed(3)}%`
              : "Run the ensemble for a result"}
          </b>
        </div>
      </details>

      <details className="panel referenceCard collapsiblePanel">
        <summary className="panelTitle">
          <h2>Related approaches</h2>
          <small>
            <span className="closedText">Show</span>
            <span className="openText">Hide</span>
          </small>
        </summary>
        <div className="referenceList">
          <a
            href="https://pubs.acs.org/doi/10.1021/ja105725e"
            target="_blank"
            rel="noreferrer"
          >
            <b>Sindbert et al., 2011</b>
            <span>Accessible-volume dye/linker geometry for quantitative FRET.</span>
          </a>
          <a
            href="https://pubs.rsc.org/en/content/articlelanding/2014/cp/c4cp01222d"
            target="_blank"
            rel="noreferrer"
          >
            <b>Walczewska-Szewc &amp; Corry, 2014</b>
            <span>Dye diffusion and orientation with three computational models.</span>
          </a>
          <a
            href="https://academic.oup.com/bioinformatics/article/37/21/3953/6363783"
            target="_blank"
            rel="noreferrer"
          >
            <b>Steffen et al., 2021 - FRETraj</b>
            <span>Accessible-contact volumes and FRET-distribution prediction.</span>
          </a>
          <div className="futureNote">
            <b>Possible next correction: excluded volume</b>
            <p>
              AV/ACV methods exclude dye positions that clash with the labeled
              biomolecule and may reweight a surface-contact layer. That needs
              the macromolecular surface and attachment geometry, so it is
              intentionally not folded into this simple isotropic correction.
            </p>
          </div>
        </div>
      </details>
    </section>
    <footer>
      <span>FRET GEOMETRY EXPLORER</span>
      <p>
        Two independent isotropic dye distributions -{" "}
        <Power base={<Kappa/>} exponent="2"/> represented through <R0/>
      </p>
    </footer>
  </main>
}

function Empty({text}:{text:string}){
  return (
    <div className="empty">
      <div className="emptyOrb"/>
      <p>{text}</p>
    </div>
  );
}
