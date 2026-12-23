#!/usr/bin/env python3
"""Build the lightweight offline PC1-PC20 parallel-coordinate viewer for the v4 wheat PCA."""

from __future__ import annotations

import argparse
import importlib.util
import json
import os
from pathlib import Path

for _key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_key] = "1"

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
RUN_BASE = Path("/data/home/tusr1/01projects/vmap4/22popstruct.genome")
DEFAULT_PCA_DIR = RUN_BASE / "22run_v4_pca/info"
DEFAULT_META = RUN_BASE / "16run_v3_meta_refresh/info/v3.4dtv.sample.popstruct.meta.tsv"
DEFAULT_OUTPUT = RUN_BASE / "39run_global_history/parallel_lite.html"
EXPECTED = {"A": 5470, "B": 5470, "D": 5270}
PCS = [f"PC{i}" for i in range(1, 21)]

TEMPLATE = r"""<!doctype html>
<html lang="en">
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Wheat PCA · PC1–PC20</title>
<style>
*{box-sizing:border-box}
body{margin:0;background:#fff;color:#202326;font:14px/1.4 Arial,"Microsoft YaHei",sans-serif;font-variant-numeric:tabular-nums}
main{max-width:1720px;margin:0 auto;padding:18px 22px 28px}
header{display:flex;flex-wrap:wrap;align-items:center;justify-content:space-between;gap:12px;margin-bottom:14px}
h1{font-size:20px;margin:0}
.controls{display:flex;flex-wrap:wrap;align-items:center;gap:10px}
nav{display:flex;gap:4px}
button,select,input{font:inherit;color:inherit}
button{background:#fff;border:1px solid #c9ced2;border-radius:3px;padding:5px 10px;cursor:pointer}
button:hover:not(:disabled){background:#f2f6f8}
button[aria-pressed=true]{background:#e8f0f5;border-color:#557b91;font-weight:700}
button:disabled{opacity:.4;cursor:default}
select,input{border:1px solid #c9ced2;border-radius:3px;padding:5px 7px;background:#fff}
select{color:#3b454b}
.control{display:inline-flex;align-items:center;gap:6px;color:#59636a}
.layout{display:grid;grid-template-columns:minmax(0,1fr) 340px;gap:20px;align-items:start}
.chartPanel{min-width:0}
#chartWrap{position:relative;height:clamp(420px,64vh,680px);background:#f1f3f4;border:1px solid #d8dde0;border-radius:4px;overflow:hidden}
#chart,#chartHighlight{position:absolute;inset:0;display:block;width:100%;height:100%}
#chartHighlight{pointer-events:none}
aside{display:flex;flex-direction:column;gap:14px;min-width:0}
aside section{border:1px solid #dfe3e6;border-radius:4px;padding:12px}
h2{font-size:14px;margin:0 0 8px}
#sampleInput{width:100%}
#trackInfo{min-height:18px;margin-top:6px;color:#4f5a61;font-size:12px;overflow-wrap:anywhere}
#trackValues{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:3px 10px;margin-top:6px;font-size:11px}
#trackValues span{display:flex;justify-content:space-between;gap:5px;border-bottom:1px dotted #e4e8eb;padding-bottom:1px}
#trackValues em{font-style:normal;color:#6b747a}
#classList{max-height:min(60vh,620px);overflow:auto;padding-right:2px}
.classItem{display:flex;align-items:center;gap:7px;width:100%;border:0;border-bottom:1px solid #eef1f3;border-radius:0;padding:5px 3px;text-align:left;background:#fff}
.classItem:hover:not(:disabled){background:#f5f8fa}
.classItem[aria-pressed=true]{background:#e8f0f5}
.classItem i{width:10px;height:10px;border-radius:2px;flex:none}
.classItem span{flex:1;min-width:0;overflow-wrap:anywhere;font-size:12px}
.classItem b{font-weight:500;color:#6b747a}
#filterCount{font-weight:400;color:#6b747a;font-size:12px}
@media(max-width:860px){.layout{grid-template-columns:1fr}#chartWrap{height:min(70vh,560px)}#classList{max-height:none}}
</style>
<main>
<header>
 <h1>Wheat PCA · PC1–PC20 parallel coordinates</h1>
 <div class="controls">
  <nav id="sgTabs" aria-label="Subgenome"><button data-sg="A">A</button><button data-sg="B">B</button><button data-sg="D">D</button></nav>
  <label class="control">y-axis <select id="yMode" aria-label="y-axis scale"><option value="common">Shared raw y-axis</option><option value="independent">Per-PC min–max (all samples)</option></select></label>
  <button id="clearFilter">Clear filter</button>
 </div>
</header>
<div class="layout">
 <section class="chartPanel"><div id="chartWrap"><canvas id="chart" aria-label="Parallel coordinates of raw PC1 to PC20 scores for each sample"></canvas><canvas id="chartHighlight" aria-hidden="true"></canvas></div></section>
 <aside>
  <section>
   <h2>Sample lookup</h2>
   <input id="sampleInput" type="search" list="sampleOptions" placeholder="Enter sample ID" aria-label="Sample ID">
   <datalist id="sampleOptions"></datalist>
   <div id="trackInfo" role="status"></div>
   <div id="trackValues"></div>
  </section>
  <section>
   <h2>Evolution class <span id="filterCount"></span></h2>
   <div id="classList"></div>
  </section>
 </aside>
</div>
</main>
<script id="payload" type="application/json">WHEAT_DATA</script>
<script>
"use strict";
const $=id=>document.getElementById(id),data=JSON.parse($("payload").textContent);
const esc=s=>String(s??"").replaceAll("&","&amp;").replaceAll("<","&lt;").replaceAll(">","&gt;").replaceAll('"',"&quot;");
const nPc=data.pcs.length;
let sg="A",yMode="common",activeClasses=new Set(),trackedId=null;
const MAX_PIXELS=4000000;
let baseKey="",overlayKey="",raf=0,pendingBase=false,pendingOverlay=false,optionsHtml="";
function initData(){
 for(const d of Object.values(data.subgenomes)){
  d.byId=new Map();d.counts=new Array(data.classes.length).fill(0);d.groups=data.classes.map(()=>[]);
  d.ids.forEach((id,i)=>{d.byId.set(id,i);const ci=d.classIndex[i];d.counts[ci]++;d.groups[ci].push(i);});
 }
}
function dprFor(w,h){
 const requested=Math.min(3,window.devicePixelRatio||1);
 return Math.min(requested,Math.sqrt(MAX_PIXELS/Math.max(1,w*h)));
}
function geometry(){
 const w=$("chart").clientWidth,h=$("chart").clientHeight,dpr=dprFor(w,h);
 const left=72,right=24,top=32,bottom=50,plotW=Math.max(1,w-left-right),plotH=Math.max(1,h-top-bottom);
 const xs=Array.from({length:nPc},(_,i)=>left+i*plotW/(nPc-1));
 const d=data.subgenomes[sg];
 const domains=yMode==="common"?Array.from({length:nPc},()=>d.common):d.perPc;
 const bounds=domains.map(pair=>{
  const lo=pair[0],hi=pair[1];
  if(hi>lo)return [lo,hi];
  const mid=(lo+hi)/2,pad=Math.abs(mid)>1e-12?Math.abs(mid)*.05:1;
  return [mid-pad,mid+pad];
 });
 const yFor=(i,v)=>{const [lo,hi]=bounds[i];return top+(1-(v-lo)/(hi-lo))*plotH};
 return {w,h,dpr,left,right,top,bottom,plotW,plotH,xs,bounds,yFor,d};
}
function canvasContext(id,w,h,dpr){
 const canvas=$(id),pw=Math.max(1,Math.round(w*dpr)),ph=Math.max(1,Math.round(h*dpr));
 if(canvas.width!==pw||canvas.height!==ph){canvas.width=pw;canvas.height=ph;}
 const c=canvas.getContext("2d");c.setTransform(dpr,0,0,dpr,0,0);return {c,canvas};
}
function fmtAxis(v){
 if(v===0)return "0";
 const a=Math.abs(v);
 return a>=1e-3&&a<1e4?v.toFixed(3):v.toExponential(1);
}
function classOrder(d){
 return data.classes.map((_,i)=>i).filter(i=>d.counts[i]>0).sort((a,b)=>d.counts[b]-d.counts[a]||a-b);
}
function strokeClass(c,ci,d,xs,yFor,alpha,width){
 const indices=d.groups[ci];if(!indices.length)return;
 c.beginPath();
 for(const si of indices){
  const vals=d.values[si];
  for(let p=0;p<nPc;p++){
   const x=xs[p],y=yFor(p,vals[p]);
   if(p===0)c.moveTo(x,y);else c.lineTo(x,y);
  }
 }
 c.globalAlpha=alpha;c.lineWidth=width;c.strokeStyle=data.classes[ci].color;c.stroke();
}
function drawBase(){
 const g=geometry(),key=[sg,yMode,g.w,g.h,g.dpr.toFixed(4)].join("|");
 if(key===baseKey)return false;
 const {c,canvas}=canvasContext("chart",g.w,g.h,g.dpr),d=g.d,order=classOrder(d);
 const active=Array.from(activeClasses).sort((a,b)=>a-b).join(",");
 canvas.dataset.subgenome=sg;canvas.dataset.yMode=yMode;canvas.dataset.samples=String(d.ids.length);
 canvas.dataset.classOrder=order.join(",");canvas.dataset.activeClasses=active;
 canvas.dataset.trackedSample=trackedId||"";canvas.dataset.traceY="";
 canvas.dataset.dpr=g.dpr.toFixed(3);canvas.dataset.pixels=canvas.width+"x"+canvas.height;
 c.globalAlpha=1;c.clearRect(0,0,g.w,g.h);
 c.fillStyle="#f1f3f4";c.fillRect(0,0,g.w,g.h);
 c.strokeStyle="#fff";c.lineWidth=1;
 for(const x of g.xs){c.beginPath();c.moveTo(x,g.top);c.lineTo(x,g.top+g.plotH);c.stroke();}
 const ticks=5;
 for(let j=0;j<ticks;j++){
  const y=g.top+g.plotH*j/(ticks-1);c.beginPath();c.moveTo(g.left,y);c.lineTo(g.left+g.plotW,y);c.stroke();
 }
 c.fillStyle="#5b656c";c.font="11px Arial, sans-serif";c.textAlign="right";c.textBaseline="middle";
 if(yMode==="common"){
  const [lo,hi]=g.bounds[0];
  for(let j=0;j<ticks;j++){const v=hi-(hi-lo)*j/(ticks-1);c.fillText(fmtAxis(v),g.left-8,g.top+g.plotH*j/(ticks-1));}
 }else{
  c.textAlign="left";c.fillText("Per-PC min–max",g.left,18);
 }
 c.textBaseline="alphabetic";c.fillStyle="#4b555c";c.textAlign="center";
 const narrow=g.w<720;c.font=(narrow?9:10)+"px Arial, sans-serif";
 for(let i=0;i<nPc;i++){
  if(narrow){c.save();c.translate(g.xs[i],g.top+g.plotH+14);c.rotate(-Math.PI/4);c.textAlign="right";c.fillText(data.pcs[i],0,0);c.restore();}
  else c.fillText(data.pcs[i],g.xs[i],g.top+g.plotH+18);
 }
 c.lineJoin="round";c.lineCap="round";
 for(const ci of order)strokeClass(c,ci,d,g.xs,g.yFor,.12,.8);
 c.globalAlpha=1;
 baseKey=key;
 return true;
}
function drawOverlay(){
 const g=geometry(),d=g.d,active=Array.from(activeClasses).sort((a,b)=>a-b);
 const key=[sg,yMode,g.w,g.h,g.dpr.toFixed(4),active.join(","),trackedId||""].join("|");
 if(key===overlayKey)return false;
 const {c,canvas}=canvasContext("chartHighlight",g.w,g.h,g.dpr);
 c.globalAlpha=1;c.clearRect(0,0,g.w,g.h);
 if(active.length){
  c.globalAlpha=.82;c.fillStyle="#f1f3f4";c.fillRect(g.left,g.top,g.plotW,g.plotH);
  c.globalAlpha=1;c.strokeStyle="#fff";c.lineWidth=1;
  for(const x of g.xs){c.beginPath();c.moveTo(x,g.top);c.lineTo(x,g.top+g.plotH);c.stroke();}
  for(let j=0;j<5;j++){const y=g.top+g.plotH*j/4;c.beginPath();c.moveTo(g.left,y);c.lineTo(g.left+g.plotW,y);c.stroke();}
  const order=classOrder(d);
  c.lineJoin="round";c.lineCap="round";
  for(const ci of order)if(activeClasses.has(ci))strokeClass(c,ci,d,g.xs,g.yFor,.6,1.1);
 }
 if(trackedId&&d.byId.has(trackedId)){
  const si=d.byId.get(trackedId),vals=d.values[si],ci=d.classIndex[si];
  c.lineJoin="round";c.lineCap="round";
  for(const [color,width] of [["#fff",3.8],[data.classes[ci].color,1.8]]){
   c.beginPath();
   for(let p=0;p<nPc;p++){const x=g.xs[p],y=g.yFor(p,vals[p]);if(p===0)c.moveTo(x,y);else c.lineTo(x,y);}
   c.globalAlpha=1;c.lineWidth=width;c.strokeStyle=color;c.stroke();
  }
 }
 c.globalAlpha=1;
 const trace=trackedId&&d.byId.has(trackedId)?d.values[d.byId.get(trackedId)].map((v,p)=>g.yFor(p,v).toFixed(3)).join(","):"";
 canvas.dataset.subgenome=sg;canvas.dataset.yMode=yMode;canvas.dataset.samples=String(d.ids.length);
 canvas.dataset.activeClasses=active.join(",");canvas.dataset.trackedSample=trackedId||"";
 canvas.dataset.traceY=trace;canvas.dataset.dpr=g.dpr.toFixed(3);canvas.dataset.pixels=canvas.width+"x"+canvas.height;
 const base=$("chart");base.dataset.activeClasses=active.join(",");base.dataset.trackedSample=trackedId||"";base.dataset.traceY=trace;
 overlayKey=key;
 return true;
}
function flush(){
 raf=0;
 if(pendingBase){pendingBase=false;drawBase();pendingOverlay=true;}
 if(pendingOverlay){pendingOverlay=false;drawOverlay();}
}
function schedule(base=false,overlay=true){
 if(base)pendingBase=true;
 if(overlay)pendingOverlay=true;
 if(!raf)raf=requestAnimationFrame(flush);
}
function renderClasses(){
 const d=data.subgenomes[sg],html=[];
 for(let i=0;i<data.classes.length;i++){
  const item=data.classes[i];
  html.push('<button class="classItem" data-class="'+i+'" aria-pressed="'+activeClasses.has(i)+'"><i style="background:'+item.color+'"></i><span>'+esc(item.label)+'</span><b>'+d.counts[i]+'</b></button>');
 }
 $("classList").innerHTML=html.join("");
 $("filterCount").textContent=activeClasses.size?"selected: "+activeClasses.size:"";
 $("clearFilter").disabled=!activeClasses.size;
}
function updateTrackDisplay(){
 const d=data.subgenomes[sg];
 if(!trackedId){$("trackInfo").textContent="";$("trackValues").innerHTML="";return;}
 const si=d.byId.get(trackedId);
 if(si===undefined){trackedId=null;$("trackInfo").textContent="";$("trackValues").innerHTML="";return;}
 const ci=d.classIndex[si],raw=d.rawClass[si],vals=d.values[si];
 $("trackInfo").textContent=trackedId+" · "+data.classes[ci].label+" · raw: "+raw;
 let html="";
 for(let p=0;p<nPc;p++)html+='<span><em>'+data.pcs[p]+'</em>'+esc(String(vals[p]))+'</span>';
 $("trackValues").innerHTML=html;
}
function trackSample(raw){
 const id=String(raw||"").trim(),d=data.subgenomes[sg];
 if(!id){trackedId=null;updateTrackDisplay();schedule(false,true);return;}
 if(!d.byId.has(id)){
  trackedId=null;$("trackInfo").textContent="Sample not found: "+id;$("trackValues").innerHTML="";schedule(false,true);return;
 }
 trackedId=id;updateTrackDisplay();schedule(false,true);
}
function changeSg(next){
 sg=next;
 document.querySelectorAll("[data-sg]").forEach(b=>b.setAttribute("aria-pressed",b.dataset.sg===sg));
 const d=data.subgenomes[sg];
 if(trackedId&&!d.byId.has(trackedId)){trackedId=null;$("sampleInput").value="";}
 const options=d.ids.map(id=>'<option value="'+esc(id)+'"></option>').join("");
 if(options!==optionsHtml){optionsHtml=options;$("sampleOptions").innerHTML=options;}
 updateTrackDisplay();renderClasses();schedule(true,true);
}
initData();
document.querySelectorAll("[data-sg]").forEach(b=>{b.onclick=()=>changeSg(b.dataset.sg);});
$("yMode").onchange=()=>{yMode=$("yMode").value;schedule(true,true);};
$("classList").onclick=e=>{
 const b=e.target.closest("button[data-class]");if(!b)return;
 const ci=+b.dataset.class;
 if(activeClasses.has(ci))activeClasses.delete(ci);else activeClasses.add(ci);
 renderClasses();schedule(false,true);
};
$("clearFilter").onclick=()=>{activeClasses.clear();renderClasses();schedule(false,true);};
$("sampleInput").oninput=()=>trackSample($("sampleInput").value);
$("sampleInput").onchange=()=>trackSample($("sampleInput").value);
changeSg("A");
flush();
const ro=new ResizeObserver(()=>schedule(true,true));ro.observe($("chartWrap"));
window.onresize=()=>schedule(true,true);
</script>
</html>
"""


def load_palettes():
    path = REPO / "src/python/genetics/genomics/population/palettes.py"
    spec = importlib.util.spec_from_file_location("pca_parallel_palettes", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _read_scores(path: Path, sg: str):
    frame = pd.read_csv(path, sep="\t", dtype={"sample": str})
    if list(frame.columns) != ["sample", *PCS]:
        raise ValueError(f"{path}: unexpected columns")
    if len(frame) != EXPECTED[sg]:
        raise ValueError(f"{path}: expected {EXPECTED[sg]} rows, found {len(frame)}")
    if frame["sample"].isna().any() or not frame["sample"].is_unique:
        raise ValueError(f"{path}: sample IDs must be non-missing and unique")
    if not frame["sample"].map(lambda value: isinstance(value, str)).all():
        raise ValueError(f"{path}: sample IDs must be strings")
    values = frame[PCS].apply(pd.to_numeric, errors="raise").to_numpy(dtype=float)
    if not np.isfinite(values).all():
        raise ValueError(f"{path}: non-finite PC score")
    return frame["sample"].tolist(), values


def build_payload(pca_dir: Path, meta_path: Path) -> dict:
    meta = pd.read_csv(meta_path, sep="\t", dtype=str)
    if "sample" not in meta.columns or meta["sample"].isna().any() or not meta["sample"].is_unique:
        raise ValueError(f"{meta_path}: sample column must be non-missing and unique")
    if "evolution_classified" not in meta.columns:
        raise ValueError(f"{meta_path}: missing evolution_classified")
    meta = meta.set_index("sample", drop=False)
    frames = {}
    all_samples = set()
    for sg in "ABD":
        ids, values = _read_scores(pca_dir / f"{sg}.pca.scores.tsv", sg)
        missing = sorted(set(ids) - set(meta.index))
        if missing:
            raise ValueError(f"{sg}: {len(missing)} PCA samples missing from metadata")
        frames[sg] = (ids, values)
        all_samples.update(ids)
    raw = meta.loc[sorted(all_samples), "evolution_classified"]
    if raw.isna().any() or raw.astype(str).str.strip().eq("").any():
        raise ValueError("evolution_classified must not be missing for PCA samples")
    raw = raw.astype(str)
    palettes = load_palettes()
    normalized = raw.map(palettes.normalize_evolution_level)
    if normalized.isna().any():
        raise ValueError("normalized evolution class must not be missing")
    labels = sorted(set(normalized))
    ordered = sorted(labels, key=lambda label: (
        palettes.evolution_rank(label) is None,
        palettes.evolution_rank(label) or 0,
        label,
    ))
    used = set()
    classes = []
    for label in ordered:
        color = palettes.evolution_color(label)
        if color is None:
            color = next((c for c in palettes.EVOLUTION_FALLBACK if c not in used), "#7f7f7f")
        used.add(color)
        classes.append({"label": label, "color": color})
    class_index = {item["label"]: i for i, item in enumerate(classes)}
    subgenomes = {}
    for sg, (ids, values) in frames.items():
        raw_for_sg = meta.loc[ids, "evolution_classified"].astype(str)
        norm_for_sg = raw_for_sg.map(palettes.normalize_evolution_level)
        class_ids = [class_index[label] for label in norm_for_sg]
        counts = [0] * len(classes)
        for ci in class_ids:
            counts[ci] += 1
        subgenomes[sg] = {
            "ids": ids,
            "classIndex": class_ids,
            "rawClass": raw_for_sg.tolist(),
            "values": values.tolist(),
            "counts": counts,
            "common": [float(values.min()), float(values.max())],
            "perPc": [[float(values[:, j].min()), float(values[:, j].max())] for j in range(len(PCS))],
        }
    return {"pcs": PCS, "classes": classes, "subgenomes": subgenomes}


def render_html(payload: dict) -> str:
    encoded = json.dumps(payload, ensure_ascii=False, separators=(",", ":")).replace("<", "\\u003c")
    return TEMPLATE.replace("WHEAT_DATA", encoded)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pca-dir", type=Path, default=DEFAULT_PCA_DIR)
    parser.add_argument("--meta", type=Path, default=DEFAULT_META)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    if not args.output.parent.is_dir():
        raise SystemExit(f"Output directory does not exist: {args.output.parent}")
    if args.output.exists():
        raise SystemExit(f"Refusing to overwrite existing output: {args.output}")
    payload = build_payload(args.pca_dir, args.meta)
    html = render_html(payload)
    try:
        with args.output.open("x", encoding="utf8") as stream:
            stream.write(html)
    except FileExistsError as exc:
        raise SystemExit(f"Refusing to overwrite existing output: {args.output}") from exc
    print(args.output, args.output.stat().st_size)
    for sg in "ABD":
        print(sg, len(payload["subgenomes"][sg]["ids"]))


if __name__ == "__main__":
    main()
