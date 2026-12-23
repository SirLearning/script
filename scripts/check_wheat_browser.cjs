// Run with Node and the generated HTML path. This tests selection logic, not CSS.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const vm = require("node:vm");
const html = fs.readFileSync(process.argv[2], "utf8");
const template = fs.readFileSync(__dirname + "/wheat_browser.html", "utf8");
const [before, after] = template.split("WHEAT_DATA");
assert(html.startsWith(before) && html.endsWith(after));
assert(!template.includes("色带") && !template.includes('class="bands"'));
assert.match(template, /#tree\{[^}]*height:clamp\(300px/);
assert(!/\.plots\{[^}]*height:max\(90vh/.test(template));
assert(template.includes('id="pca12"') && template.includes('id="pca13"'));
assert(!template.includes('id="pca"'));
assert(template.includes("#pcaPair{display:grid"));
assert.match(template, /#pca12,#pca13\{aspect-ratio:1\.65\}/);
assert.match(template, /@media\(max-width:420px\)\{#pca12,#pca13\{min-height:84px\}\}/);
const pcaVarNote = "占前 20 个 PC 方差";
assert.equal(template.split(pcaVarNote).length - 1, 1);
assert.match(template, /id="pcaPair">[\s\S]*?<small id="pcaVarNote">占前 20 个 PC 方差<\/small>/);
assert.match(template, /#pcaVarNote\{[^}]*font-size:11px/);
const elements = new Map();
const tabs = [..."ABD"].map(s => ({dataset: {s}, setAttribute() {}}));
const resizeObservers = [];
class MockResizeObserver {
  constructor(callback) {
    this.callback = callback;
    this.observed = [];
    resizeObservers.push(this);
  }
  observe(element) { this.observed.push(element.id); }
}
const triggerResize = () => resizeObservers.forEach(observer => observer.callback());
function canvasContext(id) {
  if (!["pca12", "pca13"].includes(id)) return new Proxy({}, {
    get: (obj, key) => obj[key] ?? ((...args) => assert(!args.some(Number.isNaN), key))
  });
  const target = {};
  const ops = [];
  elements.get(id)._ops = ops;
  return new Proxy(target, {
    get(obj, key) {
      if (key in obj) return obj[key];
      return (...args) => {
        assert(!args.some(Number.isNaN), key);
        ops.push({key, args, fillStyle: obj.fillStyle, strokeStyle: obj.strokeStyle, lineWidth: obj.lineWidth, globalAlpha: obj.globalAlpha, font: obj.font});
      };
    },
    set(obj, key, value) { obj[key] = value; return true; }
  });
}
const document = {
  getElementById(id) {
    assert(template.includes('id="' + id + '"'));
    if (!elements.has(id)) elements.set(id, {
      id,
      value: ({k: "10", zoom: "121"})[id] || "",
      clientWidth: id === "donut" ? 112 : ["pca12", "pca13"].includes(id) ? 320 : 640,
      clientHeight: ["pca12", "pca13"].includes(id) ? 242 : 300,
      style: {}, dataset: {}, scrollTop: 0,
      textContent: id === "pcaVarNote" ? pcaVarNote : "",
      getContext: () => canvasContext(id)
    });
    return elements.get(id);
  },
  querySelectorAll: () => tabs
};
document.getElementById("payload").textContent = html.slice(before.length, -after.length);
const script = after.split("<script>")[1].split("</script>")[0];
vm.runInNewContext(script + `
  assert(data.pca && typeof data.pca === "object", "payload must contain data.pca");
  assert.equal($("pcaVarNote").textContent, "占前 20 个 PC 方差");
  const pcaFor = sg => data.pca[sg] || {};
  const pcaCanvases = [
    {id: "pca12", yAxis: "PC2", yVariance: 1, yPoint: 1},
    {id: "pca13", yAxis: "PC3", yVariance: 2, yPoint: 2}
  ];
  const drawable = id => {
    const xy = pcaFor(sg)[id];
    return Array.isArray(xy) && xy.length >= 3 && xy.slice(0, 3).every(Number.isFinite);
  };
  const axisLabel = (axis, index) => {
    const values = (data.pcaVariance || {})[sg];
    const value = Array.isArray(values) ? values[index] : undefined;
    return Number.isFinite(value) ? axis + " (" + value.toFixed(2) + "%)" : axis;
  };
  const assertPca = () => {
    const id = p.ids[chosen], table = pcaFor(sg);
    const points = p.ids.filter(drawable);
    const expectedNote = !points.length ? "本亚基因组无 PCA 坐标" : drawable(id) ? "" : "本样本无 PCA 坐标";
    assert.equal($("pcaNote").textContent, expectedNote);
    let x0 = 0, x1 = 1;
    if (points.length) {
      const xs = points.map(name => table[name][0]);
      x0 = Math.min(...xs);
      x1 = Math.max(...xs);
      if (x1 - x0 < 1e-9) { x0 -= 1; x1 += 1; }
    }
    for (const spec of pcaCanvases) {
      const canvas = $(spec.id);
      assert.equal(canvas.dataset.sample, id);
      assert.equal(canvas.dataset.points, String(points.length));
      assert.equal(canvas.dataset.xLabel, axisLabel("PC1", 0));
      assert.equal(canvas.dataset.yLabel, axisLabel(spec.yAxis, spec.yVariance));
      assert.equal(canvas.dataset.xRange, x0.toFixed(6) + "," + x1.toFixed(6));
      const clearIndex = canvas._ops.findIndex(op => op.key === "clearRect");
      const drawIndex = canvas._ops.findIndex(op => ["arc", "stroke", "fill", "fillRect", "fillText"].includes(op.key));
      assert(clearIndex >= 0);
      assert(drawIndex < 0 || clearIndex < drawIndex);
      if (points.length) {
        assert(canvas._ops.some(op => op.key === "fillText" && op.args[0] === axisLabel("PC1", 0)));
        assert(canvas._ops.some(op => op.key === "fillText" && op.args[0] === axisLabel(spec.yAxis, spec.yVariance)));
      }
      const fills = canvas._ops.filter(op => op.key === "fill");
      if (!drawable(id)) {
        assert.equal(canvas.dataset.pc, "");
        assert.equal(canvas.dataset.ring, "");
        assert.equal(canvas.dataset.ringX, "");
        assert.equal(canvas.dataset.ringY, "");
        assert(!canvas._ops.some(op => op.key === "stroke" && op.strokeStyle === hot));
        assert(!canvas._ops.some(op => op.key === "arc" && (op.args[2] === 6.4 || op.args[2] === 3.2)));
        assert(fills.every(op => op.globalAlpha === 0.55));
        continue;
      }
      const xy = table[id];
      assert.equal(canvas.dataset.pc, xy[0].toFixed(6) + "," + xy[spec.yPoint].toFixed(6));
      assert.equal(canvas.dataset.ring, "2");
      const w = canvas.clientWidth, h = canvas.clientHeight;
      const ys = points.map(name => table[name][spec.yPoint]);
      let y0 = Math.min(...ys), y1 = Math.max(...ys);
      if (y1 - y0 < 1e-9) { y0 -= 1; y1 += 1; }
      const X = value => 34 + (value - x0) / (x1 - x0) * (w - 44);
      const Y = value => 8 + (h - 34) - (value - y0) / (y1 - y0) * (h - 34);
      assert.equal(canvas.dataset.ringX, X(xy[0]).toFixed(3));
      assert.equal(canvas.dataset.ringY, Y(xy[spec.yPoint]).toFixed(3));
      const arcs = canvas._ops.filter(op => op.key === "arc");
      assert.equal(arcs.filter(op => op.args[2] === 1.2).length, points.length - 1);
      assert.equal(arcs.at(-2).args[2], 6.4);
      assert.equal(arcs.at(-1).args[2], 3.2);
      const strokes = canvas._ops.filter(op => op.key === "stroke");
      assert.equal(strokes.at(-2).strokeStyle, "#fff");
      assert.equal(strokes.at(-2).lineWidth, 3);
      assert.equal(strokes.at(-2).globalAlpha, 1);
      assert.equal(strokes.at(-1).strokeStyle, hot);
      assert.equal(strokes.at(-1).lineWidth, 2);
      assert.equal(strokes.at(-1).globalAlpha, 1);
      assert.equal(fills.length, points.length);
      assert(fills.slice(0, -1).every(op => op.globalAlpha === 0.55));
      assert.equal(fills.at(-1).globalAlpha, 1);
    }
    assert.equal($("pca12").dataset.xRange, $("pca13").dataset.xRange);
    assert.equal($("pca12").dataset.xLabel, $("pca13").dataset.xLabel);
    if (drawable(id)) assert.equal($("pca12").dataset.ringX, $("pca13").dataset.ringX);
  };
  assert.equal($("identity").textContent, "DE091A");
  assert(!$("list").innerHTML.includes("bands"));
  assert.equal($("country").textContent, "India");
  assert.equal(p.clusters[p.dominant[chosen]], 6);
  assert.equal(p.dominant[chosen], 9);
  for (const [name,area,n] of [["Yugoslavia","Europe",50],["Czechoslovakia","Europe",12],["USSR","Eurasia",95]]) {
    const group = Object.values(data.samples).filter(s=>s.country===name);
    assert.equal(group.length,n);
    assert(group.every(s=>s.area===area));
  }
  const chinaIndex=p.ids.findIndex(id=>data.samples[id].country==="China");
  assert(chinaIndex>=0);
  select(chinaIndex);
  assert.equal($("world").dataset.country,"China");
  assert.equal($("donut").dataset.component,p.dominant[chosen]+1);
  assert(data.world.every(([,region])=>colors.area[region]));
  for(const name of Object.keys(p.pies)){
    if(!data.historical.includes(name))assert(data.world.some(([names])=>names.includes(name)),name);
  }
  for (const key of ["A10","A5","B10","B5","D10","D5"]) {
    $("k").value = key.slice(1);
    change(key[0], "DE091A");
    if (key.startsWith("D")) assert($("notice").textContent.includes("DE091A"));
    assert.equal(leaf.length, p.ids.length);
    assert.deepEqual(p.ids, data.panels[key[0]+"5"].ids);
    assertPca();
    for (let j=nodes.length-1;j>=0;j--) {
      const node=nodes[j];
      node.size=node.kids.reduce((sum,child)=>sum+child.size,0) || 1;
      assert(node.kids.every((child,i)=>!i || node.kids[i-1].size>=child.size));
    }
    assert.equal(nodes[0].size,p.ids.length);
    assert.equal(Object.keys(p.pies).length, key.startsWith("D") ? 103 : 105);
    assert.equal($("keys").innerHTML.split(" · C").length-1, p.clusters.length);
    for (const [,title] of tracks) assert($("keys").innerHTML.includes(title));
    const totals = new Map();
    for (const [i,n] of leaf.entries()) {
      const sample = data.samples[p.ids[i]];
      for (const [field] of tracks) assert(colors[field][sample[field]]);
      if (sample.country) {
        assert(p.pies[sample.country]);
        if (!totals.has(sample.country)) totals.set(sample.country, Array(p.clusters.length).fill(0));
        p.q[i].forEach((v,j)=>totals.get(sample.country)[j]+=v);
      }
      assert.equal(n.i, i);
      assert(Number.isFinite(n.x) && Number.isFinite(n.y) && n.depth > 0);
      assert(p.q[i][p.dominant[i]] >= Math.max(...p.q[i]) - 1e-6);
    }
    for (const [country,sums] of totals) {
      const total=sums.reduce((a,b)=>a+b,0);
      sums.forEach((v,j)=>assert(Math.abs(v/total-p.pies[country][3][j])<1e-7));
    }
    const historical=data.historical.map(name=>p.ids.findIndex(id=>data.samples[id].country===name));
    assert(historical.every(i=>i>=0));
    for (const i of [0,chosen,300,p.ids.length-1,...historical,p.ids.findIndex(id=>!data.samples[id].country)]) {
      $("list").onclick({target:{closest:()=>({dataset:{index:String(i)}})}});
      const path = $("tree").dataset.path.split(",").map(Number);
      assert.equal(path[0], leaf[i].j);
      assert.equal(path.at(-1), 0);
      assert.equal(path.length, leaf[i].depth + 1);
      assert.equal($("tree").dataset.sample, p.ids[i]);
      assert.equal($("tree").dataset.selectedX, positions[i]);
      assert.equal($("tree").dataset.strips,tracks.map(([field])=>colors[field][data.samples[p.ids[i]][field]]).join(","));
      const country = data.samples[p.ids[i]].country;
      if (p.pies[country] || !country) assert.equal($("world").dataset.country, country);
      assert.equal($("donut").dataset.component, p.pies[country] ? p.dominant[i]+1 : "");
      assertPca();
    }
    const target = p.ids[100];
    $("search").value = target;
    $("search").oninput();
    $("search").onkeydown({key:"Enter"});
    assert.equal(p.ids[chosen], target);
    assertPca();
    for (const zoom of ["0","31","121"]) {
      $("zoom").value = zoom;
      $("zoom").onchange();
      assert(positions.every((v,i)=>!i || v>positions[i-1]));
      assertPca();
      $("tree").onclick({offsetX:positions[101],offsetY:290});
      assert.equal(chosen,101);
      assertPca();
    }
    const original = chosen;
    const drawn = p.ids.findIndex(drawable);
    assert(drawn >= 0, "panel needs at least one drawable PCA point");
    let missing = p.ids.findIndex(id => !drawable(id)), restore;
    if (missing < 0) {
      missing = p.ids.findIndex((id, i) => i !== original && drawable(id));
      assert(missing >= 0, "need a second drawable sample to probe missing coordinates");
      restore = pcaFor(sg)[p.ids[missing]];
      delete pcaFor(sg)[p.ids[missing]];
    }
    select(drawn, false);
    assertPca();
    select(missing, false);
    assertPca();
    if (restore !== undefined) pcaFor(sg)[p.ids[missing]] = restore;
    select(original, false);
    assertPca();
    console.log(key, "OK", p.ids.length);
  }
  change("A", "DE091A");
  const aDrawn = p.ids.findIndex(drawable);
  if (aDrawn >= 0) {
    select(aDrawn, false);
    assertPca();
  }
  const savedB = data.pca.B;
  delete data.pca.B;
  change("B", "DE091A");
  assert($("pcaNote").textContent.includes("本亚基因组无 PCA 坐标"));
  for (const spec of pcaCanvases) {
    assert.equal($(spec.id).dataset.points, "0");
    assert.equal($(spec.id).dataset.pc, "");
    assert.equal($(spec.id).dataset.ring, "");
    assert($(spec.id)._ops.some(op => op.key === "clearRect"));
    assert(!$(spec.id)._ops.some(op => op.key === "stroke" || op.key === "arc"));
  }
  data.pca.B = savedB;
  change("B", "DE091A");
  assertPca();
  $("k").value = "5";
  $("k").onchange();
  assert.equal(p, data.panels.B5);
  assertPca();
  document.querySelectorAll("[data-s]")[0].onclick();
  assert.equal(p, data.panels.A5);
  assertPca();
  document.querySelectorAll("[data-s]")[2].onclick();
  assert.equal(p, data.panels.D5);
  assertPca();
  $("k").value = "10";
  $("k").onchange();
  assert.equal(p, data.panels.D10);
  assertPca();
  change("B", "DE091A");
  const labelIndex = p.ids.findIndex(drawable);
  assert(labelIndex >= 0, "B10 needs drawable PCA coordinates");
  select(labelIndex, false);
  const hadVariance = !!data.pcaVariance;
  const savedVariance = hadVariance ? data.pcaVariance.B : undefined;
  if (!data.pcaVariance) data.pcaVariance = {};
  delete data.pcaVariance.B;
  renderPca();
  for (const spec of pcaCanvases) {
    assert.equal($(spec.id).dataset.xLabel, "PC1");
    assert.equal($(spec.id).dataset.yLabel, spec.yAxis);
    assert(!$(spec.id)._ops.some(op => op.key === "fillText" && String(op.args[0]).includes("%")));
  }
  data.pcaVariance.B = [12.34, null, 5.67];
  renderPca();
  assert.equal($("pca12").dataset.xLabel, "PC1 (12.34%)");
  assert.equal($("pca12").dataset.yLabel, "PC2");
  assert.equal($("pca13").dataset.xLabel, "PC1 (12.34%)");
  assert.equal($("pca13").dataset.yLabel, "PC3 (5.67%)");
  if (hadVariance && savedVariance !== undefined) data.pcaVariance.B = savedVariance;
  else delete data.pcaVariance.B;
  if (!hadVariance) delete data.pcaVariance;
  renderPca();
  assertPca();
  const sizeIndex = p.ids.findIndex(drawable);
  assert(sizeIndex >= 0, "B10 needs drawable PCA coordinates for resize");
  select(sizeIndex, false);
  assertPca();
  const beforeX = pcaCanvases.map(spec => $(spec.id).dataset.ringX);
  for (const spec of pcaCanvases) {
    $(spec.id).clientWidth = 500;
    $(spec.id).clientHeight = 420;
  }
  triggerResize();
  for (const spec of pcaCanvases) {
    assert.equal($(spec.id).width, 500);
    assert.equal($(spec.id).height, 420);
    assert.notEqual($(spec.id).dataset.ringX, beforeX[pcaCanvases.indexOf(spec)]);
  }
  assertPca();
  assert(resizeObservers.some(observer => observer.observed.includes("tree") && observer.observed.includes("pca12") && observer.observed.includes("pca13")));
  for (const spec of pcaCanvases) {
    $(spec.id).clientWidth = 140;
    $(spec.id).clientHeight = 84;
  }
  triggerResize();
  assertPca();
  for (const spec of pcaCanvases) {
    const texts = $(spec.id)._ops.filter(op => op.key === "fillText");
    assert.equal(texts.length, 2);
    assert(texts.every(op => op.font === "8px Arial, sans-serif"));
  }
  for (const spec of pcaCanvases) {
    $(spec.id).clientWidth = 320;
    $(spec.id).clientHeight = 242;
  }
  triggerResize();
  assertPca();
`, {document, assert, console, window: {devicePixelRatio: 1}, ResizeObserver: MockResizeObserver, resizeObservers, triggerResize});
