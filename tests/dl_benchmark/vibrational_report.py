"""Generate the offline VCI and radial DVR comparison from vibrational_scale.csv."""
import argparse
import csv
import json
from pathlib import Path


PAGE = """<!doctype html>
<html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Vibrational solver crossovers</title>
<style>
:root{color-scheme:light dark;--dense:light-dark(#255489,#9ccbff);--dl:light-dark(#00715c,#6ce0bf);
  --rule:color-mix(in srgb,CanvasText 18%,Canvas);--soft:color-mix(in srgb,CanvasText 4%,Canvas)}
body{margin:0;color:CanvasText;background:Canvas;font:15px/1.5 system-ui,sans-serif}
main{max-width:1060px;margin:auto;padding:28px 20px}
h1{font-size:clamp(25px,4vw,36px);line-height:1.15;letter-spacing:-.03em;margin:8px 0}
nav{display:flex;align-items:end;flex-wrap:wrap;gap:12px 20px;margin:22px 0 16px}
label{display:grid;gap:4px;font-weight:600}
select{font:inherit;padding:7px;border-radius:6px;border:1px solid var(--rule)}
output{align-self:center;max-width:40ch;font-variant-numeric:tabular-nums}
.wrap{overflow:auto}
table{width:100%;border-spacing:0;font-size:14px;font-variant-numeric:tabular-nums;white-space:nowrap}
td,th{padding:8px 10px;text-align:right;border-bottom:1px solid var(--rule)}
td:first-child,th:first-child{text-align:left}
thead,tr:hover{background:var(--soft)}
.bar{min-width:170px;width:26%}
.axis{display:flex;justify-content:space-between}
.dense{color:var(--dense)}.dl{color:var(--dl)}
.track{height:12px;background:linear-gradient(to right,transparent calc(50% - .5px),CanvasText 50%,transparent calc(50% + .5px))}
.track span{display:block;background:currentColor;height:100%}
.switch td{border-top:2px dashed var(--dl)}
footer{font-size:13px;margin-top:18px;max-width:96ch}a{color:var(--dense)}
</style>
<main>
<a href="vibrational_scale.csv">Median timings and memory (CSV)</a>
<h1>Vibrational solver crossovers</h1>
<nav aria-label="Benchmark selection">
  <label>Calculation<select id="op"></select></label>
  <label>Levels<select id="roots"></select></label>
  <label>Measurement<select id="metric"><option value="ms">Elapsed time</option>
    <option value="peak_ws_mib">Peak working set</option></select></label>
  <output id="choice" aria-live="polite"></output>
</nav>
<div class="wrap"><table>
<thead><tr><th id="size"></th><th id="dimension"></th><th id="dense"></th><th id="dl"></th>
<th class="bar"><div class="axis"><span class="dense">← Dense lower</span><span class="dl">DL lower →</span></div></th>
<th>Dense ÷ DL</th><th>Previous</th><th>Automatic</th><th>Pairs</th></tr></thead>
<tbody id="data"></tbody>
</table></div>
<footer>
<p>DL means Davidson–Liu. Ratios above 1 favor DL. Each doubling adds the same length to a bar.
The dashed line marks the first sampled dimension where Automatic starts with DL.
Bold selections differ from the previous rule. The solver choice stays the same across measurement views.</p>
<p id="note"></p>
<p>Timings are medians for the numerical call. Peak working sets include the whole process.
Small differences can reflect system load and allocator behavior.</p>
</footer>
</main>
<script>
const rows = /*DATA*/;
const labels = {vci:"VCI · 3 modes",vci4:"VCI · 4 modes",vci6:"VCI · 6 modes",vci8:"VCI · 8 modes",
  dvr:"Radial DVR",symmetric:"Symmetric DVR",heavy:"Heavy DVR",ir:"Radial IR · multiple J",fit:"Rotational fit"};
const id = key => document.getElementById(key);
const op=id("op"), roots=id("roots"), metric=id("metric");
const number = n => Number(n).toLocaleString("en-US",{maximumSignificantDigits:5});
const short = name => name === "Davidson" ? "DL" : "Dense";
function draw() {
  const set = rows.filter(r=>r.method===op.value && r.roots===roots.value)
                  .sort((a,b)=>a.dimension-b.dimension);
  const vci=op.value.startsWith("vci"), unit=metric.value==="ms" ? "ms" : "MiB";
  const threshold=Number(set[0].threshold);
  id("choice").textContent=threshold ? "Automatic starts Davidson–Liu at "+number(threshold)+
    (vci ? " product states." : " interior points ("+number(threshold+2)+" grid points).") :
    "Automatic uses dense diagonalization.";
  id("size").textContent=vci ? "Basis quanta" : "Grid points";
  id("dimension").textContent=vci ? "Product states" : "Interior";
  id("dense").textContent="Dense ("+unit+")";
  id("dl").textContent="DL ("+unit+")";
  id("note").textContent=vci ? "The level count includes the ground state. Degenerate partners can extend the selection." :
    "The grid includes both boundary points. Only the interior points enter the Hamiltonian.";
  const ratio=r=>r["dense_"+metric.value]/r["dl_"+metric.value];
  const extent=Math.max(1,...set.map(r=>Math.abs(Math.log2(ratio(r)))));
  id("data").replaceChildren();
  let switched=false;
  for(const r of set){
    const tr=id("data").insertRow(), q=ratio(r);
    const cell=text=>{const td=tr.insertCell();td.textContent=text;return td};
    cell(number(vci ? r.size : Number(r.dimension)+2));
    cell(number(r.dimension));
    for(const solver of ["dense","dl"]) cell(number(r[solver+"_"+metric.value]));
    const track=document.createElement("div"), bar=document.createElement("span");
    const width=50*(Math.abs(Math.log2(q))/extent);
    track.className="track "+(q>=1?"dl":"dense");
    bar.style.width=width+"%";
    bar.style.marginLeft=(q>=1?50:50-width)+"%";
    track.append(bar);
    cell("").append(track);
    cell(q.toFixed(3)+"×").className=q===1?"":q>1?"dl":"dense";
    cell(short(r.old_start));
    const now=cell(short(r.automatic_start));
    if(r.automatic_start!==r.old_start) now.style.fontWeight="bold";
    if(!switched && r.automatic_start==="Davidson"){ tr.className="switch"; switched=true; }
    cell(r.pairs);
  }
}
function setLevels(k){
  const counts=[...new Set(rows.filter(r=>r.method===op.value).map(r=>r.roots))].sort((a,b)=>a-b);
  roots.replaceChildren(...counts.map(n=>new Option(n,n)));
  roots.value=counts.includes(k)?k:counts[0];
  draw();
}
for(const [key,label] of Object.entries(labels))
  if(rows.some(r=>r.method===key)) op.add(new Option(label,key));
op.onchange=()=>setLevels(roots.value);
roots.onchange=metric.onchange=draw;
if(op.options.length) setLevels("5");
else id("choice").textContent="No matching measurements.";
</script></html>
"""


def report(source):
    fields = ("method", "size", "dimension", "roots", "pairs", "dense_ms", "dl_ms",
              "dense_peak_ws_mib", "dl_peak_ws_mib", "automatic_start", "old_start", "threshold")
    rows = [{key: row[key] for key in fields} for row in csv.DictReader(source)]
    return PAGE.replace("/*DATA*/", json.dumps(rows, separators=(",", ":")).replace("<", r"\u003c"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=Path(__file__).parent / "results")
    parser.add_argument("--check", action="store_true", help="compare with the saved report without writing")
    args = parser.parse_args()
    with (args.results / "vibrational_scale.csv").open(encoding="utf-8-sig", newline="") as stream:
        page = report(stream)
    target = args.results / "vibrational_scale.html"
    if args.check:
        if not target.is_file():
            raise SystemExit(f"Run without --check first to generate {target}")
        if target.read_text(encoding="utf-8") != page:
            raise SystemExit(f"Saved report differs from {target}")
    else:
        target.write_text(page, encoding="utf-8")
