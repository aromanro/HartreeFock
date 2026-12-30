"""Build a self-contained, offline comparison from the paired measurements."""
import csv
import json
from pathlib import Path
import sys

folder = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent/"results"
with (folder/"comparison.csv").open(newline="") as stream:
    data = [{k: v if k in ("method", "angular_basis") else float(v) for k,v in row.items()}
            for row in csv.DictReader(stream)]

page = """<!doctype html>
<html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Dense and Davidson–Liu performance</title>
<style>
*{box-sizing:border-box}body{margin:0;color:#142e40;background:#f6f7f5;font:15px/1.5 system-ui,sans-serif}
main{max-width:1070px;margin:auto;padding:36px 24px}h1{font-size:clamp(28px,4.2vw,45px);letter-spacing:-.04em;
margin:.2em 0;line-height:1.15}p{max-width:88ch;margin:12px 0;color:#475c68}
small{font-weight:700;letter-spacing:.13em;color:#006c61}button{font:inherit;background:white;
color:inherit;border:1px solid #c5d0d5;border-radius:6px;padding:7px 12px;cursor:pointer}
button[aria-pressed=true]{background:#173449;color:white;border-color:#173449}
nav{display:flex;flex-wrap:wrap;gap:6px;margin-top:10px;padding:12px 0}
.controls{background:#f6f7f5;position:sticky;top:0;padding-bottom:10px}
.wrap{overflow:auto;border:1px solid #d6e0e0;border-radius:8px;background:white}
table{width:100%;border-spacing:0;font-size:14px;font-variant-numeric:tabular-nums;white-space:nowrap}
td,th{text-align:right;border-top:1px solid #e8eded;padding:9px 13px}thead th{border:0}
tr>*:first-child{text-align:left}tbody th{text-align:left;background:#e5efee;color:#16524d;font-weight:650}
.plot{width:23%}.plot i{display:block;height:7px;margin:3px 0;border-radius:0 3px 3px 0}
.dense{color:#3354a4}.dl{color:#007467}i.dense{background:#4367bb}i.dl{background:#008777}
tr:hover td{background:#f7fafb}.last{font-weight:650}footer{margin-top:22px;font-size:14px}
summary{cursor:pointer;font-weight:650}a{color:#006658}#guide{font-size:14px;margin:0}
@media(max-width:720px){main{padding:20px 10px}td,th{padding:7px}.plot{display:none}table{font-size:13px}}
</style>
<main>
<small>HARTREEFOCK &nbsp; / &nbsp; RELEASE BENCHMARK</small>
<h1>Dense vs Davidson–Liu</h1>
<p id="summary"></p>
<div class="controls"><nav aria-label="Measurement"></nav>
<p id="guide" aria-live="polite"></p></div>
<div class="wrap"><table>
<thead><tr><th>Calculation</th><th>N</th><th>Roots</th><th class="dense">Dense</th>
<th class="dl">Davidson–Liu</th><th class="plot">Within each row</th><th>Dense ÷ DL</th></tr></thead>
<tbody id="rows"></tbody></table></div>
<footer><details open><summary>How to read the measurements</summary>
<p>Shorter bars mean less time or memory. Blue represents dense and green represents Davidson–Liu.
Each pair is scaled to its larger value. Ratios above 1 favor Davidson–Liu. Small differences
can reflect timing noise and allocator behavior. Hover over a timed call to see its range.</p>
<p>N counts electronic excitations, VCI product states or interior grid points. The state selection
for CIS surfaces is a root index. SOC requests the indicated number of parents per spin and
diagonalizes the mixed manifold densely. The ΔSCF, NOCI and EOM rows measure CIS initialization
only. IR includes multiple rotational shells, population checks and a fit.</p>
<p>Memory is the Windows process peak through completion of the call. It includes the executable,
libraries, reference orbitals and integral caches. Preparation can determine the peak even
when the solver uses less workspace.</p></details>
<a href="comparison.csv">Download measurements (CSV)</a>SAMPLE_LINK</footer>
</main>
<script>
const data=DATASET;
const labels={geometry:'CIS surface',track:'CIS surface tracking',guess:'ΔSCF / NOCI seeds',
 uguess:'ΔSCF / NOCI seeds',eom:'EOM seeds',triplet:'Triplet CIS',soc:'CIS spin–orbit',
 tdhf:'TDHF',utdhf:'UTDHF',cis:'CIS',cisd:'CIS(D)',ucis:'UCIS',ucisd:'UCIS(D)',
 dvr:'Radial DVR · J = 7',ir:'Radial IR + fit',vci:'VCI'};
const metrics=[
 ['ms','Timed call','ms','Time spent in each numerical API call after common setup.'],
 ['total_ms','Including setup','ms','Time from input preparation through the solver call, including reference calculations.'],
 ['setup_peak_ws_mib','Preparation peak','MiB','Peak resident memory before the timed call.'],
 ['peak_ws_mib','Peak working set','MiB','Peak resident memory, including shared pages.'],
 ['peak_commit_mib','Peak commit','MiB','Peak process commit charge, including private allocations.']];
const groups=[
 ['CIS surfaces and starting vectors',['geometry','track','guess','uguess','eom']],
 ['Triplets, spin–orbit coupling and response',['triplet','soc','tdhf','utdhf']],
 ['Vibrational configuration interaction',['vci']],
 ['Radial motion',['dvr','ir']],
 ['Additional electronic reference calculations',['cis','ucis','cisd','ucisd']]];
const fmt=x=>x.toLocaleString('en-US',{maximumFractionDigits:x<1?3:2,minimumFractionDigits:2});
const id=s=>document.getElementById(s);
const samples=data.reduce((sum,r)=>sum+2*r.pairs,0);
const error=Math.max(...data.map(r=>r.max_abs_error_ha));
id('summary').textContent=data.length+' matched calculations · '+samples+' fresh processes · one CPU thread. '+
 'Values are medians. Maximum energy difference across all runs was '+error.toExponential(2)+' hartree.';
function show(m){
 const [metric,caption,unit,info]=metrics[m];
 document.querySelectorAll('button').forEach((b,i)=>b.setAttribute('aria-pressed',m===i));
 id('guide').textContent=info+' Values in '+unit+'. Ratios above 1 favor Davidson–Liu.';
 id('rows').replaceChildren();
 for(const [group,keys] of groups){
  const rows=data.filter(r=>keys.includes(r.method)).sort((a,b)=>keys.indexOf(a.method)-keys.indexOf(b.method)
      ||a.dimension-b.dimension||a.roots-b.roots);
  if(!rows.length)continue;
  const title=document.createElement('th');title.colSpan=7;title.textContent=group;
  id('rows').insertRow().append(title);
  for(const r of rows){
   const tr=id('rows').insertRow();
   const cell=(value,cls='')=>{const td=tr.insertCell();td.className=cls;td.textContent=value;return td};
   const sub=['dvr','ir','vci'].includes(r.method)?'':r.size===4?'CO₂':r.method.startsWith('u')?'H₂O⁺':'H₂O';
   cell(labels[r.method]+(sub?' · '+sub+' · '+(r.angular_basis||'Cartesian'):''));cell(r.dimension);cell(r.roots);
   const a=r['dense_'+metric],b=r['dl_'+metric];
   for(const algo of ['dense','dl']){
    const td=cell(fmt(r[algo+'_'+metric]),algo);
    if(metric==='ms')td.title=fmt(r[algo+'_min_ms'])+' – '+fmt(r[algo+'_max_ms'])+' ms';
   }
   const plot=cell('','plot');
   for(const [value,cls] of [[a,'dense'],[b,'dl']]){
    const bar=document.createElement('i');bar.className=cls;
    bar.style.width=value/Math.max(a,b)*100+'%';plot.append(bar);
   }
   cell(fmt(a/b)+'×','last '+(a/b>1.05?'dl':a/b<.95?'dense':''));
  }
 }
}
metrics.forEach((v,i)=>{const b=document.createElement('button');b.textContent=v[1];b.onclick=()=>show(i);
 document.querySelector('nav').append(b)});
show(0);
</script></html>"""
link = ' &nbsp; · &nbsp; <a href="samples.jsonl">Individual runs (JSONL)</a>'
page = page.replace("SAMPLE_LINK", link if (folder/"samples.jsonl").is_file() else "")
payload = json.dumps(data, separators=(",",":")).replace("<", r"\u003c")
(folder/"index.html").write_text(page.replace("DATASET", payload), encoding="utf-8")
