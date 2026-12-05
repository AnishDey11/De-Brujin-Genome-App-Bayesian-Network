const $ = id => document.getElementById(id);
let latest = null;
const sampleReads = ['ATGCG','TGCGT','GCGTA','CGTAC','GTACG','TACGA','ACGAT','CGATG','GATGC','ATGCC'];
function setReads(reads){$('reads').value=reads.join('\n');updateCount()}
function updateCount(){$('read-count').textContent=$('reads').value.split(/\n/).filter(x=>x.trim()).length+' reads'}
$('reads').addEventListener('input',updateCount);
$('sample-btn').addEventListener('click',()=>{setReads(sampleReads);$('k').value='3';$('error').value='0.01';$('error-box').classList.add('hidden')});
$('analyze-btn').addEventListener('click',runAnalysis);
setReads(sampleReads);

async function runAnalysis(){
  const button=$('analyze-btn'), errorBox=$('error-box'); errorBox.classList.add('hidden');
  const reads=$('reads').value.split(/\n|,|\s+/).map(x=>x.trim()).filter(Boolean);
  const payload={reads,k:Number($('k').value),error_probability:Number($('error').value),max_candidates:200};
  button.disabled=true;button.querySelector('span').textContent='Analyzing…';
  try{
    const response=await fetch('/api/analyze',{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(payload)});
    const data=await response.json();if(!response.ok)throw new Error(data.detail||'Analysis failed');
    latest=data;render(data);
  }catch(err){errorBox.textContent=err.message;errorBox.classList.remove('hidden')}
  finally{button.disabled=false;button.querySelector('span').textContent='Analyze genome'}
}
function render(data){
  $('metric-kmers').textContent=data.distinct_kmers;$('metric-nodes').textContent=data.nodes.length;$('metric-candidates').textContent=data.candidate_count;
  $('metric-posterior').textContent=data.best_candidate?data.best_candidate.posterior_percent.toFixed(1)+'%':'—';
  $('graph-summary').textContent=`${data.nodes.length} NODES · ${data.edges.length} DISTINCT EDGES · ${data.total_kmer_observations} EDGE COPIES`;
  drawGraph(data);
  const list=$('candidates');list.innerHTML='';
  if(!data.candidates.length){list.innerHTML='<div class="empty-row">No complete Eulerian path was found. Check read overlaps or change k.</div>'}
  data.candidates.forEach((c,i)=>{
    const row=document.createElement('div');row.className='candidate'+(i===0?' selected':'');row.tabIndex=0;
    row.innerHTML=`<div class="rank">#${String(c.rank).padStart(2,'0')}</div><div><div class="candidate-name"></div><div class="candidate-detail">${c.length} BASES · PRIOR ${(c.prior*100).toFixed(1)}%</div></div><div class="probability"><strong>${c.posterior_percent.toFixed(3)}%</strong><div class="bar"><i style="width:${Math.max(0,Math.min(100,c.posterior_percent))}%"></i></div></div>`;
    row.querySelector('.candidate-name').textContent=c.sequence;
    row.addEventListener('click',()=>{document.querySelectorAll('.candidate').forEach(x=>x.classList.remove('selected'));row.classList.add('selected');highlightPath(c.sequence,data)});
    list.appendChild(row);
  });
  if(data.best_candidate) highlightPath(data.best_candidate.sequence,data);
  if(data.best_candidate){$('winner-sequence').textContent=data.best_candidate.sequence;$('winner-meta').textContent=`Candidate #${data.best_candidate.rank} · ${data.best_candidate.length} nucleotides · evaluated against ${data.reads.length} reads`;$('winner-score').textContent=data.best_candidate.posterior_percent.toFixed(2)+'%'}
  else{$('winner-sequence').textContent='No valid reconstruction';$('winner-meta').textContent=data.path_info.reason||'No path';$('winner-score').textContent='—'}
  if(data.path_info.truncated){$('graph-summary').textContent+=' · CANDIDATE LIMIT REACHED'}
}
function drawGraph(data){
  const wrap=$('graph-wrap');wrap.innerHTML='';
  if(!data.nodes.length)return;
  const w=Math.max(wrap.clientWidth,500),h=350,cx=w/2,cy=h/2;
  const nodes=data.nodes;const pos={};
  // Arrange vertices around an ellipse; deterministic ordering keeps the layout stable.
  nodes.forEach((n,i)=>{const angle=-Math.PI/2+2*Math.PI*i/nodes.length;pos[n.id]={x:cx+Math.cos(angle)*Math.min(w*.37,300),y:cy+Math.sin(angle)*112}});
  const ns='http://www.w3.org/2000/svg';const svg=document.createElementNS(ns,'svg');svg.setAttribute('viewBox',`0 0 ${w} ${h}`);svg.setAttribute('role','img');svg.setAttribute('aria-label','Interactive directed De Bruijn graph');
  const defs=document.createElementNS(ns,'defs');const marker=document.createElementNS(ns,'marker');marker.setAttribute('id','arrow');marker.setAttribute('markerWidth','8');marker.setAttribute('markerHeight','8');marker.setAttribute('refX','6');marker.setAttribute('refY','3');marker.setAttribute('orient','auto');const arrow=document.createElementNS(ns,'path');arrow.setAttribute('d','M0,0 L0,6 L6,3 z');arrow.setAttribute('fill','#67c79b');marker.appendChild(arrow);defs.appendChild(marker);svg.appendChild(defs);
  const edgeEls=[];
  data.edges.forEach((e,idx)=>{
    const a=pos[e.source],b=pos[e.target];if(!a||!b)return;
    const path=document.createElementNS(ns,'path');let d;
    if(e.source===e.target){d=`M ${a.x-9} ${a.y-14} C ${a.x-48} ${a.y-70}, ${a.x+48} ${a.y-70}, ${a.x+9} ${a.y-14}`}
    else {const dx=b.x-a.x,dy=b.y-a.y;const len=Math.hypot(dx,dy)||1;const sx=a.x+dx/len*19,sy=a.y+dy/len*19,ex=b.x-dx/len*23,ey=b.y-dy/len*23;const bend=(idx%2?1:-1)*Math.min(24,Math.hypot(dx,dy)*.12);const mx=(sx+ex)/2-dy/len*bend,my=(sy+ey)/2+dx/len*bend;d=`M ${sx} ${sy} Q ${mx} ${my} ${ex} ${ey}`}
    path.setAttribute('d',d);path.setAttribute('fill','none');path.setAttribute('stroke','#58b88e');path.setAttribute('stroke-width',String(1.5+Math.min(e.count,5)*.9));path.setAttribute('opacity','.8');path.setAttribute('marker-end','url(#arrow)');path.dataset.mer=e.label;svg.appendChild(path);edgeEls.push(path);
    const text=document.createElementNS(ns,'text');const lx=(a.x+b.x)/2,ly=(a.y+b.y)/2+(idx%2?18:-12);text.setAttribute('x',lx);text.setAttribute('y',ly);text.setAttribute('text-anchor','middle');text.setAttribute('class','edge-label');text.textContent=e.label+(e.count>1?' ×'+e.count:'');svg.appendChild(text);
  });
  nodes.forEach(n=>{
    const p=pos[n.id];const g=document.createElementNS(ns,'g');g.setAttribute('class','graph-node');g.setAttribute('transform',`translate(${p.x},${p.y})`);g.dataset.node=n.id;
    const circle=document.createElementNS(ns,'circle');circle.setAttribute('r','18');circle.setAttribute('fill','#19342c');circle.setAttribute('stroke','#83d7ae');circle.setAttribute('stroke-width','1.5');g.appendChild(circle);
    const label=document.createElementNS(ns,'text');label.setAttribute('text-anchor','middle');label.setAttribute('dy','.35em');label.textContent=n.label;g.appendChild(label);
    const degree=document.createElementNS(ns,'text');degree.setAttribute('text-anchor','middle');degree.setAttribute('y','31');degree.setAttribute('class','degree-label');degree.textContent=`in ${n.in_degree} · out ${n.out_degree}`;g.appendChild(degree);
    makeDraggable(g);svg.appendChild(g);
  });
  const style=document.createElementNS(ns,'style');style.textContent='.edge-label{fill:#b8d9ca;font:10px "DM Mono",monospace;paint-order:stroke;stroke:#0b1418;stroke-width:4px;stroke-linejoin:round}.graph-node{cursor:grab}.graph-node:active{cursor:grabbing}.graph-node text{fill:#e0f4e9;font:11px "DM Mono",monospace;pointer-events:none}.graph-node .degree-label{fill:#829b91;font-size:8px}';svg.appendChild(style);wrap.appendChild(svg);wrap._svg=svg;wrap._data=data;
  function makeDraggable(g){let drag=false;g.addEventListener('pointerdown',e=>{drag=true;g.setPointerCapture(e.pointerId)});g.addEventListener('pointermove',e=>{if(!drag)return;const pt=svg.createSVGPoint();pt.x=e.clientX;pt.y=e.clientY;const p=pt.matrixTransform(svg.getScreenCTM().inverse());g.setAttribute('transform',`translate(${p.x},${p.y})`)});g.addEventListener('pointerup',()=>drag=false);g.addEventListener('pointercancel',()=>drag=false)}
}
function highlightPath(sequence,data){const wrap=$('graph-wrap');if(!wrap._svg)return;const kmers=new Set();for(let i=0;i<=sequence.length-data.k;i++)kmers.add(sequence.slice(i,i+data.k));wrap._svg.querySelectorAll('path[data-mer]').forEach(p=>{const active=kmers.has(p.dataset.mer);p.setAttribute('opacity',active?'1':'.18');p.setAttribute('stroke',active?'#e9b477':'#58b88e')})}
window.addEventListener('resize',()=>{if(latest)drawGraph(latest)});
