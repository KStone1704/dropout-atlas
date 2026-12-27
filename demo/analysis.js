'use strict'
// All controls are independent of the other workspaces until an explicit transfer.
let pollCut
const tunedLabel=()=>meta.tuned.branch==='P'&&meta.tuned.rule==='q'?'Weight > '+fmt(meta.tau):'Tuned '+choices[meta.tuned.branch].toLowerCase()
const tunedDescription=()=>({union:'color cuts or ',both:'color cuts and ',P:'',D:'color cuts'})[meta.tuned.branch]+(meta.tuned.branch==='D'?'':meta.tuned.rule==='q'?'integrated weight > '+fmt(meta.tau):'a peak in range')
const sampleNames=()=>({E:'Original union',F:tunedLabel(),E_intersection:'Color and peak',F_intersection:meta.tuned.rule==='q'?'Color and weight':'Tuned intersection'})
const sampleLabel=k=>sampleNames()[k]
const methodChoices=()=>Object.fromEntries(methodLabels.map((label,i)=>[i,label]))
const templateRules={mode:'Peak in range',q:'Integrated weight'}
const branchNames={union:'Union · either',P:'Template fit',D:'Color cuts',both:'Intersection',Donly:'Color only',Ponly:'Fit only'}
const rangeField=()=>context('window','F087 dropout',W[1].join(' ≤ z &lt; '))
function analysisBar(){
 if(page==='selection')return context('name','Simulation','Validation sample')+rangeField()+
   context('ref','Reference','Input redshift')+select('method','Explore template fits',methodLabels)+
   context('prior','Redshift prior','Flat')+select('quality','Photometry cuts',photLabels(false))
 const obs=s.domain==='real',otherMethods=!obs&&s.sample==='E'
 return select('domain','Data source',{sim:'Validation sample',real:'Synthetic sky'})+rangeField()+
  select('sample','Fixed sample · Flat Template average',sampleNames())+
  select('method','Inference method',otherMethods?methodChoices():{1:methodName(1)})+
  (obs?context('name','Evaluation','Input labels hidden'):context('ref','Reference','Input redshift'))
}
function configureSample(){
 s.name=s.domain==='real'?'expansion':'census'
 const q=s.sample.startsWith('F')
 Object.assign(s,meta.presets[1],q?meta.tuned:{})
 if(s.sample.endsWith('intersection'))s.branch='both'
 if((s.sample!=='E'||s.domain==='real')&&s.method!==1){
   s.method=1;notify('Only Template average has EM results for this sample.')
 }
}
function analysisSetting(k,v){
 clearTimeout(pollCut)
 s[k]=v
 if(page==='population'){
   configureSample()
   if(k!=='ref'){V.step=k==='width'?'end':null;V.bin=0}
 }
 refresh()
}
function transferSelection(){
 const v=newView('selection')
 v.s={...s,name:'census',quality:s.quality==='evidence'?'evidence':'clean',ref:'model'}
 views.selection=v;openPage('selection')
 notify('Copied the color cuts and fit settings.')
}
function useSample(){
 if(!V.data.sample)return
 const v=newView('population')
 Object.assign(v.s,{sample:V.data.sample,ref:s.ref})
 views.population=v;openPage('population')
}
async function analysis(token){
 if(page==='population')configureSample()
 const key=JSON.stringify(s)
 if(!V.data||V.key!==key){
   pending(true)
   const r=await api(page,s)
   if(token!==rev)return
   V.data=r;V.key=key
 }
 pending(false)
 if(page==='selection')drawSelection()
 else drawPopulation()
}
function choosePR(p){
 if(!p)return
 if(p.preset){
   s=V.s=presets('selection')
   if(p.preset==='F')Object.assign(s,meta.tuned)
 }else{
   s.branch=p.branch
   if(p.rule)s.rule=p.rule
   if(p.rule==='q')s.tau=p.tau
 }
 clearTimeout(pollCut)
 refresh()
}
function miniSelect(k,title,values){
 return `<label>${title}<select id="${k}" aria-label="${title}">${opts(values,s[k])}</select></label>`
}
const ruleText=()=>s.rule==='mode'?'peak':'weight > '+(+fmt(s.tau)===s.tau?fmt(s.tau):s.tau)
function describeRule(){
 const f=ruleText()
 return ({union:'Color or '+f,D:'Color cuts',P:s.rule==='q'?'Weight > '+s.tau:'Peak in range',both:'Color and '+f,Donly:'Color without '+f,Ponly:(s.rule==='mode'?'Peak':'Weight > '+s.tau)+' without color'})[s.branch]
}
function presetCurves(){
 const p=meta.presets[1]
 return s.method===1&&s.quality==='clean'&&['a','b0','b1','xmax','primary','secondary','veto','k'].every(k=>s[k]===p[k])
}
function drawSelection(){
 const a=V.data
 $('#selection').innerHTML=`<div class="panel graph">
   <div class="row"><div class="seg chartSwitch" aria-label="Selection view"><button data-graph="pr" aria-pressed="${!V.byMag}" class="${V.byMag?'':'on'}">Precision–recall</button><button data-graph="magnitude" aria-pressed="${!!V.byMag}" class="${V.byMag?'on':''}">By magnitude</button></div>
   ${V.byMag?'<button class="flat" id="magTable">Counts by bin ↗</button>':`
   <div class="seg" aria-label="Horizontal axis">${['recall','recovery'].map((x,j)=>`<button data-axis="${x}" class="${V.axis===x?'on':''}" aria-pressed="${V.axis===x}">${j?'All targets':'Detected targets'}</button>`).join('')}</div>`}</div>
   ${V.byMag?`<div class="keys" id="prKeys"><span style="color:#89baff">━ Detection</span><span class="good">▮ End-to-end recall</span><span style="color:var(--gold)">● Recall among detected</span><span class="hint">○ &lt;20 detected</span></div>`:`<div class="keys" id="prKeys"><span style="color:var(--purple)">● ${s.method===1?'Template fit':methodName(s.method)}</span><span class="good">◆ Union</span><span style="color:var(--gold)">▲ Color cuts</span>
   <label><input type="checkbox" id="intersection" ${V.both||s.branch==='both'?'checked':''}> Intersection</label></div>`}
   <div class="chart"><canvas id="prPlot" tabindex="0" aria-label="${V.byMag?'Detection and recall by intrinsic F106 magnitude. Use left and right arrows to inspect bins.':'Precision versus recall. Select a point or use the controls and counts table to compare rules.'}"></canvas></div>
   <div id="prHint" class="hint" aria-live="polite"></div>
   <div class="census"><div><small>Usable galaxies</small><b>${count(a.galaxies)}</b></div><div><small>Observations · ×${a.draws}</small><b>${count(a.total)}</b></div><div><small>Detected</small><b>${count(a.detected)}</b></div>
   <div ${tip('Of all target observations, '+pc(a.detTarget/a.target)+' meet the catalog detection proxy.')}><small>Detected targets / all</small><b>${count(a.detTarget)} / ${count(a.target)}</b></div></div>
   <p class="foot">Synthetic sample · Detection S/N ≥ ${meta.threshold} · Equal weight per draw</p>
  </div>
  <aside class="panel controls">
   <div class="row"><h2>F087 selection</h2><button class="flat" id="rates">Counts &amp; rates ↗</button></div>
   <div><div class="scopeTitle">Flat Template average · full simulation</div>
     <div class="rateGrid rateHead"><span>Presets</span><span ${tip('Fraction of selected observations inside the reference interval.')}>Precision</span><span ${tip('Among detected targets, the fraction selected.')}>Recall</span><span ${tip('Among all targets, including missed detections, the fraction selected.')}>End-to-end</span></div>
     ${['E','F'].map(k=>{
       const t=a.points[k]
       return `<button class="rateGrid" data-preset="${k}" style="--tone:${k==='E'?C.aqua:C.purple}" ${tip(k==='E'?'Use color cuts OR a peak in range. Restore the original signal and color settings.':'Apply the full-simulation F₂ choice with its fitted settings.')}>
        <span>${k==='E'?'◆':'●'} ${sampleLabel(k)}<small>${count(t.n)} selected</small></span><b>${pc(t.precision)}</b><b>${pc(t.recall)}</b><b>${pc(t.recovery)}</b></button>`
     }).join('')}
     <p class="explain">Union accepts color cuts or a peak in range. The alternative uses ${tunedDescription()}.</p>
   </div>
   <div class="operate">
     <div class="row"><h3>${s.method===1?'Explore a rule':'Method sensitivity'}</h3><button class="flat" id="editCuts">Color &amp; signal cuts ↗</button></div>
     <div class="dual">${miniSelect('branch','Select by',branchNames)}${miniSelect('rule','Template criterion',templateRules)}</div>
     <div id="slider">${rule('tau')}</div>
     <div class="row"><div id="ruleNow"></div><button class="flat" id="tuning">F₂ tuning ↗</button></div>
     <div id="activeResults" aria-live="polite"></div>
   </div>
   <div class="bottom"><span id="transferHint" class="hint"></span><button class="primary" id="toPop">Use in Population →</button></div>
  </aside>`
 for(const a of $$('[data-preset]'))a.onclick=()=>choosePR({preset:a.dataset.preset})
 for(const a of $$('[data-axis]'))a.onclick=()=>{V.axis=a.dataset.axis;drawSelection()}
 for(const b of $$('[data-graph]'))b.onclick=()=>{V.byMag=b.dataset.graph==='magnitude';drawSelection()}
 if(V.byMag)$('#magTable').onclick=magnitudeDetails
 else $('#intersection').onchange=e=>{V.both=e.target.checked;paintPR()}
 for(const a of $$('#selection select'))a.onchange=()=>analysisSetting(a.id,a.value)
 $('#rates').onclick=rateInfo
 $('#editCuts').onclick=editCuts
 $('#tuning').onclick=tuning
 $('#toPop').onclick=useSample
 rules($('#slider'),(_,v)=>{
   s.tau=v;s.rule='q';$('#selection #rule').value='q'
   if(s.branch==='D'){s.branch='P';$('#branch').value='P'}
   updateSelection(true)
   clearTimeout(pollCut)
   const token=++rev,key=JSON.stringify(s)
   pollCut=setTimeout(async()=>{
     try{
       const result=await api('selection',s)
       if(token!==rev)return
       V.data=result;V.key=key;updateSelection(false)
     }catch(e){if(token===rev)failure(e)}
   },45)
 })
 updateSelection(false)
}
function updateSelection(waiting){
 const a=V.data,t=a.rows[s.branch],sample=a.sample
 $('#toPop').disabled=waiting||!sample
 $('#transferHint').textContent=waiting?'Updating…':sample?'Fixed list · '+sampleLabel(sample):'Population uses preset samples'
 $('#ruleNow').textContent=describeRule()
 $('#activeResults').innerHTML=waiting?'<p class="hint">Updating selection…</p>':`<div class="activeRates">
  <div><small>Precision</small><b>${pc(t.precision)}</b></div>
  <div><small>Recall · detected</small><b>${pc(t.recall)}</b></div>
  <div><small>End-to-end recall</small><b>${pc(t.recovery)}</b></div></div>
  <p class="explain"><strong>${count(t.n)} selected</strong> observations · ${count(t.hits)} targets · ${count(t.ids)} galaxies</p>`
 $('#rates').disabled=waiting
 for(const b of $$('#selection [data-graph],#selection [data-axis],#magTable'))b.disabled=waiting
 $('#prPlot').style.pointerEvents=waiting?'none':'auto'
 $('#slider').classList.toggle('muted',s.rule==='mode'||s.branch==='D')
 $('#slider label').textContent=s.rule==='mode'||s.branch==='D'?'Try weight >':'Weight >'
 $('#slider label').dataset.tip='Moving this threshold switches to integrated weight. When Color cuts is active, it switches to Template fit.'
 $('#selection #rule').disabled=s.branch==='D'
 for(const a of $$('[data-preset]'))a.setAttribute('aria-pressed',String(!waiting&&a.dataset.preset===sample&&s.method===1&&s.quality==='clean'&&
   (sample==='E'?s.branch==='union'&&s.rule==='mode':Object.keys(meta.tuned).every(key=>s[key]===meta.tuned[key]))))
 if(!waiting)paintPR()
 else $('#prHint').textContent='Updating operating point…'
}
function editCuts(){
 const q={...s},keys=['b0','xmax','a','b1','primary','secondary','veto','k']
 modal('F087 color and signal cuts',`<p>Both red bands must pass their S/N limits. The flux floor affects only the F087 − F106 color. A template selection used alone ignores the color settings.</p>
 <div id="cutSettings">${keys.map(k=>rule(k,q)).join('')}</div>
 <div class="row"><button id="defaults">Restore color cuts</button><button class="primary" id="accept">Apply cuts</button></div>`)
 rules($('#inside'),(key,n)=>q[key]=n,q)
 $('#defaults').onclick=()=>{for(const k of keys)s[k]=meta.presets[1][k];closeModal();refresh()}
 $('#accept').onclick=()=>{Object.assign(s,q);closeModal();refresh()}
}
function rateInfo(){
 const a=V.data,t=a.rows[s.branch]
 modal('Selection counts and rates',`<p>${methodName(s.method)} · Flat · ${ruleText()} · ${refLabels[s.ref]}<br>Each of the four observations per galaxy weighs ${a.weight}. Equal weights cancel in every rate.</p>
 ${table(['Selection','Selected','Galaxies','Hits','Precision','Recall','End to end'],Object.entries(a.rows).map(([k,r])=>[k===s.branch?`<b class="good">${choices[k]}</b>`:choices[k],count(r.n),count(r.ids),count(r.hits),pc(r.precision),pc(r.recall),pc(r.recovery)]))}
 <p>Hits are selected target observations. Precision divides hits by selected observations. Recall divides by the ${count(a.detTarget)} detected targets. End-to-end recall divides by all ${count(a.target)} targets. Detection recovers ${pc(a.detTarget/a.target)} of target observations.</p>
 <p>${describeRule()} includes ${count(t.hitIDs)} distinct target galaxies. ${count(t.low)} selected observations have z ≤ 2.5. In total ${count(t.outside)} lie outside the target interval. Fit only excludes all color passers.</p>
 <details><summary>All four windows · baseline</summary><p>Flat Template average, original color or peak selection. Other windows have no tuning. The same four observations per source enter each test. Small target counts make high-redshift rates unstable.</p>${table(['Band','Detected / targets','Hits','Precision','Recall','End to end'],a.windows.map(r=>[r.window,count(r.det)+' / '+count(r.targets),count(r.hits),pc(r.precision),pc(r.recall),pc(r.recovery)]))}</details>
 <details><summary>Current color requirements</summary>${colorGuide()}</details>`)
}
function tuning(){
 const a=V.data.points
 modal('How the selection rule was chosen',`<p>On the full simulation using generating redshifts, the search compared 19 integrated weights under Flat Template average. The highest F₂ among these thresholds used ${tunedDescription()}. The search tested thresholds from 0.05 to 0.95 in steps of 0.05. The threshold depends on the model and sample.</p>
 <p>F₂ = 5 × hits / (4 × detected targets + selected observations). It puts more emphasis on recall than precision.</p>
 ${a.CV?table(['Input redshift','Precision','Recall','F₂'],[['Original union',a.E],[sampleLabel('F'),a.F],['Held-out tuning procedure',a.CV]].map(([name,t])=>[name,pc(t.precision),pc(t.recall),fmt(t.f2,3)])):'<p>Choose Input redshift to compare against grouped validation.</p>'}
 <p>Five folds grouped by galaxy ID keep the four observations of a galaxy together. Each training set chooses its own rule. Pooled held-out results evaluate this procedure. The two presets and all points in the chart use the full simulation.</p>
 <p class="guideCaution">A high integrated weight can coincide with a poor fit. The score is uncalibrated. The threshold can vary with the simulated sample and the template library.</p>`)
}

function chartText(c,w){
 const px=w>980?17:w>730?15:w>560?14:12
 c.font=px+'px -apple-system, BlinkMacSystemFont, Arial, sans-serif'
 return px
}
function magnitudeDetails(){
 const m=V.data.mag
 modal('Detection and recovery by magnitude',`<p>F106 is the first filter redward of the dropout. Bins use noiseless total model AB magnitude before aperture losses. Larger magnitudes are fainter. Counts are simulated observations. Uncertainties across draws of the same galaxy are correlated.</p>
 ${table(['F106','Targets','Detected','Hits','Detection','Recall','End to end'],m.filter(r=>r.targets).map(r=>[esc(r.label),count(r.targets),count(r.detected),count(r.hits),pc(r.detection,1),pc(r.recall,1),pc(r.recovery,1)]))}
 <p>Detection divides detected targets by all targets. Recall divides selected targets by detected targets. Their product gives end-to-end recall. A blue line marks total detection. Teal shows the selected subset. Hollow circles label hits / detected targets where fewer than 20 detections make recall unstable. These bins are left unconnected. A dash means the denominator is zero.</p>
 <p class="guideCaution">A sparse image test informed the proxy for isolated sources in deep coverage. These bins do not measure survey completeness in crowded or shallow regions.</p>`)
}
function paintMagnitude(){
 const el=$('#prPlot'),f=el&&canvas(el);if(!f)return
 const {c,w,h,line,text,dot}=f,px=chartText(c,w)
 const a=V.data.mag.slice(0,8),L=px*4.2,R=w-px,T=px,U=h-px*3.6
 const dx=(R-L)/8,X=i=>L+dx*(i+.5),Y=x=>U-x*(U-T)
 V.magIndex=clamp(V.magIndex??2,0,7)
 const j=V.magIndex,r=a[j]
 c.fillStyle='#95b4e110';c.fillRect(X(j)-dx/2,T,dx,U-T)
 for(let k=0;k<=5;k++){
   line(L,Y(k/5),R,Y(k/5));text(k*20+'%',L-9,Y(k/5),C.muted,'right')
 }
 for(let i=0;i<a.length;i++){
   const row=a[i],x=X(i)
   if(i>0)text(String(26+.5*(i-1)),x-dx/2,U+px*1.12)
   if(!row.targets)continue
   const bottom=Y(0),top=Y(row.detection),bar=dx*.62
   c.fillStyle='#89baff55';c.fillRect(x-bar/2,top,bar,bottom-top)
   line(x-bar/2,top,x+bar/2,top,'#89baff',2.5)
   c.fillStyle=C.aqua;c.fillRect(x-bar/2,Y(row.recovery),bar,bottom-Y(row.recovery))
   if(row.hits>0&&row.recovery<.01)line(x-bar/2,Y(row.recovery),x+bar/2,Y(row.recovery),C.aqua,1)
   if(ok(row.recall)){
     if(i&&row.detected>=20&&a[i-1].detected>=20&&ok(a[i-1].recall))line(X(i-1),Y(a[i-1].recall),x,Y(row.recall),C.gold,2.3,[5,5])
     dot(x,Y(row.recall),i===j?6:4,row.detected<20?'#10202e':C.gold,row.detected<20?C.gold:'#10202e',1.9)
     if(row.detected<20)text(row.hits+'/'+row.detected,x,Y(row.recall)+(row.recall>.85?1.65:-1.42)*px,C.gold)
   }
 }
 text('Input F106 magnitude (AB)   ·   fainter →',(L+R)/2,h-px*.62,C.fg)
 $('#prHint').innerHTML=`<strong>F106 ${esc(r.label)}</strong> · <span style="color:#a9ceff">${r.detected}/${r.targets} detected (${pc(r.detection,1)})</span> · <span style="color:var(--gold)">${r.hits}/${r.detected} selected (${pc(r.recall,1)})</span> · <span class="good">${pc(r.recovery,1)} end to end</span>`
 const set=i=>{V.magIndex=clamp(i,0,7);paintMagnitude()}
 el.onpointermove=e=>{if(!busy)set(Math.floor((e.clientX-el.getBoundingClientRect().left-L)/dx))}
 el.onkeydown=e=>{if(['ArrowLeft','ArrowRight'].includes(e.key)){e.preventDefault();set(j+(e.key==='ArrowLeft'?-1:1))}}
 el.onclick=magnitudeDetails
}

function paintPR(){
 if(V.byMag)return paintMagnitude()
 const el=$('#prPlot'),f=el&&canvas(el);if(!f)return
 const {c,w,h,line,text,dot}=f,px=chartText(c,w),a=V.data,axis=V.axis
 const k=axis==='recall'?1:a.detTarget/a.target
 const L=px*4.4,R=w-px*1.7,T=px,U=h-px*3.3
 const both=$('#intersection').checked
 const tracks=[['P',C.purple],['union',C.aqua],...(both?[['both','#89baff']]:[])]
 const points=a.curves.filter(p=>tracks.some(t=>t[0]===p.branch)&&ok(p.precision))
 const active=a.rows[s.branch],pins=presetCurves()?[a.points.E,a.points.F]:[]
 const maxY=Math.min(1,Math.ceil((.05+Math.max(.35,...[...points,...pins,active,a.rows.D].map(p=>p.precision||0)))*10)/10)
 const X=x=>L+(R-L)*x/k,Y=y=>U-(U-T)*y/maxY
 const dx=axis==='recall'?(w>640?.1:.2):(k>.14?(w>640?.02:.04):(w>640?.01:.02))
 for(let j=0;j*dx<=k+1e-12;j++){
   const x=j*dx;line(X(x),T,X(x),U);text(pc(x,0),X(x),U+px*1.12)
 }
 for(let i=0;i<=Math.round(10*maxY);i+=h<320?2:1){
   line(L,Y(i/10),R,Y(i/10));text(i*10+'%',L-9,Y(i/10),C.muted,'right')
 }
 text(axis==='recall'?'Recall among detected targets':'End-to-end recall among all targets',(L+R)/2,h-px*.55,C.fg)
 c.save();c.translate(px*.57,(T+U)/2);c.rotate(-Math.PI/2);text('Precision',0,0,C.fg);c.restore()
 const marks=[]
 function mark(p,col,kind,size,solid=true){
   if(!ok(p.precision))return
   const x=X(p[axis]),y=Y(p.precision)
   c.save();c.translate(x,y);c.beginPath()
   if(kind==='D'){c.moveTo(0,-size);c.lineTo(-size,size*.8);c.lineTo(size,size*.8);c.closePath()}
   else if(kind==='union'){c.rotate(Math.PI/4);c.rect(-size*.78,-size*.78,size*1.56,size*1.56)}
   else if(kind==='both')c.rect(-size,-size,size*2,size*2)
   else c.arc(0,0,size,0,Math.PI*2)
   c.strokeStyle=col;c.lineWidth=2;c.fillStyle=solid?col:'#101b2a';c.fill();c.stroke();c.restore()
   marks.push({p,x,y})
 }
 for(const [branch,col] of tracks){
   const path=points.filter(p=>p.branch===branch&&p.rule==='q')
   for(let j=1;j<path.length;j++){
     const u=path[j-1],v=path[j]
     line(X(u[axis]),Y(u.precision),X(v[axis]),Y(v.precision),col+'cd',2.2)
   }
   for(const p of path)mark(p,col,branch,3.3)
   const mode=points.find(p=>p.branch===branch&&p.rule==='mode')
   if(mode)mark(mode,col,branch,5.3,false)
 }
 mark({...a.rows.D,branch:'D'},C.gold,'D',7)
 if(ok(active.precision)){
   const x=X(active[axis]),y=Y(active.precision)
   line(x,U,x,y,C.fg+'7a',1,[3,5]);line(L,y,x,y,C.fg+'7a',1,[3,5])
   dot(x,y,11,'#132031aa','#ffffff',2.5)
   mark({...active,branch:s.branch,rule:s.rule,tau:s.tau},C.fg,s.branch,3.5)
 }
 const used=[]
 if(pins.length)for(const [name,branch,col,dir] of [['E','union',C.aqua,1],['F',meta.tuned.branch,C.purple,-1]]){
   const p=a.points[name],x=X(p[axis]),y=Y(p.precision)
   mark({...p,preset:name},col,branch,6,name!=='E')
   c.save()
   c.font='600 '+(w<520?11:px)+'px -apple-system, Arial, sans-serif'
   const label=sampleLabel(name),ww=c.measureText(label).width+16,hh=px*1.95
   const prefer=name==='E'?-1:1
   const side=prefer<0?(x-ww-35<L?1:-1):(x+ww+35>R?-1:1)
   const lx=clamp(x+(side>0?32:-32-ww),L+1,R-ww)
   let ly=clamp(y+dir*px*2.5-hh/2,T,U-hh)
   if(used.some(r=>Math.abs(r.ly-ly)<hh+4&&Math.abs(r.lx-lx)<ww+6))ly=clamp(ly-dir*hh*1.6,T,U-hh)
   used.push({lx,ly})
   line(x+side*9,y+dir*6,lx+(side<0?ww:0),ly+hh/2,col,1.4)
   c.fillStyle='#0a1624';c.fillRect(lx,ly,ww,hh)
   c.strokeStyle=col+'aa';c.lineWidth=1;c.strokeRect(lx,ly,ww,hh)
   text(label,lx+ww/2,ly+hh/2,col)
   c.restore()
   marks.push({p:{...p,preset:name},x:lx+ww/2,y:ly+hh/2,ww,hh})
 }
 function nearest(e){
   const r=el.getBoundingClientRect(),x=e.clientX-r.left,y=e.clientY-r.top
   let hit,d=11
   for(const m of marks){
     if(m.ww&&Math.abs(m.x-x)<=m.ww/2&&Math.abs(m.y-y)<=m.hh/2)return m.p
     const q=Math.hypot(m.x-x,m.y-y)
     if(q<=d){hit=m.p;d=q}
   }
   return hit
 }
 function hint(p){
   const t=p?.preset?sampleLabel(p.preset)+' · Template average':p?choices[p.branch]+(p.branch==='D'?'':p.rule==='mode'?' · peak':' · weight > '+fmt(p.tau)):''
   $('#prHint').textContent=p?t+'  ·  Precision '+pc(p.precision)+'  ·  Recall '+pc(p.recall)+'  ·  End to end '+pc(p.recovery):
     (pins.length?'Select a point. ':'Current cuts · ')+ 'Lines vary the weight cut from 0.05 to 0.95. Open symbols use the peak.'
 }
 hint()
 el.onpointermove=e=>{const p=nearest(e);el.style.cursor=p?'pointer':'crosshair';hint(p)}
 el.onpointerleave=()=>hint()
 el.onclick=e=>choosePR(nearest(e))
}
function drawPopulation(){
 const a=V.data,sim=!!a.ref
 if(V.step==='end')V.step=a.steps
 if(V.step===null)V.step=0
 V.step=clamp(V.step,0,a.steps)
 $('#population').innerHTML=`<div class="panel graph">
   <div class="row"><h2>Redshift distribution <i>N</i>(<i>z</i>)</h2><span class="subtitle">Evaluation bins · Δz = 0.25</span></div>
   <div class="keys">${sim?'<span class="referenceKey">▮ Reference</span>':''}<span class="ix-purple">┄ Flat prior</span><span class="good" id="emKey"></span></div>
   <div class="chart"><canvas id="nzPlot" tabindex="0" aria-label="Fraction of the selected sample in each redshift bin. Use arrow keys to inspect bins."></canvas></div>
   <div class="binDetail" id="bin"></div>
   <div class="timeline">
    <div class="row"><h3 id="iteration"></h3>
     <div class="line steps">${[0,1,5,a.steps].map(i=>`<button data-iteration="${i}">${i===0?'Flat':i===a.steps?'Final · '+i:'Step '+i}</button>`).join('')}</div></div>
    <input id="step" type="range" min="0" max="${a.steps}" step="1" aria-label="EM iteration" value="${V.step}">
    <div class="row foot"><span>Fixed <b>${count(a.n)}</b> ${sim?'observations':'sources'} · Only the prior changes</span><button id="learn" class="flat">How EM works ↗</button></div>
   </div>
  </div>
  <aside class="panel controls">
   <div class="sampleBlock"><div class="row"><h2>${sampleLabel(s.sample)}</h2><button class="flat" id="inspectSample">Sample details ↗</button></div>
     <div class="sampleLine"><strong>${count(a.n)}</strong> ${sim?'observations · '+count(a.ids)+' galaxies':'fitted field sources'} · Fixed</div>
     <div class="hint">${a.missing?count(a.n+a.missing)+' selected · '+a.missing+' without fits omitted<br>':''}Prior learned from ${count(a.parent)} eligible ${sim?'simulated detections':'field sources'}</div>
   </div>
   <div id="readout"></div>
   <div class="compareWidths"><div class="row"><h3>EM learning width</h3><span class="hint">Show final estimates</span></div>
    <div id="widths">${meta.widths.map(w=>{
      const t=a.paths[w]
      return `<button data-width="${w}" aria-pressed="${s.width===w}" ${tip('Use this width for the prior and view its final step. The evaluation bins and selected sample stay fixed.')}>
       <b>Δz ${fmt(w/1000)}</b><span>${sim?'KL '+fmt(t.kl,3):'Low z '+pc(t.tail,1)}</span>${!t.converged?'<small class="warn">Step limit</small>':''}</button>`
    }).join('')}</div>
   </div>
   <div id="track"><div class="row"><h3>EM steps <small>· log scale</small></h3><button class="flat" id="diagnostics">Prior &amp; fit ↗</button></div>
    <div class="chart mini"><canvas id="trend" aria-label="Parent objective gain and selected-sample agreement over EM steps"></canvas></div>
   </div>
   <p class="foot" id="interpret"></p>
  </aside>`
 $('#step').oninput=e=>setStep(+e.target.value)
 for(const a of $$('[data-iteration]'))a.onclick=()=>setStep(+a.dataset.iteration)
 for(const a of $$('[data-width]'))a.onclick=()=>analysisSetting('width',+a.dataset.width)
 $('#learn').onclick=()=>showGuide('prior')
 $('#inspectSample').onclick=sampleDetails
 $('#diagnostics').onclick=priorDetails
 const plot=$('#nzPlot')
 plot.onkeydown=e=>{
   if(!['ArrowLeft','ArrowRight','Home','End'].includes(e.key))return
   e.preventDefault()
   V.bin=clamp(e.key==='Home'?0:e.key==='End'?59:V.bin+(e.key==='ArrowLeft'?-1:1),0,59);drawBins()
 }
 plot.onpointermove=plot.onclick=e=>{
   const g=plot.bins
   if(!g)return
   const i=clamp(Math.floor((e.clientX-plot.getBoundingClientRect().left-g.L)/g.dx),0,59)
   if(i!==V.bin){V.bin=i;drawBins()}
 }
 setStep(V.step)
}
function setStep(t){
 V.step=t
 const a=V.data,ref=a.ref,m=a.metrics,final=t===a.steps
 $('#step').value=t;fill($('#step'))
 $('#iteration').textContent=t===0?'Step 0 · Flat prior':'EM step '+t+' of '+a.steps
 $('#emKey').textContent=t===0?'EM starts at Flat':'━ EM · Δz '+fmt(s.width/1000)+' · '+(final?'final':'step '+t)
 for(const b of $$('[data-iteration]')){
   b.classList.toggle('on',t===+b.dataset.iteration)
   b.setAttribute('aria-pressed',String(t===+b.dataset.iteration))
 }
 const label=t===0?'Step 0':final?'Final EM':'EM '+t
 function metric(name,key,format,description){
   return `<div class="massRow" ${tip(description)}><span>${name}</span>${ref?`<strong>${ref[key]!=null?format(ref[key]):'—'}</strong>`:''}<strong class="ix-purple">${format(m[key][0])}</strong><strong class="good">${format(m[key][t])}</strong></div>`
 }
 $('#readout').className=ref?'':'noRef'
 $('#readout').innerHTML=`<div class="massRow heading"><span>Selected sample</span>${ref?'<span>Reference</span>':''}<span class="ix-purple">Flat</span><span class="good">${label}</span></div>
  ${metric('Low z ≤ 2.5','tail',pc,'Fraction at z ≤ 2.5. Other out-of-range sources also contribute to contamination.')}
  ${metric('First bin < 0.25','first',pc,'Fraction of the fixed sample in the first evaluation bin.')}
  ${ref?metric('KL · nats','kl',v=>fmt(v,3),'KL from the selected reference to the stack. Lower is closer.'):metric('In target range','target',pc,'Integrated model support. Field labels are hidden.')}`
 $('#interpret').textContent=!ref?'The field hides input redshifts in this view. The stack is model-dependent and cannot establish purity.':
  (m.kl[a.steps]>m.kl[0]&&a.objective[a.steps]>a.objective[0]?'The parent fit improves while the final stack has higher KL than Flat.':
  t===0?'EM starts flat. Lower KL means closer agreement with the selected reference.':
   'EM fits the parent. The selected low-z fraction is '+fmt(Math.abs(m.tail[t]-ref.tail)*100)+' percentage points '+(m.tail[t]>ref.tail?'above':'below')+' the reference.')
 if(!a.converged&&final)$('#interpret').textContent='Reached the step limit. This final estimate has not met the convergence tolerance.'
 plotPath()
}
function plotPath(){if($('#nzPlot')){drawBins();drawHistory()}}


function drawBins(){
 const el=$('#nzPlot'),f=canvas(el);if(!f)return
 const {c,w,h,line,text}=f,a=V.data,t=V.step,r=a.ref?.mass,u=a.mass[0],v=a.mass[t]
 const px=chartText(c,w),L=px*4.1,R=w-1.3*px,T=px*1.9,U=h-px*3.2,dx=(R-L)/60
 el.bins={L,dx}
 const ceiling=Math.max(...(r||[]),...a.mass.map(row=>Math.max(...row)))
 const step=ceiling<.12?.03:ceiling<=.25?.05:.1
 const max=step*Math.ceil(ceiling/step)
 const X=i=>L+dx*i,Y=p=>U-(U-T)*p/max
 const i=V.bin
 c.fillStyle='#9cbeff0c';c.fillRect(L,T,10*dx,U-T)
 c.fillStyle='#5ce8d114';c.fillRect(X(W[1][0]*4),T,(W[1][1]-W[1][0])*4*dx,U-T)
 text('Low z',X(5),px*.65,'#b6c9e3')
 text('F087 target',X((W[1][0]+W[1][1])*2),px*.65,C.aqua)
 for(let j=0;j<=Math.round(max/step);j++){
   line(L,Y(j*step),R,Y(j*step));text(pc(j*step,0),L-8,Y(j*step),C.muted,'right')
 }
 for(let j=0;j<=15;j+=w>560?1:3){
   const x=X(4*j);line(x,T,x,U,'#213245',1);text(j,x,U+px*1.1)
 }
 text('Redshift z',(L+R)/2,h-px*.6,C.fg)
 c.save();c.translate(px*.55,(T+U)/2);c.rotate(-Math.PI/2);text('Fraction per bin',0,0,C.fg);c.restore()
 for(const j of [10,W[1][0]*4,W[1][1]*4])line(X(j),T,X(j),U,j===10?'#95b3d980':'#60e4cf66',1,[4,4])
 if(r)for(let j=0;j<60;j++){
   c.fillStyle='#b6ccea75';c.fillRect(X(j)+1,Y(r[j]),Math.max(1,dx-2),U-Y(r[j]))
   if(r[j])line(X(j)+1,Y(r[j]),X(j+1)-1,Y(r[j]),'#e5efff',1.5)
 }
 function stairs(arr,color,dash,fill){
   c.beginPath();c.moveTo(L,U)
   for(let j=0;j<60;j++){c.lineTo(X(j),Y(arr[j]));c.lineTo(X(j+1),Y(arr[j]))}
   c.lineTo(R,U)
   if(fill){c.fillStyle=fill;c.fill()}
   c.setLineDash(dash);c.lineWidth=w>880?3:2.4;c.strokeStyle=color;c.stroke();c.setLineDash([])
 }
 stairs(u,C.purple,t?[7,5]:[],null)
 if(t)stairs(v,C.aqua,[],'#60e4cf0d')
 c.fillStyle='#ffffff0a';c.fillRect(X(i),T,dx,U-T)
 c.strokeStyle='#d7ecff99';c.lineWidth=1;c.strokeRect(X(i),T,dx,U-T)
 $('#bin').innerHTML=`<b>${fmt(i*.25)} ≤ z ${i===59?'≤':'&lt;'} ${fmt((i+1)*.25)}</b>${r?`<span>Reference ${pc(r[i])}</span>`:''}<span class="ix-purple">Flat ${pc(u[i])}</span><span class="good">${t?'EM':'Step 0'} ${pc(v[i])}</span>`
}
function drawHistory(){
 const f=canvas($('#trend'));if(!f)return
 const {c,w,h,line,text,dot}=f,a=V.data,t=V.step
 const px=w>520?15:w>390?13:12
 c.font=px+'px -apple-system, Arial, sans-serif'
 const panel=(offset,values,name,col,fmtVal)=>{
   const pw=w/2,L=offset+px*3.15,R=offset+pw-10,T=px*2.25,U=h-px*1.65
   const hi=Math.max(...values),lo=Math.min(...values)
   const X=j=>L+(R-L)*Math.log1p(j)/Math.log1p(a.steps),Y=u=>U-(U-T)*(u-lo)/(hi-lo||1)
   text(name,offset+3,px*.66,col,'left')
   text(fmtVal(values[t]),R,px*.66,C.fg,'right')
   for(const y of [T,U,(T+U)/2])line(L,y,R,y)
   const scale=x=>name==='Low z'?pc(x,0):fmt(x,x>9?1:2)
   text(scale(hi),L-5,T,C.muted,'right');text(scale(lo),L-5,U,C.muted,'right')
   for(let j=1;j<values.length;j++)line(X(j-1),Y(values[j-1]),X(j),Y(values[j]),col,2)
   line(X(t),T,X(t),U,C.muted,1,[3,3]);dot(X(t),Y(values[t]),4.1,col,'#091321')
   for(const j of [0,1,5,a.steps])text(j,X(j),h-px*.5)
 }
 const gain=a.objective.map(v=>(v-a.objective[0])/a.parentWeight)
 panel(0,gain,'Parent Δ log L',C.gold,x=>sign(x,3))
 line(w/2,2,w/2,h-3,C.grid)
 if(a.ref)panel(w/2,a.metrics.kl,'Sample KL',C.aqua,x=>fmt(x,3))
 else panel(w/2,a.metrics.tail,'Low z',C.aqua,x=>pc(x,1))
 $('#trend').onclick=e=>{
   const x=e.clientX-e.currentTarget.getBoundingClientRect().left
   setStep(clamp(Math.round(Math.expm1((x%(w/2)-px*3.15)/(w/2-10-px*3.15)*Math.log1p(a.steps))),0,a.steps))
 }
 $('#trend').dataset.tip='Parent Δ log L is the increase in the weighted log objective per unit weight since Flat. Each plot has its own vertical range. Log(step + 1) spacing expands the early steps. Click to inspect a step.'
}
function sampleDetails(){
 const a=V.data,t=V.step,m=a.metrics
 const entries=[['Mean z','mean',v=>fmt(v,3)],['Low z ≤ 2.5','tail',pc],['F087 range','target',pc],['First bin','first',pc]]
 const rule=s.sample==='E'?'color cuts or a peak in range':s.sample==='F'?tunedDescription():s.sample==='E_intersection'?'color cuts and a peak in range':'color cuts and integrated weight above '+fmt(meta.tau)
 modal('Fixed sample · '+sampleLabel(s.sample),`<p>Flat Template average selects by ${rule}. ${count(a.n)} ${a.ref?'observations from '+count(a.ids)+' galaxies':'field sources with fits'} stay fixed at every iteration. Inference uses ${methodName(s.method)}. ${a.ref?'Each observation has weight ¼. Reference values use the '+refLabels[s.ref].toLowerCase()+'.':'The detector veto applies. Only synthetic field sources train this prior.'}</p>
  ${table(['Statistic',...(a.ref?['Reference']:[]),'Flat','Step '+t,...(a.ref?['Step − ref.']:[])],entries.map(([label,k,format])=>[label,...(a.ref?[format(a.ref[k])]:[]),format(m[k][0]),format(m[k][t]),...(a.ref?[k==='mean'?sign(m[k][t]-a.ref[k],3):sign(100*(m[k][t]-a.ref[k]))+' pp']:[])]))}
  ${a.ref?'<p class="hint">Fraction differences use percentage points (pp). The target fraction integrates the exact interval. It cannot be read off whole bins alone.</p>':''}
  <details><summary>Original color cuts</summary>${colorGuide()}</details>
  ${a.ref?simulationGuide():fieldGuide()}`)
}
function priorDetails(){
 const a=V.data,t=V.step
 modal('Prior and objective · step '+t,`<p>Learn from ${count(a.parent)} ${a.ref?'simulated detections from '+count(a.parentIDs)+' galaxies':'synthetic field sources'}. The selected stack contains ${count(a.n)} of these. Each history uses log(step + 1) spacing. The parent Δ log L chart subtracts the Flat objective and divides by total parent weight.</p>
 ${table(['Step','Parent objective','L1 change',...(a.ref?['KL · nats','Cross-entropy']:[])],[...new Set([0,1,5,t,a.steps])].sort((i,j)=>i-j).map(j=>[j,fmt(a.objective[j],4),j?a.l1[j].toExponential(3):'—',...(a.ref?[fmt(a.metrics.kl[j],5),fmt(a.metrics.ce[j],5)]:[])]))}
 <p>${a.converged?'Reached the numerical stopping tolerance':'Reached the update limit'} at step ${a.steps}. This concerns the parent fit. It cannot establish the accuracy of the selected distribution. A better fit to the detected parent can coexist with larger errors in the selected sample.</p>
 <details><summary>Parent prior mass by learning bin</summary>${table(['Lower z','Upper z','Flat','Step '+t],a.pi[t].map((v,i)=>[fmt(a.edges[i]),fmt(a.edges[i+1]),pc(a.pi[0][i]),pc(v,4)]))}</details>
 ${priorGuide()}`)
}
