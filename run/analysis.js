'use strict';
// Selection uses detected-event weights. Missed targets remain in the recovery denominator.
function measure(q,a=V.events,keys=Object.keys(choices)){
 const [lo,hi]=W[q.b],r={}
 for(const k of keys)r[k]={n:0,hits:0,total:0,covered:0}
 for(let j=0;j<a.ids.length;j++){
   if(!a.keep[j])continue
   const x=colorVote(a,j,q),y=fitVote(a,j,q)
   if(!x&&!y)continue
   const z=a.z[j],w=a.w[j],hit=z!=null&&z>=lo&&z<hi
   const votes={union:x||y,D:x,P:y,both:x&&y,Donly:x&&!y,Ponly:y&&!x,matched:y&&a.sn[j]}
   for(const k of keys)if(votes[k]){
    const v=r[k];v.n++
    if(z!=null&&z>=0)v.total+=w
    if(hit){v.hits++;v.covered+=w}
   }
 }
 for(const v of Object.values(r)){
   v.precision=v.total?v.covered/v.total:null
   v.recall=a.detTarget.weight?v.covered/a.detTarget.weight:null
   v.recovery=a.target.weight?v.covered/a.target.weight:null
 }
 return r
}
const strategyColors={D:'#ffc071',P:'#b9adff',union:'#60e4cf',both:'#f9a0b3'}
const sColor=k=>strategyColors[k]||'#ebebec'
const prInstruction='Select a point to apply its settings'
const strategyName=k=>k==='both'?'Intersection':choices[k]
const selectionRange=q=>W[q.b].join(' ≤ z < ')
const selectionRecipe=q=>[strategyName(q.branch),...(q.branch!=='D'?[methodName(q.method),/^\d+$/.test(q.prior)?'EM step '+q.prior:q.prior,q.rule==='mode'?'Peak in range':'Integrated weight > '+q.tau]:[])].join(' · ')
const weightText=v=>ok(v)?String(+v.toFixed(5)):'—'
const refName=()=>meta.demo?'input z':s.ref==='zchi2'?'minimum χ²':'median'
const observationUnit=()=>real(s.name)?'sources':'observations'
const strategyHelp={
 D:'Accept every observation that passes the color cuts, even if it also passes the fit rule.',
 P:'Accept every observation that passes the fit rule, even if it also passes the color cuts.',
 union:'Accept an observation if either rule selects it. Count each observation once.',
 both:'Require both the color cuts and the fit rule.',
 Donly:'Pass the color cuts and fail the fit rule.',
 Ponly:'Pass the fit rule and fail the color cuts.',
 matched:'Require the fit rule and the redder and bluer signal-to-noise cuts. Skip the color inequalities.'
}
function rateRows(v,a){
 return [['Precision',v.precision,v.total,'Selected observations with a reference'],
         ['Recall',v.recall,a.detTarget.weight,'Detected targets'],
         ['Recovery',v.recovery,a.target.weight,'All targets, including missed detections']]
}
function scans(){
 const points=[],other=V.extra?['both']:[]
 const push=(label,i,pair,settings)=>{
  const keys=[pair,'union',...other],r=measure({...s,...settings},V.events,keys)
  for(const k of keys)points.push({k,series:i+k,label,settings:{...settings,branch:k},...r[k]})
 }
 for(const b0 of meta.config.scan.breaks)push('Break > '+fmt(b0)+' mag','b','D',{b0})
 for(const tau of meta.config.scan.taus)push('Integrated weight > '+fmt(tau),'q','P',{tau,rule:'q'})
 push('Peak in range','m','P',{rule:'mode'})
 if(V.extra)for(const f of [.8,1,1.2]){
    const a=+fmt(meta.presets[s.b].a*f)
    push('Slope '+fmt(a),'s','D',{a})
 }
 return points
}
function simulationNote(){
 if(meta.demo)return 'Toy data only. Four noisy observations per source. Target labels use the generated redshifts. These rates do not measure survey performance.'
 const caution=s.name==='validation_k8'?'Median photo-z sets the break. Only trials 5–8 add new noise.':s.name==='virtual'?'The median photo-z sets the break.':'No photo-z constraint. The two four-trial simulations share sources.'
 return `<span ${tip('Reference uses the COSMOS2025 '+refName()+' photometric redshift. The simulations use six valid bands. Repeated observations of the same source are correlated.')}>One trial = one noise realization per source. ${caution} Simulated precision cannot establish observed purity.</span>`
}
function selection(){
 $('#selection').innerHTML=`<div class="panel graph">
 <div class="row"><h2>Compare selection rules</h2>${seg('',{recall:'Recall',recovery:'Recovery'},V.axis,'axis')}</div>
 <div class="keys" id="prKeys"></div>
 <div class="chart"><canvas id="pr" aria-label="Precision versus ${V.axis}. Select a point or use the threshold list."></canvas></div>
 <div class="row small"><span id="prHint">${prInstruction}</span><button id="points" class="flat small">Threshold list ↗</button></div>
 <div id="prTable"></div></div>
 <aside class="panel controls"><div class="row"><h2>Selection strategy</h2><button class="flat small" id="definitions">Counts &amp; rates ↗</button></div>
 <div id="strategy">${seg('',{D:'Color cuts',P:'Template fit',union:'Union'},s.branch,'branch')}<select id="other" aria-label="Other strategies">${opts({more:'More…',both:'Intersection',Donly:'Color only',Ponly:'Fit only',matched:'Fit + S/N'},['union','D','P'].includes(s.branch)?'more':s.branch)}</select></div>
 <div id="pointInfo"></div>
 <div id="contribution"></div>
 <div class="row"><h3 ${tip('Break color y = '+B[s.b]+' − '+B[s.b+1]+'. Redder color x = '+B[s.b+1]+' − '+B[s.b+2]+'. Require y above both the minimum and the sloping line, and x below the maximum.')}>Color cuts</h3><button id="prAdvanced" class="flat small">Signal &amp; limits ↗</button></div>
 <div class="prRules">${['b0','xmax','a','b1'].map(k=>rule(k)).join('')}</div>
 <div class="row fitChoice"><h3>Fit rule</h3>${seg('',{mode:'Peak in range',q:'Integrated weight'},s.rule,'fitrule')}</div>
 <div class="prRules" id="tauBox">${s.rule==='q'?rule('tau'):`<span class="small">Select when the fitted peak falls in ${esc(selectionRange(s))}.</span>`}</div>
 <div class="bottom"><div class="row"><button id="review" class="flat">Inspect selection ↗</button><button id="toPop" class="primary">Use in Population →</button></div>
 <div class="small">${simulationNote()}${!s.b?' No band lies blueward of F062.':''}</div></div></aside>`
 const onTip=(sel,msg)=>{const el=$(sel,$('#selection'));el.setAttribute('data-tip',msg);el.setAttribute('aria-description',msg)}
 for(const k of ['D','P','union'])onTip('[data-branch="'+k+'"]',strategyHelp[k])
 onTip('[data-axis="recall"]','Horizontal axis uses targets that the simulation detected.')
 onTip('[data-axis="recovery"]','Horizontal axis uses all targets, including missed detections.')
 onTip('[data-fitrule="mode"]','Select when the highest point of the redshift density falls in the target range.')
 onTip('[data-fitrule="q"]','Select when the fitted mass in the target range exceeds the threshold. A weight of 0.5 puts half the fitted mass in range. Measured precision can differ.')
 $('#definitions').onclick=definitions
 $('#prAdvanced').onclick=advanced
 $('#toPop').onclick=()=>transfer('population')
 $('#points').onclick=workingPoints
 $('#review',$('#selection')).onclick=review
 $('#other').onchange=e=>{if(e.target.value!=='more'){s.branch=e.target.value;selection()}}
 for(const el of $$('[data-branch]'))el.onclick=()=>{s.branch=el.dataset.branch;selection()}
 for(const el of $$('[data-axis]'))el.onclick=()=>{V.axis=el.dataset.axis;selection()}
 for(const el of $$('[data-fitrule]'))el.onclick=()=>{s.rule=el.dataset.fitrule;selection()}
 let frame
 rules($('#selection'),(k,n)=>{s[k]=n;cancelAnimationFrame(frame);frame=requestAnimationFrame(()=>{if(page==='selection'&&!busy)paintPR()})})
 $('#pr').onpointermove=e=>hoverPR(e)
 $('#pr').onpointerleave=()=>{$('#prHint').textContent=prInstruction;drawPR()}
 $('#pr').onclick=e=>{let q=hoverPR(e);if(q){Object.assign(s,q.settings);selection()}}
 paintPR()
}
function paintPR(){
 const a=V.events,r=V.rates=measure(s),v=r[s.branch]
 V.points=scans()
 const top=['D','P','union',...(V.extra?['both']:[])]
 $('#prKeys').innerHTML=top.map(k=>`<span ${tip(strategyHelp[k])} style="color:${sColor(k)}">● ${strategyName(k)}</span>`).join('')+`<span>◉ Current</span><button id="extras" class="flat small" aria-pressed="${!!V.extra}" ${tip('Show or hide the intersection of both rules and three tests of the color slope.')}>${V.extra?'−':'+'} More tests</button>`
 $('#extras').onclick=()=>{V.extra=!V.extra;paintPR()}
 const rateTip=(den,name)=>'Divide the weight of selected targets by the weight of '+name.toLowerCase()+'. '+v.covered+' / '+den+(den?'':'. A zero denominator makes this rate undefined.')
 const shortWeight=w=>String(+w.toFixed(2))
 const note=v.precision===1?'All selected references are in range. New noise could change this.':!v.n?'No observations selected. Try a wider cut or a different strategy.':!v.total?'No selected observation has a usable reference.':''
 $('#pointInfo').innerHTML=`<div class="row"><b ${tip(strategyHelp[s.branch])}>${strategyName(s.branch)} · ${count(v.n)} selected</b><span class="small" ${tip('Raw count of selected observations with a reference redshift in '+selectionRange(s)+'.')}> ${count(v.hits)} selected targets</span></div>
 <div class="stats">${rateRows(v,a).map(([k,u,den,base])=>`<div ${tip(rateTip(den,base))}><span>${k}</span><strong>${pc(u)}</strong><span class="weights">${shortWeight(v.covered)} / ${shortWeight(den)}</span></div>`).join('')}</div>
 <div class="small weightHint">${note?'<span class="warn">'+note+'</span>':'Counts above are unweighted. Rates use the weights shown here.'}</div>`
 const pieces=['Donly','both','Ponly'],colors=[C.gold,C.aqua,C.purple]
 $('#contribution').innerHTML=`<div class="row small"><span ${tip('These counts always include targets found by either rule, even when you choose a different strategy above.')}>Union across both rules</span><b>${count(r.union.hits)} targets</b></div><div class="splitbar">${pieces.map((k,i)=>`<span style="width:${100*r[k].hits/Math.max(r.union.hits,1)}%;background:${colors[i]}"></span>`).join('')}</div><div class="row small">${pieces.map((k,i)=>`<span ${tip(strategyHelp[k])} style="color:${colors[i]}">${['Color only','Both','Fit only'][i]} <b>${count(r[k].hits)}</b></span>`).join('')}</div>`
 const shown=[...top];if(!shown.includes(s.branch))shown.push(s.branch)
 $('#prTable').innerHTML=table(['Strategy','Selected','Targets','Precision','Recall','Recovery'],shown.map(k=>[`<button class="flat" aria-pressed="${k===s.branch}" data-use="${k}" ${tip(strategyHelp[k])} style="color:${sColor(k)}">${s.branch===k?'◉ ':'○ '}${strategyName(k)}</button>`,count(r[k].n),count(r[k].hits),pc(r[k].precision),pc(r[k].recall),pc(r[k].recovery)]))+
 `<p class="small">Counts are observations. Rates use weights. Recall uses the ${count(a.detTarget.n)} detected targets. Recovery includes all ${count(a.target.n)}.${a.detTarget.ids<10?' <b class="warn">Fewer than ten target sources detected.</b>':''}</p>`
 for(const a of $$('[data-use]'))a.onclick=()=>{s.branch=a.dataset.use;selection()}
 drawPR()
}
function drawPR(over=null){
 if(page!=='selection'||busy||!V.rates)return
 const el=$('#pr'),a=canvas(el);if(!a)return
 const {w,h,c,line,dot,text}=a,axis=V.axis
 const pts=V.points,focus={...V.rates[s.branch],k:s.branch,label:'Current',settings:{}},all=[...pts,focus]
 const valid=t=>ok(t[axis])&&ok(t.precision)
 const upper=arr=>Math.min(1,Math.max(.05,Math.ceil(Math.max(...arr,0)*21)/20))
 const xMax=axis==='recall'?1:upper(all.map(p=>p[axis])),yMax=upper(all.map(p=>p.precision))
 const X=x=>54+(w-81)*x/xMax,Y=y=>h-44-(h-79)*y/yMax
 for(let i=0;i<=5;i++){
   const x=i*xMax/5,y=i*yMax/5
   line(54,Y(y),w-27,Y(y));text(pc(y,0),44,Y(y),C.muted,'right')
   line(X(x),35,X(x),h-44);text(pc(x,0),X(x),h-27)
 }
 text('Precision',8,12,C.fg,'left');text(axis==='recall'?'Recall among detected targets':'Recovery among all targets',w/2,h-7,C.fg)
 text((w<445?'━ Break     ┄ Weight':'━ Minimum break     ┄ Integrated weight')+(V.extra?'     ⋯ Slope':''),w-10,12,C.muted,'right')
 const last={},hits=el.hits=[]
 for(const p of pts){
   const k=p.series,j=last[k],color=sColor(p.k)
   if(!valid(p)){last[k]=null;continue}
   const x=X(p[axis]),y=Y(p.precision)
   if(j)line(j.x,j.y,x,y,color,1.7,k[0]==='q'?[5,5]:k[0]==='s'?[1,4]:[])
   last[k]={x,y};hits.push({x,y,p})
 }
 for(const {x,y,p} of hits)dot(x,y,p.series[0]==='m'?5:3.6,sColor(p.k),'#0b1320',1)
 if(valid(focus)){
   const x=X(focus[axis]),y=Y(focus.precision)
   line(54,y,x,y,'#d2e3ed77',1,[3,5]);line(x,y,x,h-44,'#d2e3ed77',1,[3,5])
   dot(x,y,9,'#0a1421','#f1f6ff',2);dot(x,y,5,sColor(s.branch))
 }else text('Missing rate · see Counts & rates',w/2,48,C.rose)
 if(over)dot(over.x,over.y,7,null,C.fg,2)
}
function hoverPR(e){
 if(page!=='selection'||busy)return
 const el=$('#pr'),b=el.getBoundingClientRect();let d=12,item
 for(const u of el.hits){
  let r=Math.hypot(u.x-e.clientX+b.left,u.y-e.clientY+b.top)
  if(r<d){d=r;item=u}
 }
 const p=item?.p
 $('#prHint').textContent=p?strategyName(p.k)+' · '+p.label+' · '+count(p.n)+' selected · precision '+pc(p.precision)+' · '+V.axis+' '+pc(p[V.axis]):prInstruction
 drawPR(item);return p
}
function workingPoints(){
 modal('Tested thresholds',`<div class="analysisNote"><p>Apply a row to change the strategy and the listed setting. All other cuts stay the same. The lines connect discrete tests.</p>
 <p class="small">The break is a color difference in magnitudes. Integrated weight is the fraction of the fitted redshift distribution in ${esc(selectionRange(s))}. It can differ from measured precision.${V.extra?' Slopes use 0.8, 1 and 1.2 times the preset.':' Use More tests for the intersection and slope changes.'}</p>
 <div class="trialList">${table(['Strategy','Setting','Precision','Recall','Recovery',''],V.points.map((p,j)=>[strategyName(p.k),p.label,pc(p.precision),pc(p.recall),pc(p.recovery),`<button data-apply="${j}" aria-label="Apply ${strategyName(p.k)}, ${esc(p.label)}">Apply</button>`]))}</div></div>`)
 for(const el of $$('[data-apply]'))el.onclick=()=>{Object.assign(s,V.points[+el.dataset.apply].settings);closeModal();selection()}
}
function definitions(){
 const a=V.events,v=V.rates[s.branch],rates=rateRows(v,a)
 modal('Counts and weighted rates',`<div class="analysisNote">
 <p><b>${strategyName(s.branch)}</b> selected <b>${count(v.n)}</b> observations. <b>${count(v.hits)}</b> are targets with reference redshift ${esc(selectionRange(s))}. A source can contribute several observations.</p>
 <p>Each observation carries its source’s sampling weight divided by ${s.name==='validation_k8'?8:4}. The rates use these weights to account for unequal sampling.</p>
 <div class="rateList">${table(['Rate','Selected target weight','Divide by','Result'],rates.map(([name,p,den,base])=>[name,weightText(v.covered),`<span>${weightText(den)}</span><small>${base}</small>`,pc(p)]))}</div>
 <p class="small">Detection found ${count(a.detTarget.n)} of ${count(a.target.n)} target observations (${count(a.detTarget.ids)} of ${count(a.target.ids)} sources). Requiring depth affects who can be selected. The detected and total target counts stay fixed. A dash means the denominator is zero.</p>
 <details><summary>Full precision and interpretation</summary>
 <div class="exactRates">${rates.map(([name,p,den])=>`<div><b>${name}</b> ${v.covered} / ${den} = ${p??'—'}</div>`).join('')}</div>
 <p>Precision asks what share of selected weight falls in range. Only selections with a reference count toward it. Recall asks what share of detected target weight was selected. Recovery also counts targets missed at detection in its denominator.</p>
 <p>Any reference redshift outside the target range counts against precision. The low-z fraction in Population counts only z ≤ 2.5. ${meta.demo?'The reference comes from the generator.':'COSMOS photometric redshifts can differ from the true redshifts.'}</p>
 </details>
 <details><summary>How the two rules combine</summary>
 <p>Color cuts use the break color y = ${B[s.b]} − ${B[s.b+1]} and redder color x = ${B[s.b+1]} − ${B[s.b+2]}. They require y &gt; ${s.b0}, x &lt; ${s.xmax}, y &gt; ${s.a}x ${s.b1<0?'−':'+'} ${Math.abs(s.b1)} and the signal cuts.</p>
 <p>The fit rule tests the fitted peak or the share of the redshift density in the target range. This integrated weight is a model score. Sampling weights enter the rates separately.</p>
 <p>Union accepts either rule. Intersection requires both. The bar always shows which rules selected the targets in the Union. Fit + S/N adds signal and veto thresholds to the fit rule.</p></details></div>`)
}
function transfer(target){
 if(target==='selection'){
   const q={...s,name:'virtual',ref:'z',branch:'union',quality:s.quality==='raw'?'clean':s.quality}
   views.selection={...newView('selection'),s:q}
   openPage('selection');notify('Selection now uses these cuts on '+names.virtual+'. Other views are unchanged.')
 }else{
   modal('Replace the Population sample?',`<div class="analysisNote"><p>Use these <b>${count(V.rates[s.branch].n)} selected observations</b> in Population. Changing the fit method or EM step there will keep these candidates.</p>
   <p class="small">${names[s.name]} · ${B[s.b]}<br>${esc(selectionRecipe(s))}</p>${!V.rates[s.branch].n?'<p class="warn">The selection is empty. Population will have no candidate distribution.</p>':''}
   <div class="line"><button id="yesTransfer" class="primary">Replace sample</button><button id="noTransfer">Cancel</button></div></div>`)
   $('#noTransfer').onclick=closeModal
   $('#yesTransfer').onclick=()=>{
     closeModal();views.population={...newView('population'),s:{...s,prior:'EM'},lock:{...s},custom:true}
     openPage('population')
   }
 }
}

// Population is a separate workspace. The estimator never owns the locked selector.
let playTimer
function stopPlay(){clearInterval(playTimer);if($('#play'))$('#play').textContent='▶ Play'}
const emMetrics={kl:'KL divergence',tailBias:'Low-z bias',meanBias:'Mean z bias',tail:'Low-z fraction',mean:'Mean redshift',objective:'EM objective'}
const emMeaning={
 kl:'Lower KL means closer agreement across all redshift bins.',
 firstBin:'Share of the entire sample in the first redshift bin, included in the low-z fraction above.',
 tailBias:'Estimate minus reference, in percentage points. Zero means agreement on the low-z fraction.',
 meanBias:'Estimate minus reference. A positive value puts the mean redshift too high.',
 tail:'Share at z ≤ 2.5. Objects above 2.5 can also lie outside the target range.',
 mean:'Weighted mean redshift of the candidates with valid fits.',
 objective:'Higher means a better fit to the training data. Candidate redshift accuracy can still worsen.'
}
const trackKey=()=>JSON.stringify([{...s,prior:'EM'},V.lock])
async function population(token){
 stopPlay()
 const key=trackKey()
 if(!V.track||V.trackKey!==key){
  pending(true)
  const t=await api('path',{...s,lock:V.lock,proof:V.proof})
  if(token!==rev)return
  V.track=t;V.trackKey=key;V.proof=V.lock?t.proof:null
 }
 pending(false)
 const t=V.track,sim=!real(s.name)
 V.step=clamp(V.step??t.steps,0,t.steps)
 if(!V.metric||(!sim&&!['tail','mean','objective'].includes(V.metric)))V.metric=sim?'kl':'tail'
 const smoothable=meta.smooth&&s.name==='virtual'&&s.b===1&&s.quality==='clean'&&s.ref==='z'&&V.lock&&t.proof.mask==='92d63cd2905cdf7d2f6c69b3b7c7e94eca7c284f833886297b7309736d30ec8f'
 if(!smoothable)V.optional=false
 $('#population').innerHTML=`<div class="panel graph">
 <div class="row"><h2>Redshift distribution N(z)</h2><span id="sampleN"></span></div>
 <div class="keys" id="distKey"></div>
 <div class="chart"><canvas id="stack" aria-label="Weighted redshift distribution of selected candidates per bin"></canvas></div>
 <div class="small" id="bin">Hover over the distribution to compare bins</div>
 <div class="timeline">
 <div class="row"><h3 id="step"></h3><span id="stepHint" class="small"></span></div>
 <div class="line"><button id="play">▶ Play</button><button id="back" aria-label="Previous step">−</button><input id="iter" aria-label="EM iteration" type="range" min="0" max="${t.steps}" step="1" value="${V.step}"><button id="forward" aria-label="Next step">+</button></div>
 <div class="line steps">${[0,1,5,20,50,100,t.steps].filter((u,j,a)=>u<=t.steps&&a.indexOf(u)===j).map(u=>`<button data-stepno="${u}">${u===0?'0 · Flat':u===t.steps?u+' · '+(t.stop==='limit'?'limit':'end'):u}</button>`).join('')}</div>
 </div></div>
 <aside class="panel controls">
 <div id="membership"></div>
 <div id="metrics"></div>
 <div class="row"><h3>By EM step</h3><span id="stepScore" class="good"></span><select id="metric" aria-label="Measure by EM step">${opts(sim?emMetrics:{tail:emMetrics.tail,mean:emMetrics.mean,objective:emMetrics.objective},V.metric)}</select></div>
 <div class="chart mini"><canvas id="history" aria-label="Measure by EM step. Select a step here or use the slider."></canvas></div>
 <div id="pathWarning" class="small"></div>
 <div class="row emActions">${smoothable?`<label class="small" ${tip('Show an exploratory smoothed estimate for this sample. It stays at step 200 as you move the slider. It reached the limit before convergence.')}><input id="smooth" type="checkbox" ${V.optional?'checked':''}> Smoothed EM · 200 †</label>`:'<span></span>'}<button class="flat small" id="howEM">How EM works ↗</button></div>
 <div class="small" id="scope">${sim?simulationNote():'Observed candidates have no reference redshifts here. Their purity is unknown.'}</div></aside>`
 $('#iter').oninput=e=>{stopPlay();move(+e.target.value)}
 $('#back').onclick=()=>{stopPlay();move(V.step-1)}
 $('#forward').onclick=()=>{stopPlay();move(V.step+1)}
 for(const el of $$('[data-stepno]'))el.onclick=()=>{stopPlay();move(+el.dataset.stepno)}
 $('#play').onclick=()=>{
  const on=$('#play').textContent.includes('Pause');stopPlay();if(on)return
  if(V.step===t.steps)move(0)
  $('#play').textContent='Ⅱ Pause'
  let until=performance.now()+450
  playTimer=setInterval(()=>{
    if(page!=='population'||busy||V.track!==t||V.step>=t.steps){stopPlay();return}
    if(performance.now()<until)return
    move(V.step+1);until=performance.now()+(V.step<=5?300:V.step<15?95:22)
  },24)
 }
 $('#metric').onchange=e=>{V.metric=e.target.value;plotPath()}
 $('#howEM').onclick=howEM
 if($('#smooth'))$('#smooth').onchange=e=>{V.optional=e.target.checked;move(V.step)}
 const hist=$('#history')
 function jump(e){if(page!=='population'||busy)return;let g=hist.geo,m=hist.getBoundingClientRect();if(!g)return;stopPlay();move(Math.round(clamp((e.clientX-m.left-g.x)/g.w,0,1)*t.steps))}
 hist.onpointerdown=e=>{hist.setPointerCapture(e.pointerId);jump(e)}
 hist.onpointermove=e=>{if(hist.hasPointerCapture(e.pointerId))jump(e)}
 $('#stack').onpointermove=e=>{const a=e.target.getBoundingClientRect();histogram(Math.floor(60*(e.clientX-a.left-50)/(a.width-69)))}
 $('#stack').onpointerleave=()=>histogram()
 move(V.step)
}
function move(j){
 const t=V.track
 V.step=clamp(j,0,t.steps);s.prior=V.step===0?'Flat':V.step===t.steps?'EM':String(V.step)
 const a=t.rows[V.step],sim=!real(s.name),lock=V.lock,sm=V.optional?meta.smooth[s.method]:null
 $('#iter').value=V.step;fill($('#iter'))
 $('#step').textContent='EM step '+V.step+' / '+t.steps
 $('#stepHint').textContent=(V.step===0?'Flat prior':V.step<t.steps?'Updating prior':t.stop==='limit'?'Stopped before convergence':'Prior converged')+' · EM uses '+count(t.learn)+' fits'
 $('#back').disabled=!V.step;$('#forward').disabled=V.step===t.steps
 for(const el of $$('[data-stepno]')){const active=+el.dataset.stepno===V.step;el.classList.toggle('on',active);el.setAttribute('aria-pressed',active)}
 $('#sampleN').innerHTML=`<b>${count(a.n)}</b> ${sim?'observations · '+count(a.ids)+' sources':'sources'}${a.paired!==a.n?` · <b class="warn">${count(a.paired)} with fits</b>`:''}`
 $('#distKey').innerHTML=(sim?'<span>▥ '+(meta.demo?'Toy reference':'Photo-z reference')+' ('+refName()+')</span>':'')+'<span style="color:var(--purple)">┄ Flat prior</span><span class="good">━ EM · '+V.step+'</span>'+(sm?'<span style="color:var(--gold)">━ Smoothed †</span>':'')+'<span class="spacer"></span><span>Bin width 0.25</span>'
 const q=lock||s
 $('#membership').innerHTML=`<div class="row"><h3><span class="${lock?'good':'live'}">${lock?'Fixed':'Reselected'}</span> · ${strategyName(q.branch)}</h3><button class="flat small" id="inspectPop">Inspect ↗</button></div>
 <p ${tip(lock?'The settings shown here selected these candidates. The method above the chart estimates their redshifts.':'At each step the fit rule may change which candidates qualify. All curves here use the current step’s candidates.')}>${lock?(lock.branch==='D'?'Selected by color cuts':`Original fit · ${methodName(lock.method)} · ${lock.prior} · ${lock.rule==='mode'?'Peak in range':'Weight &gt; '+lock.tau}`)+(V.custom?' · from Selection':''):`${count(a.entered)} entered · ${count(a.left)} left since step 0. All curves use the new sample.`}</p>`
 $('#inspectPop').onclick=review
 if(!a.paired)$('#metrics').innerHTML='<p class="warn">'+(a.n?'None of these candidates has a usable fit.':'No candidates at this step.')+' Check the selection or change the sample.</p>'
 else{
  const series=[...(sim?[['Reference',C.fg,{tail:a.refTail,mean:a.refMean,model:a.reference}]]:[]),['Flat',C.purple,a.flat],['EM',C.aqua,a.active]]
  if(sm)series.push(['Smooth †',C.gold,{tail:sm.fg,mean:sm.mean,model:sm.mass,tailBias:(sm.fg-a.refTail)*100,meanBias:sm.mean-a.refMean,kl:sm.kl}])
  const row=(label,fn,key)=>`<div class="readout"><div ${key?tip(emMeaning[key]):''}>${label}</div>${series.map(([k,c,u])=>`<b style="color:${c}">${fn(u,k)}</b>`).join('')}</div>`
  $('#metrics').style.setProperty('--n',series.length)
  $('#metrics').innerHTML=row('Same sample',(u,k)=>k)+row('Low-z fraction',u=>pc(u.tail),'tail')+(sim?row('z &lt; 0.25',u=>pc(u.model[0]),'firstBin'):'')+row('Mean z',u=>fmt(u.mean,3),'mean')+(sim?row('Mean z bias',u=>sign(u.meanBias,3),'meanBias')+row('KL (nats)',u=>fmt(u.logKL??u.kl,3)+(ok(u.logKL)?'*':''),'kl'):'')+
   `<p class="small">Low z means z ≤ 2.5. Contaminants can also have higher z.${sim?'<br>The first bin is part of the low-z total. Bias = estimate − reference.':''}</p>`
 }
 plotPath()
}
function membership(which){
 if((which==='fixed')===!!V.lock)return
 stopPlay()
 if(which==='live'){
  V.saved=V.lock;V.savedProof=V.proof;V.lock=V.proof=null
 }else{
  const use=V.saved&&['name','quality','b','ref'].every(k=>V.saved[k]===s[k])
  V.lock=use?V.saved:p0(s.b,s.name,s.quality,s.ref);V.proof=use?V.savedProof:null
  Object.assign(s,V.lock,{method:s.method,prior:s.prior})
  if(!use)V.custom=false
 }
 refresh()
}
function histogram(over=-1){
 if(page!=='population'||busy||!V.track?.rows[V.step])return
 const t=V.track,r=t.rows[V.step],el=$('#stack'),a=canvas(el)
 if(!a)return
 const {w,h,c,line,text}=a
 if(!r.paired){text(r.n?'No candidate has a usable fit':'No candidates at this step',w/2,h/2);$('#bin').textContent='A distribution requires at least one fitted candidate.';return}
 const sm=V.optional?meta.smooth[s.method]:null,arr=[r.reference,r.flat.model,r.active.model,sm?.mass]
 const yTop=Math.min(1,Math.ceil(Math.max(.02,...t.rows.filter(q=>q.paired).map(q=>Math.max(...q.active.model,...q.flat.model,...(q.reference||[]))),...(sm?.mass||[]))*21)/20)
 const X=z=>50+(w-69)*z/15,Y=v=>h-39-(h-78)*v/yTop
 function windowShade(u,v,color){c.fillStyle=color;c.fillRect(X(u),31,X(v)-X(u),Y(0)-31)}
 windowShade(0,2.5,'#5fe1ce0c');windowShade(...W[s.b],'#ffc07110')
 text(w>510?'Low z ≤ 2.5':'z ≤ 2.5',X(0),15,C.aqua,'left');text((w>390?B[s.b]+' target':'Target'),X((W[s.b][1]+W[s.b][0])/2),15,C.gold)
 text(w>680||s.b<2&&w>450?'Weighted share per bin':'Share',w-18,15,C.muted,'right')
 for(let j=0;j<=5;j++){
   const y=yTop*j/5;line(50,Y(y),w-19,Y(y));text(pc(y,0),42,Y(y),C.muted,'right')
 }
 for(let j=0;j<=15;j+=w<500?3:1){text(j,X(j),h-24);if(j%3===0)line(X(j),32,X(j),Y(0))}
 text('Redshift z',w/2,h-6)
 if(r.reference){
  c.fillStyle='#b9cce03f';c.strokeStyle='#dce7f593';c.lineWidth=1
  r.reference.forEach((p,i)=>{let x=X(i/4),dw=(X(.25)-X(0))-1;if(p){c.fillRect(x,Y(p),dw,Y(0)-Y(p));c.strokeRect(x,Y(p),dw,Y(0)-Y(p))}})
 }
 function step(values,col,dash=[]){
   c.strokeStyle=col;c.lineWidth=2.4;c.setLineDash(dash);c.beginPath()
   values.forEach((v,i)=>{c.lineTo(X(i/4),Y(v));c.lineTo(X((i+1)/4),Y(v))})
   c.stroke();c.setLineDash([])
 }
 step(r.flat.model,C.purple,[6,4]);step(r.active.model,C.aqua);if(sm)step(sm.mass,C.gold)
 const i=over>=0&&over<60?over:0
 if(over===i)windowShade(i/4,(i+1)/4,'#eff9ff25')
 $('#bin').innerHTML=`<b>${fmt(i/4)} ≤ z ${i===59?'≤':'&lt;'} ${fmt((i+1)/4)}</b>${arr.map((q,j)=>q?`<span>${['Reference','Flat','EM','Smoothed †'][j]} ${pc(q[i])}</span>`:'').join('')}`
}
function plotPath(){
 if(page!=='population'||busy||!V.track?.rows[V.step])return
 histogram()
 const el=$('#history'),frame=canvas(el);if(!frame)return
 const {w,h,c,line,text,dot}=frame,t=V.track,key=V.metric
 const values=t.rows.map((r,j)=>key==='objective'?t.objective[j]/t.weight:key==='kl'?r.active.logKL??r.active.kl:r.active[key])
 const f=values.filter(ok),current=t.rows[V.step],v=values[V.step]
 $('#stepScore').textContent=(key==='tail'?pc(v):key==='tailBias'?sign(v)+' pp':key==='meanBias'?sign(v,3):fmt(v,key==='objective'?5:3))+(key==='kl'&&ok(current.active.logKL)?'*':'')
 const edge=key==='kl'?'EM convergence does not guarantee lower KL.':''
 const warning=current.active.kl==='∞'?'<span class="warn">* Tiny bin values use log probabilities. </span>':''
 $('#pathWarning').innerHTML=`${warning}${emMeaning[key]} ${edge}${V.optional?' <span class="live">† Exploratory. Fixed at step 200 before convergence.</span>':''}`
 if(!f.length){text('No comparable values',w/2,h/2);return}
 const lo=Math.min(...f),hi=Math.max(...f),x0=51,dx=w-70
 const X=i=>x0+dx*i/t.steps,Y=v=>h-24-(v-lo)/Math.max(hi-lo,1e-9)*(h-42)
 el.geo={x:x0,w:dx}
 const val=x=>key==='tail'?pc(x,1):fmt(x,key==='tailBias'?1:3)
 for(const p of lo===hi?[lo]:[lo,hi]){line(x0,Y(p),w-19,Y(p));text(val(p),44,Y(p),C.muted,'right')}
 for(let i=0;i<=4;i++){const j=Math.round(t.steps*i/4);text(j,X(j),h-8)}
 values.forEach((v,i)=>{if(i&&ok(v)&&ok(values[i-1]))line(X(i-1),Y(values[i-1]),X(i),Y(v),C.aqua,2)})
 line(X(V.step),9,X(V.step),h-22,C.fg,1,[3,3])
 if(ok(values[V.step]))dot(X(V.step),Y(values[V.step]),4,C.aqua,C.fg)
}
function howEM(){
 const t=V.track,a=t.rows[V.step],q=V.lock||s,sim=!real(s.name),unit=observationUnit()
 const stop=t.stop==='limit'?'The run reached 200 updates before convergence.':'The run converged at step '+t.steps+'.'
 modal('How EM estimates candidate redshifts',`<div class="analysisNote">
 <p><b>Training.</b> Expectation–maximization (EM) learns a redshift prior from <b>${count(t.learn)} detected ${unit} with fits</b> ${!sim&&s.quality!=='raw'?'after excluding detector matches ':''}(total weight ${weightText(t.weight)}). This includes ${unit} that fail the selection or depth cuts. EM uses no reference redshifts.</p>
 <p><b>Candidate distribution.</b> Of ${count(a.n)} selected ${unit}, <b>${count(a.paired)} have usable fits</b> (total weight ${weightText(a.weight)}). We average their normalized redshift distributions with ${sim?'sampling weights':'equal weights'}. ${sim?'The reference uses the same observations.':'There are no reference redshifts for this field here.'}</p>
 <div class="sampleRecipe"><b>${names[s.name]} · ${B[s.b]}</b>
 <p>Selected by ${esc(selectionRecipe(q))}. ${V.lock?'Changing the estimation method or step keeps these candidates.':'Each step reapplies the current selection. The comparison curves follow the candidates at that step.'}</p>
 <p>Estimated with ${methodName(s.method)} · EM step ${V.step}.</p></div>
 <button id="popReview">Inspect candidates and changes</button>
 <details><summary>EM updates, objective and stopping rule</summary>
 <p>Flat starts with equal prior weight in 60 redshift bins. Each update multiplies the original average fit score in every bin by its current prior weight. Normalize over bins for each observation. Their weighted average becomes the next prior.</p>
 <p>The objective is the weighted mean log score over the training sample. For each observation, add the prior-weighted bin scores, then take the natural log. At step ${V.step} the objective is ${fmt(t.objective[V.step]/t.weight,7)}. Larger values mean the prior fits the training data better. This need not improve candidate redshifts.</p>
 <p>Stop when the absolute changes in prior weights sum to less than 10⁻⁵ or after 200 updates. ${V.step?'The sum at this step is '+t.l1[V.step].toExponential(3)+'. ':'Step 0 has no previous step. '}${stop}</p></details>
 <details><summary>Low-z fraction${sim?', bias and KL divergence':' and mean redshift'}</summary>
 <p>The low-z fraction measures the share at z ≤ 2.5. Higher redshifts can also fall outside the target range ${esc(selectionRange(s))}. Mean z uses the full redshift distribution.</p>
 ${sim?`<p>Bias subtracts the reference from the estimate. A positive sign indicates an overestimate. Low-z bias uses percentage points (pp). Mean z bias uses redshift units.</p>
 <p>KL divergence compares all 60 bins of width 0.25. Sum R × ln(R / M) over positive reference shares R using the corresponding model shares M. The result in nats is zero for a perfect match. Reducing bias in a single quantity can still increase KL.</p>
 <p>Each histogram bin includes its lower edge and excludes its upper edge, except the last bin includes z = 15. A reference at exactly 2.5 counts as low z even though its bar starts at 2.5.</p><p>An asterisk marks a KL value computed with log probabilities because an extremely small bin rounded to zero. A true zero under positive reference mass gives infinite KL.</p>`:''}</details>
 ${$('#smooth')?`<details><summary>† Why the smoothed curve stays at step 200</summary><p>This exploratory alternative spreads each fitted prior weight over nearby redshifts with a Gaussian kernel (σ = 0.25) reflected at the boundaries and cut off at four σ. It stopped at 200 updates before convergence. The slider changes only the standard EM result. The comparison reuses the same candidates.</p></details>`:''}</div>`)
 $('#popReview').onclick=review
}
// On-demand scientific evidence, kept outside the working canvas.
function currentRequest(){
 return {...s,...(page==='population'&&V.lock?{lock:V.lock,proof:V.proof}:{})}
}
async function review(){
 stopPlay()
 const token=rev,p=currentRequest(),sim=!real(s.name),unit=observationUnit()
 modal('Inspect '+unit,'Checking which '+unit+' pass the selection…')
 let r
 try{r=await api('snapshot',p)}catch(e){notify('Could not verify this selection. Check the local server and try again.');closeModal();return}
 if(token!==rev||!$('#modal').open)return
 const locked=!!p.lock
 const ids=r.full.map(o=>o.id+(sim?'/'+(o.draw0+1):''))
 const pools={selected:ids,entered:r.diff.entered,left:r.diff.left,retained:r.diff.retained}
 const currentPrior=page==='population'?'step '+V.step:s.prior+' prior'
 const hint=sim?'Enter a source ID followed by / and the trial number (starting at 1). A bare ID opens trial 1.':'Enter a source ID from this field. The list includes candidates across the field regardless of the visible map area.'
 modal('Inspect '+unit,`<div class="analysisNote">
 <p><b>${count(ids.length)} selected ${unit}</b> · ${count(r.active.paired)} with fits. ${locked?'The first list keeps the original candidates. ':''}</p>
 <p class="small">Entered, left and retained compare the selection at ${currentPrior} with the Flat prior, both using ${methodName(s.method)}. ${locked?'These changes are hypothetical. Your fixed sample stays the same.':''}</p>
 <div class="row"><select id="pool" aria-label="Candidate list">${opts({selected:'Selected · '+count(ids.length),entered:'Entered · '+count(r.diff.entered.length),left:'Left · '+count(r.diff.left.length),retained:'Retained · '+count(r.diff.retained.length)},'selected')}</select>
 <select id="members" aria-label="Choose an ID"></select></div>
 <form class="line" id="specific"><input id="detailID" placeholder="${sim?'Source ID/trial':'Source ID'}" required maxlength="36" aria-label="Inspect by ID" aria-describedby="idHelp"><button>Inspect ID</button></form>
 <div class="small" id="idHelp">${hint}</div><div id="single" aria-live="polite"></div></div>`)
 let gen=0
 async function load(id){
   const req=++gen
   $('#single').textContent=id?'Loading photometry…':'No '+unit+' in this list. Choose another list or enter an ID.'
   if(!id)return
   try{
    const d=await api('detail',{...s,id})
    if(req!==gen||token!==rev||!$('#single'))return
    const z=s.ref==='z'?d.z:d.zchi2
    const inRange=ok(z)&&z>=W[s.b][0]&&z<W[s.b][1]
    const fitStatus=!d.detected?'Below the detection threshold':!d.eligible?'Excluded by photometry cuts':cats[d.group]
    const checks=sim?[]:flags(d)
    $('#single').innerHTML=`<h3>${esc(d.id)} · ${ids.includes(d.id)?'in selected sample':'outside selected sample'}</h3>
    ${sim?`<p>Reference z = ${fmt(z,4)} (${refName()}) · ${inRange?'in':'outside'} target range · sampling weight ${weightText(d.w)}</p>`:`<p>Observed source${checks.length?' · '+checks.map(esc).join(' · '):''}</p>${checks.length?skyReasons(d):''}`}
    <p class="small">${locked?('Reapplying the current rules would '+(d.selected?'select':'exclude')+' this '+(sim?'observation':'source')+'. '):'Current rules · '}${fitStatus}${d.good?' · peak z '+fmt(d.peak,3)+' · integrated weight '+pc(d.q):''}</p>
    ${d.good?`<div class="row small"><span class="good">━ Redshift density · ${currentPrior}</span>${s.prior!=='Flat'?'<span style="color:var(--purple)">┄ Flat</span>':''}</div><div class="chart" style="height:158px"><canvas id="onepdf" aria-label="Estimated redshift density. The shaded region is the target range."></canvas></div><p class="small">The shaded range is ${esc(selectionRange(s))}. Integrated weight is the share of the fitted distribution in this range. Its calibration is unknown.</p>`:noFit(d)}
    <h4>${sim?'Simulated':'Measured'} Roman fluxes</h4>
    ${fluxTable(d)}
    ${sim?'<details><summary>'+(meta.demo?'Toy fluxes':'COSMOS2025 photometry')+' and simulated noise</summary>'+table(['Input band','Flux (nJy)','1σ (nJy)'],d.input.bands.map((k,i)=>[k,fmt(d.input.flux[i]),fmt(d.input.err[i])]))+table(['Roman band','Before noise (nJy)','Noise (nJy)'],B.map((k,i)=>[k,fmt(d.cleanFlux[i]),fmt(d.noise[i])]))+'</details>':''}`
    if(d.good)density($('#onepdf'),d)
   }catch(e){if($('#single')&&req===gen)$('#single').textContent='Could not load this ID. Check the '+(sim?'source ID and trial number':'source ID for this field')+' or choose an entry above.'}
 }
 const rebuild=()=>{
   const list=pools[$('#pool').value]
   $('#members').innerHTML=list.map(k=>`<option>${esc(k)}</option>`).join('')
   load(list[0])
 }
 $('#pool').onchange=rebuild;$('#members').onchange=e=>load(e.target.value)
 $('#specific').onsubmit=e=>{e.preventDefault();load($('#detailID').value.trim().toUpperCase())}
 rebuild()
}
function more(){
 stopPlay()
 const ready=!busy&&(page!=='sky'||(V.d&&AtlasSky.capture()?.id===V.pick))
 const label={sky:'Sky viewer',selection:'Selection',population:'Population'}[page]
 const q=page==='population'&&V.lock?V.lock:s
 modal('Snapshots and candidates',`<div class="analysisNote">
 <div class="sampleRecipe"><b>${label} · ${names[s.name]}</b><p>${B[s.b]} dropout · ${esc(selectionRange(s))}</p>
 <p>Selected by ${esc(selectionRecipe(q))}</p>
 ${page==='population'?'<p>Estimated with '+methodName(s.method)+' · EM step '+V.step+'</p>':''}</div>
 <button id="inspectList" ${ready?'':'disabled'}>Inspect selected ${observationUnit()} and changes</button>
 <p>Save this view’s settings, selected ${observationUnit()} and results in a JSON file. Restore a snapshot here to replace only ${label}. Other views stay unchanged.</p>
 <div class="line"><button id="save" class="primary" ${ready?'':'disabled'}>Export snapshot ↓</button><label class="button" tabindex="0" role="button" id="openUpload">Restore snapshot ↑<input hidden type="file" accept=".json" id="upload"></label></div>
 ${ready?'':'<p class="small">Reopen this menu after the view finishes loading to inspect or export.</p>'}
 <p id="ioStatus" role="status"></p>
 <p class="small">Snapshots keep the Atlas 3.1 file format. Restore a file from this view (up to 36 MB). The data and candidate list must match the local calculation.</p></div>`)
 $('#openUpload').onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();$('#upload').click()}}
 $('#inspectList').onclick=review
 $('#save').onclick=saveView
 $('#upload').onchange=e=>restoreView(e.target.files[0])
}
const checkId=()=>page==='population'?V.track.rows[V.step].mask:null
async function saveView(){
 const token=rev
 $('#save').disabled=true;$('#ioStatus').textContent='Verifying the selected '+observationUnit()+' before export…'
 try{
   const p=currentRequest(),map=page==='sky'?AtlasSky.capture():null
   const prefs=Object.fromEntries(['tab','pick','filter','metric','custom','axis','extra','optional','step'].map(k=>[k,V[k]]))
   const r=await api('snapshot',p)
   if(rev!==token||!$('#save')||(checkId()&&checkId()!==r.proof.mask))throw Error('The selection changed. Reopen this menu and try again.')
   const file={format:'Atlas 3.1',view:page,prefs,map,settings:r.settings,lock:r.lock,proof:r.proof,result:r}
   if(V.optional)file.smooth=meta.smooth[s.method]
   const url=URL.createObjectURL(new Blob([JSON.stringify(file)],{type:'application/json'})),a=document.createElement('a')
   a.href=url;a.download='Atlas31-'+page+'-'+s.name+'-'+B[s.b]+'.json';a.click();setTimeout(()=>URL.revokeObjectURL(url),5000)
   closeModal();notify('Snapshot exported')
 }catch(e){if($('#ioStatus'))$('#ioStatus').textContent='Could not export this snapshot. Check the local server and try again.'}
}
async function restoreView(file){
 if(!file)return
 const token=rev
 try{
  if($('#ioStatus'))$('#ioStatus').textContent='Checking the file and recalculating the selection…'
  if(file.size>36e6)throw Error()
  const f=JSON.parse(await file.text()),{view:k,map,prefs:q,settings:p,lock,proof}=f
  if(f.format!=='Atlas 3.1'||k!==page||!p||!proof||!q||k!=='population'&&lock)throw Error()
  if(k==='sky'&&(!real(p.name)||!AtlasSky.validView(map,regional(p.name))||map.id!==q.pick))throw Error()
  if(k==='selection'&&real(p.name))throw Error()
  if(!['photo','fit','color'].includes(q.tab)||![1,2,3,4].includes(q.filter)||!['recall','recovery'].includes(q.axis))throw Error()
  if(q.metric&&!['kl','mean','meanBias','tail','tailBias','objective'].includes(q.metric))throw Error()
  if(k!=='population'&&!['EM','Flat'].includes(p.prior))throw Error()
  const r=await api('snapshot',{...p,lock})
  if(JSON.stringify(r.proof)!==JSON.stringify(proof)||JSON.stringify(r.full)!==JSON.stringify(f.result.full))throw Error()
  if(k==='population'){
    const iter=p.prior==='Flat'?0:p.prior==='EM'?r.hist.steps:+p.prior
    if(iter!==q.step||!Number.isInteger(iter))throw Error()
  }
  if(k==='sky')await api('detail',{...r.settings,id:map.id})
  if(token!==rev||!$('#modal').open)return
  views[k]={...newView(k),s:r.settings,lock:r.lock,proof:lock?r.proof:null,restore:map,tab:q.tab,pick:map?.id||'',filter:q.filter,step:q.step,metric:q.metric,axis:q.axis,optional:!!q.optional,custom:!!q.custom,extra:!!q.extra}
  if(k==='sky')AtlasSky.dispose()
  closeModal();openPage(k);notify('Selection verified. Snapshot restored.')
 }catch(e){if($('#ioStatus'))$('#ioStatus').textContent='Cannot restore. Choose an unchanged snapshot from this view and dataset release. The current view is unchanged.'}
}
