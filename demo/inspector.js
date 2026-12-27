'use strict';
// Display labels are derived from the active masks. Slider edits can change the two
// votes without fetching detail again, so use the same live votes as the map.
function skyHelp(label,help,cls=''){
 return `<span class="${cls}" ${tip(help)}>${label}</span>`
}
function skyMethod(){
 return methodName(s.method)
}
function skyRange(){
 return `${W[s.b][0]} ≤ z &lt; ${W[s.b][1]}`
}
function skyWeight(v,digits=1){
 if(!ok(v))return '—'
 const eps=10**-digits
 if(v*100<eps)return '&lt;'+fmt(eps,digits)+'%'
 if(v*100>100-eps)return '&gt;'+fmt(100-eps,digits)+'%'
 return pc(v,digits)
}
function skyPrior(){
 return s.prior==='EM'?'EM prior':'Flat prior'
}
function skyGate(d){
 const failed=[]
 if(s.quality==='evidence'&&!d.evidence)failed.push('depth requirements unmet')
 return d.eligible?'Passes the active photometry cuts.':'Excluded by photometry cuts'+(failed.length?' due to '+failed.join(' and '):'')+'.'
}
function skyChecks(d){
 const checks=[]
 const add=(label,reason)=>checks.push([label,reason])
 const blue=B.slice(0,s.b).map((n,j)=>[n,d.sn?.[j]]).filter(v=>ok(v[1])&&v[1]>=3).sort((u,v)=>v[1]-u[1])
 if(d.conflict)add('Blue conflict'+(blue.length?' · '+blue[0][0]+' '+fmt(blue[0][1],2)+'σ':''),
   'At least one band bluer than '+B[s.b]+' reaches 3σ ('+blue.map(([n,v])=>n+' '+fmt(v,2)+'σ').join(', ')+'). Check foreground light or blending before trusting a high redshift.')
 if(!d.good)add('No fit',skyNoFitReason(d))
 if(d.good&&Math.abs(d.fit.residuals[d.fit.worst])>=5)add('Poor fit','The displayed model has an absolute residual of at least 5σ. This descriptive warning leaves membership unchanged.')
 if(!d.evidence){
  const q=[]
  if(!d.red)q.push('two red bands at ≥3σ')
  if(!d.deep)q.push('a deep enough '+B[s.b]+' measurement')
  if(!d.blue)q.push('a usable bluer band')
  add('Depth check failed','The source lacks '+q.join(' and ')+'. See Selection tests for the exact requirements.')
 }
 if(!s.b)add('No bluer band','F062 is the bluest available filter. No shorter-wavelength measurement can test for residual blue light.')
 if(d.good&&d.valid.includes(false))add('Missing '+B.filter((_,j)=>!d.valid[j]).join(', '),'A missing band supplies neither a flux nor a limit. The template fit omits it.')
 return checks
}
function flags(d){return skyChecks(d).map(x=>x[0])}
function skyReasons(d){
 const list=skyChecks(d)
 return list.length?`<details class="ix-expand" id="sourceChecks"><summary>Why these warnings appear (${list.length})</summary>
 <dl class="ix-defs">${list.map(([a,b])=>`<div><dt>${esc(a)}</dt><dd>${esc(b)}</dd></div>`).join('')}</dl></details>`:''
}
function status(){
 const d=V.d;if(!d)return
 const v=V.groups[d.id]||0,a=skyChecks(d)
 const label=d.eligible?v?cats[v]:'Outside':'Excluded'
 const desc=!d.eligible?skyGate(d):[
  'The source is outside the current selection. See Selection tests for each criterion.',
  'Only the color cuts include this source.',
  'Only the template fit includes this source.',
  'Both color cuts and the template fit include this source.'
 ][v]+' Candidate membership cannot confirm a redshift.'
 $('#title').innerHTML=`${esc(d.id)}${d.v4_id?`<small class="priorID" title="V4 positional match">`+esc(d.v4_id)+`</small>`:""}<span class="tag" ${tip(desc)} style="--tone:${d.eligible?ink[v]:C.rose}">${label}</span>`
 const short=a.length?a.slice(0,2).map(([t,u])=>skyHelp(esc(t),u)).join(' · '):skyHelp('Depth check passed','The red-side detections and dropout depth allow a color check.')
 $('#flags').innerHTML=`<button class="flat ix-summary ${a.length?'warn':''}" id="checkFlags" aria-label="Explain source checks">${short}</button>
 <button class="flat" id="visits" ${tip('Reveal the simulated redshift and compare the noisy measurements with the input fluxes.')}>Input model ↗</button>`
 $('#visits').onclick=()=>nativeFlux(d)
 $('#checkFlags').onclick=()=>{nativeFlux(d);if($('#sourceChecks'))$('#sourceChecks').open=true}
}
function inspector(){
 const d=V.d;if(!d)return;status()
 for(const el of $$('[data-tab]')){
  const on=el.dataset.tab===V.tab
  el.classList.toggle('on',on);el.setAttribute('aria-pressed',String(on))
 }
 if(V.tab==='color')colorPanel(d)
 else if(V.tab==='photo')photometry(d)
 else redshift(d)
 if(s.b!==1||s.prior!=='Flat')return
 const dest=$('#inspect .rules .line, #inspect .ix-actions')||$('#inspect')
 const transferButton=document.createElement('button')
 transferButton.id='toPR'
 transferButton.className='primary small'
 transferButton.textContent='Test in Selection →'
 transferButton.dataset.tip='Copy these cuts and the Flat fitting method to the simulated census.'
 transferButton.setAttribute('aria-description',transferButton.dataset.tip)
 transferButton.onclick=()=>transferSelection()
 dest.append(transferButton)
}
function examples(){
 const e=meta.examples
 modal('Explore a source',`<div class="ix-dialog"><p>Each example resets Sky to its field and dropout band, with default color cuts, Template average, Flat prior and the original union. Other views stay unchanged.</p>
 <div class="exampleList">${Object.entries(e).map(([id,[b,n,t]])=>`<button data-example="${id}"><span class="ix-id">${id} · ${B[b]}</span><strong>${n}</strong><span class="small">${t}</span></button>`).join('')}</div></div>`)
 for(const a of $$('[data-example]'))a.onclick=()=>{
   const id=a.dataset.example
   closeModal();AtlasSky.dispose();views.sky=newView('sky');views.sky.pick=id;views.sky.s=p0(e[id][0],'expansion');openPage('sky')
 }
}
function advanced(){
 const q={...s}, b=s.b
 const legend=['primary','secondary','veto','k']
 modal('Color cuts · Signal and limits',`<div class="ix-dialog ix-thresholds"><p>Signal-to-noise ratio (S/N) is signed flux divided by its uncertainty σ. Both redder bands must pass. ${esc(ruleLabel('veto',q)[1])}</p>
 <div>${legend.map(k=>rule(k,q)).join('')}</div>
 <p>For ${B[b]}, the break color uses the measured flux or the chosen multiple of σ, whichever is larger. With a positive redder flux, this floor makes the break a lower limit. A missing band provides no limit.</p>
 <p class="small">These settings affect the color cuts. The template fit keeps each usable signed flux. The separate depth check keeps its original thresholds.</p>
 <button class="primary" id="accept">Apply color thresholds</button></div>`)
 rules($('#inside'),(k,n)=>q[k]=n,q)
 $('#accept').onclick=()=>{Object.assign(s,q);closeModal();refresh()}
}
function why(d){
 const b=s.b, j=V.events.index.get(d.id)
 const color=colorVote(V.events,j,s),fit=fitVote(V.events,j,s)
 const result=(x,y='Fails')=>x?'<span class="good">Pass</span>':'<span class="warn">'+y+'</span>'
 const val=(x,t)=>ok(x)?fmt(x,Math.abs(x-t)<.001?7:3):'—'
 function test(label,x,op,t,pass,limit=false,present=false){
  const measured=(limit&&ok(x)?'≥ ':'')+val(x,t)
  const cut=ok(t)?op+' '+(label==='Diagonal' ? val(t,x) : t):'—'
  return [label,measured,cut,result(pass&&ok(x),!ok(x)?present?'Undefined':'Missing':limit?'Limit too weak':op==='&lt;'?'Too high':'Too low')]
 }
 const cases=B.slice(0,b).map((v,j)=>test(v+' S/N',d.sn[j],'&lt;',s.veto,d.sn[j]<s.veto))
 for(const [i,v] of [[b+1,s.primary],[b+2,s.secondary]])cases.push(test(B[i]+' S/N',d.sn[i],'≥',v,d.sn[i]>=v))
 const line=ok(d.x)?s.a*d.x+s.b1:null
 cases.push(test('Red color x',d.x,'&lt;',s.xmax,d.x<s.xmax,false,d.valid[b+1]&&d.valid[b+2]),
  test('Break y',d.y,'&gt;',s.b0,d.y>s.b0,d.lim,d.valid[b]&&d.valid[b+1]),
  test('Diagonal',ok(line)?d.y:null,'&gt;',line,d.y>line,d.lim,d.valid[b]&&d.valid[b+1]&&d.valid[b+2]))
 const {x,y}=colorNames(s)
 const absent=B.slice(0,b+3).filter((_,i)=>!d.valid[i])
 const note=[]
 if(absent.length)note.push(`The color rule requires usable measurements in ${absent.join(' and ')}. A missing band supplies no upper limit.`)
 if(d.lim&&ok(d.y))note.push(`The ${B[b]} flux lies below ${s.k}σ. Using ${s.k}σ gives a lower limit on y. If the limit fails either color threshold, the evidence is inconclusive.`)
 if(d.valid[b+1]&&d.flux[b+1]<=0)note.push('The measured '+B[b+1]+' flux is nonpositive, so the break color is undefined.')
 if(d.valid[b+2]&&d.flux[b+2]<=0)note.push('The measured '+B[b+2]+' flux is nonpositive, so the red color is undefined.')
 if(!s.b)note.push('F062 has no bluer band to check.')
 const zRule=s.rule==='mode'?`Peak in range requires ${skyRange()}. The fitted peak is z = ${fmt(d.peak,3)}.`:
   `Integrated weight inside ${skyRange()} is ${val(d.q,s.tau)} (${skyWeight(d.q,2)}). It must exceed ${s.tau}.`
 const depth=[
  [B[b+1]+' and '+B[b+2]+' both ≥3σ',result(d.red)],
  [B[b]+' depth at 2σ ≥ '+fmt(meta.presets[b].b0)+' mag',result(d.deep)],
  ...(b?[['At least one usable bluer band',result(d.blue)]]:[])
 ]
 modal(d.id+' · Selection tests',`<div class="ix-dialog">
 <div class="ix-meta">${skyGate(d)} The color and fit tests are evaluated independently of this filter.</div>
 <h3>Color cuts · ${result(color,!d.required?'Missing required band':!ok(d.x)||!ok(d.y)?'Undefined color':!d.noncolor?'Signal cut failed':d.x>=s.xmax?'Red color too large':d.lim?'Lower limit too weak':'Break too small')}</h3>
 <p class="small">x = ${x} &nbsp;·&nbsp; y = ${y}, in magnitudes. The diagonal requires y &gt; ${s.a} × x ${s.b1<0?'−':'+'} ${Math.abs(s.b1)}.</p>
 ${table(['Test','Value','Required','Result'],cases)}
 ${note.length?'<p>'+note.join(' ')+'</p>':''}
 <h3>Template fit · ${result(fit,!d.good?'No fit':s.rule==='mode'?'Peak outside range':'Weight below or at cut')}</h3>
 <p>${d.good?skyMethod()+' · '+skyPrior()+'. '+zRule:skyNoFitReason(d)}</p>
 <details class="ix-expand"><summary>Depth check · ${d.evidence?'Passed':'Failed'}</summary>${table(['Depth requirement','Result'],depth)}${qualityGuide()}</details>
 ${skyReasons(d)}
 <p class="small">The margin is the vertical difference from the diagonal in magnitudes. For a lower limit, we compare the limit itself to the cut. Neither difference measures statistical significance. Comparisons use unrounded values. Redshift weights depend on the chosen models and prior. A candidate still needs independent confirmation.</p></div>`)
}
function skyMissing(d,i){
 if(!d.valid[i]){
  if(d.coverage&&!d.coverage[i])return ['No coverage','The center pixel has no usable measurement in this filter.']
  if(d.guarded&&!d.guarded[i])return ['Masked pixels','Some pixels in the required '+(i===5?'11 × 11':'17 × 17')+' region around the aperture are unusable.']
  if(d.aperture_mask>=.2)return ['Blended','Neighboring sources mask at least 20% of the aperture.']
  return ['Invalid value','The flux or its positive uncertainty is unavailable.']
 }
 if(d.sn[i]<2)return [d.good?'Used · <2σ':'Valid · <2σ','A measurement below 2σ counts as a non-detection here. '+(d.good?'The fit uses its signed value and uncertainty.':'This source lacks a complete fit.')]
 return d.good?['Used in fit','The fit includes this signed measurement.']:['Valid','This measurement is usable, but the source has no fit.']
}
function missing(d,i){return skyMissing(d,i)[0]}
function skyNoFitReason(d){
 if(!d.detected)return 'The observation falls below the detection threshold.'
 const n=d.valid.filter(Boolean).length
 return 'A fit requires three or more usable bands including F184. This source has '+n+(n===1?' usable band':' usable bands')+(d.valid[5]?'.':', with F184 missing.')
}
function noFit(d){return `<p class="ix-no-fit"><strong class="warn">No fit.</strong> ${skyNoFitReason(d)}</p>`}
function fluxTable(d){
 const head=['Band','Flux (nJy)','± 1σ',skyHelp('S/N','Signed flux divided by its 1σ uncertainty.'),'Status']
 return table(head,B.map((n,i)=>{
  const [t,h]=skyMissing(d,i)
  return [n,...(d.valid[i]?[fmt(d.flux[i]),fmt(d.err[i]),fmt(d.sn[i])]:['—','—','—']),skyHelp(esc(t),h,!d.valid[i]?'warn':d.sn[i]<2?'ix-weak':'')]
 }))
}
function skyModelKey(fit,part=false){
 return `<div class="ix-key"><span>● Measured ± 1σ</span>${fit?'<span class="ix-gold">□ Band model</span><span class="good">━ Model spectrum</span>':''}${part?'<span class="ix-purple">● Selected contribution</span>':''}</div>`
}
// The archive contains a sampled spectrum at the primary fit only.
// Compare the two predictions at the filter pivots without connecting the low-z points.
function relativeHeight(u){
 return ok(u?.logRatio)?'exp('+fmt(u.logRatio,1)+')':ok(u?.relative)?u.relative.toExponential(2):'—'
}
function lowComparison(d){
 if(!d.fit||!ok(d.peak))return 'No fit available'
 if(d.peak<=2.5)return 'Main solution already at z ≤ 2.5'
 if(!ok(d.low?.z)||!Array.isArray(d.low.model)||!d.low.model.some(ok))return 'No positive low-z density at stored precision'
 if(d.low.model.every((v,i)=>v===d.fit.model[i]))return 'Identical band predictions at z = '+fmt(d.low.z,3)
 return null
}
function comparisonTable(d){
 return table(['Band','Flux (nJy)','± 1σ','S/N','Main','Low z'],B.map((n,i)=>{
  const [status,info]=skyMissing(d,i)
  return [skyHelp(n,status+'. '+info),...(d.valid[i]?[fmt(d.flux[i]),fmt(d.err[i]),fmt(d.sn[i])]:['Missing','—','—']),
   '<span class="good">'+fmt(d.fit.model[i])+'</span>','<span class="ix-gold">'+fmt(d.low.model[i])+'</span>']
 }))
}
function photometry(d){
 const unavailable=lowComparison(d),compare=unavailable===null&&!!V.compareLow
 const lowTip='The highest fitted density at z ≤ 2.5 with the current prior. Diamonds show predicted band fluxes in nJy, including predictions for missing bands.'
 const ratioTip='Density at the best low-z solution divided by the density at the main peak. This compares heights, not integrated weights or calibrated odds.'
 const key=d.good?`<div class="ix-key">
 <span>● Measured ± 1σ</span>
 <span class="good" ${tip('Squares give band fluxes in nJy. The line shows the model spectrum at the main peak.')}>${compare?'━□':'□'} Main z = ${fmt(d.peak,3)}</span>
 ${compare?'<span class="ix-gold" '+tip(lowTip)+'>◇ Low z = '+fmt(d.low.z,3)+'</span>':'<span class="good">━ Spectrum</span>'}
 </div>
 <div class="ix-compare">${unavailable?'<span>'+unavailable+'</span>':`<label ${tip(lowTip)}><input id="compareLow" type="checkbox" ${compare?'checked':''}> Show low-z alternative</label>`}${compare?skyHelp('Low-z / main density '+relativeHeight(d.low),ratioTip,'small'):''}</div>`:skyModelKey(false)
 const missingBands=d.valid.includes(false)
 const weak=d.sn.some((n,j)=>d.valid[j]&&n<2)
 const notice=missingBands?'Missing bands have no flux limit.':''
 const weakHint=weak?(d.good?'Signed fluxes below 2σ enter the fit. Model weights are uncalibrated.':'Flux below 2σ is still measured.'):''
 $('#inspect').innerHTML=`${key}
 <div class="chart"><canvas id="sedPlot" role="img" aria-label="Flux density in nanojanskys versus observed wavelength in micrometers. The measurements are tabulated below."></canvas></div>
 <div class="ix-flux">${compare?comparisonTable(d):fluxTable(d)}</div>
 <span class="small">${[notice,weakHint].filter(Boolean).join(' ')||'Synthetic fluxes in nJy.'}</span>
 ${d.good?fitNote(d):noFit(d)}
 <div class="row ix-actions"><button id="native" class="flat small">Input fluxes ↗</button>${d.good?'<button id="basis" class="flat small">Model &amp; residuals ↗</button>':''}</div>`
 drawSED($('#sedPlot'),d,null,compare?d.low.model:null)
 if($('#compareLow'))$('#compareLow').onchange=e=>{
   V.compareLow=e.target.checked
   inspector();$('#compareLow').focus({preventScroll:true})
 }
 $('#native').onclick=()=>nativeFlux(d)
 if(d.good)$('#basis').onclick=()=>basis(d)
}
function nativeFlux(d){
 const rows=B.map((n,i)=>[n,fmt(d.native[i]),fmt(d.noise[i]),fmt(d.flux[i]),fmt(d.err[i])])
 modal(d.id+' · Input model',`<div class="ix-dialog"><p>Input redshift <b>${fmt(d.z,3)}</b> · Fitted peak <b>${fmt(d.peak,3)}</b></p>
 ${skyReasons(d)}
 ${table(['Band','Input','Noise','Measured','1σ'],rows)}
 <p>Fluxes in nJy. Each signed measurement equals the input flux plus one Gaussian noise draw. The fit uses only the six measurements and their errors.</p>
 <p>Combined detection S/N of ${fmt(d.score,1)} exceeds the threshold of ${meta.threshold}. The image renders the noisy catalog with illustrative shapes. The circles give a size reference.</p></div>`)
}
function fitNote(d){
 const f=d.fit, j=f.worst
 const why=s.method===1?'Smallest sum of squared residuals among eight single templates at the Template average peak. The plotted spectrum and largest residual use the conditional average instead.':'Sum of squared standardized residuals of the fitted model at the peak.'
 return `<div class="ix-fitnote">${skyHelp('Weight '+skyWeight(d.q),'Integrated model weight at the current prior. This is uncalibrated.')} · ${skyHelp('Max residual <b class="'+(Math.abs(f.residuals[j])>=3?'warn':'')+'">'+B[j]+' '+sign(f.residuals[j])+'σ</b>','Largest absolute difference between measured and predicted flux in units of the measurement error. A positive value means excess measured light.')} · ${skyHelp((s.method===1?'Best χ² ':'χ² ')+fmt(f.profile,1),why)}</div>`
}
function drawSED(el,d,component=null,low=null){
 const a=canvas(el);if(!a)return
 const {w,h,c,dot,text,line}=a,f=d.fit,values=[0,...(f?.sed||[]),...(f?.model||[]),...(low||[]),...(component?.flux||[])].filter(ok)
 d.valid.forEach((good,j)=>{if(good)values.push(d.flux[j]-d.err[j],d.flux[j]+d.err[j])})
 if(!d.valid.some(Boolean)){text('No usable bands to plot',w/2,h/2);return}
 const lo=Math.min(...values),hi=Math.max(...values,lo+1)
 const ticks=Array.from({length:4},(_,i)=>lo+(hi-lo)*i/3)
 const labels=ticks.map(v=>Math.abs(v)>=1e5?v.toExponential(1):fmt(v,hi-lo<3?2:hi-lo<9?1:0))
 const start=Math.max(46,...labels.map(t=>Math.ceil(c.measureText(t).width+10)))
 const X=u=>start+3+(u-.45)*(w-start-17)/1.58,Y=v=>h-28-(v-lo)*(h-56)/(hi-lo)
 ticks.forEach((v,i)=>{line(start,Y(v),w-7,Y(v));text(labels[i],start-5,Y(v),C.muted,'right')})
 line(start,Y(0),w-7,Y(0),'#4e6381')
 text('Flux (nJy)',3,9,C.muted,'left');text('Observed wavelength (µm)',w-7,9,C.muted,'right')
 if(f?.wave&&f.sed)for(let i=1;i<f.wave.length;i++)line(X(f.wave[i-1]),Y(f.sed[i-1]),X(f.wave[i]),Y(f.sed[i]),el.id==='sedPlot'?'#5cd5c4af':C.aqua,1.7)
 const px=meta.config.pivot.map(u=>X(u/1000))
 for(let j=0;j<6;j++){
   const x=px[j]
   text(fmt(meta.config.pivot[j]/1000),x,h-9)
   if(ok(f?.model[j])){
     c.strokeStyle=el.id==='sedPlot'?C.aqua:C.gold;c.lineWidth=2.1
     c.strokeRect(x-5,Y(f.model[j])-5,10,10)
   }
   if(ok(low?.[j])){
     const y=Y(low[j])
     c.beginPath();c.moveTo(x,y-8);c.lineTo(x+8,y);c.lineTo(x,y+8);c.lineTo(x-8,y);c.closePath()
     c.strokeStyle='#09131f';c.lineWidth=4;c.stroke()
     c.strokeStyle=C.gold;c.lineWidth=2.2;c.stroke()
   }
   if(component)dot(x,Y(component.flux[j]),4,C.purple)
   // Draw signed measurements last so a coincident prediction cannot hide them.
   if(d.valid[j]){
     const y=Y(d.flux[j]),u=Y(d.flux[j]+d.err[j]),v=Y(d.flux[j]-d.err[j])
     line(x,u,x,v,'#08121fc4',3);line(x,u,x,v,C.fg,1.6)
     line(x-3.5,u,x+3.5,u,C.fg,1.4);line(x-3.5,v,x+3.5,v,C.fg,1.4)
     dot(x,y,3.5,C.fg,'#091421',1)
   }
 }
}
function basis(d){
 const f=d.fit, one=s.method===0,avg=s.method===1, pieces=f.basis.length
 const intro=one?'The single best-fitting spectrum supplies all predicted light at this redshift.':avg?
  'The prediction averages the individually scaled templates using their relative likelihoods at this redshift.':
  'The fit adds spectra with non-negative coefficients. Different mixtures can give similar fluxes.'
 const alternative=(q,t)=>q?`${t}<br>z = ${fmt(q.z,3)}`:t
 modal(d.id+' · Model and residuals',`<div class="ix-dialog ix-model">
 <p><b>${skyMethod()} · peak z = ${fmt(d.peak,3)}.</b> ${intro}</p>
 ${pieces?`<label class="field"><span>Template contribution</span><select id="part">${opts(f.basis.map(x=>x.name),0)}</select></label>`:'<p>No nonzero template contributes to this prediction.</p>'}
 <div class="chart ix-piece"><canvas id="piece" role="img" aria-label="Observed and predicted flux, with contributions from the selected template"></canvas></div>
 ${skyModelKey(true,pieces>0)}
 <div id="coeff" class="ix-meta"></div>
 <div id="ix-bandmodels"></div>
 <p><b>Residual r</b> = (measured − model) / σ. Positive means more observed light than predicted. Orange values have |r| ≥ 3. The squared residuals sum to <b>${fmt(f.chi,1)}</b> across ${d.valid.filter(Boolean).length} usable bands. A missing measurement has no residual. ${avg?'Best χ² ('+fmt(f.profile,2)+') uses the best single template at the peak. The residuals here use the conditional template average.':''}</p>
 <details class="ix-expand"><summary>How do the templates add up?</summary>
 <p>The line is the predicted spectrum at the fitted peak. Squares give flux through each filter, including predictions in missing bands. The selected column shows one template’s contribution in nJy. Summing that column over templates gives the model.</p>
 <p>${avg?'The coefficient is the fitted amplitude times the template’s normalized weight. The weight describes relative support at this redshift. It does not measure the fraction of the light in each filter.':one?'The coefficient scales the best-fitting template. Its conditional weight is one.':'Each coefficient scales a library spectrum and depends on its normalization. It need not fall between zero and one.'} ${avg?'The residuals describe the averaged prediction. Template likelihoods use their own fitted residuals.':''}</p></details>
 <details class="ix-expand"><summary>Compare predicted fluxes at other redshifts</summary>
 <p>All columns use nJy. The low-z column maximizes density for z ≤ 2.5. The other peak is the strongest separate local maximum at least 0.5 in z from the main peak. A dash means no positive solution was available.</p>
 ${table(['Band','Main peak',alternative(d.low,'Low z'),alternative(d.secondary,'Other peak')],B.map((n,i)=>[n,fmt(f.model[i]),fmt(d.low?.model[i]),fmt(d.secondary?.model[i])]))}</details>
 </div>`)
 const change=()=>{
  const u=pieces?f.basis[+$('#part').value]:null
  $('#coeff').textContent=u?'Coefficient '+u.coefficient.toPrecision(4)+(s.method<2?' · template weight '+u.value.toPrecision(4):''):''
  $('#ix-bandmodels').innerHTML=table(['Band','Data (nJy)','Model (nJy)','Residual (σ)','Selected (nJy)'],B.map((n,i)=>[
    n,fmt(d.flux[i]),fmt(f.model[i]),ok(f.residuals[i])?`<span class="${Math.abs(f.residuals[i])>=3?'warn':''}">${sign(f.residuals[i])}</span>`:'—',fmt(u?.flux[i])]))
  drawSED($('#piece'),d,u)
 }
 if(pieces)$('#part').onchange=change
 change()
}
function density(el,d){
 const frame=canvas(el);if(!frame)return
 const {w,h,c,line,text}=frame
 const X=z=>38+(w-53)*z/15,vals=d.distribution.flat(),flat=d.flat
 const top=Math.max(...vals,...flat)
 const y=v=>h-25-(h-41)*v/top
 c.fillStyle='#60e4cf1f';c.fillRect(X(W[s.b][0]),8,X(W[s.b][1])-X(W[s.b][0]),h-33)
 for(let i=0;i<=3;i++){let v=top*i/3;line(X(0),y(v),X(15),y(v));text(fmt(v,top<.5?2:1),34,y(v),C.muted,'right')}
 for(let i=0;i<=15;i+=3)text(i,X(i),h-9)
 text('z',X(7.5),h-9)
 const curve=(p,split,color,dash=[])=>{
   c.beginPath();p.forEach((v,i)=>c.lineTo(X(.025*(split?i-Math.floor(i/11):i)),y(v)))
   c.strokeStyle=color;c.lineWidth=2;c.setLineDash(dash);c.stroke();c.setLineDash([])
 }
 if(s.prior!=='Flat')curve(flat,false,C.purple,[4,4])
 curve(vals,true,C.aqua)
}
function redshift(d){
 if(!d.good){
  $('#inspect').innerHTML=noFit(d)+fluxTable(d)+'<p class="small">Available measurements can still inform the color cuts. A missing measurement provides no upper limit.</p>'
  return
 }
 const other=(t,u)=>[t,fmt(u?.z,3),relativeHeight(u)]
 const edges=[d.step?'Peak on a prior boundary.':'',d.edge?'Maximum at a grid endpoint.':'',d.tied?'Tied peaks. Lowest z shown.':''].filter(Boolean).join(' ')
 $('#inspect').innerHTML=`<div class="ix-values">
 <span ${tip('Redshift at the highest point of the fitted density. The mean uses the full distribution.')}><small>Peak z</small><b>${fmt(d.peak,3)}</b></span>
 <span ${tip('Integrated weight is the area under the fitted density inside the shaded redshift range. The full curve has area one. This fraction has no established probability calibration.')}><small>Weight in range</small><b>${skyWeight(d.q)}</b></span>
 <span ${tip('Integrated weight from z = 0 through 2.5. This is the model’s low-redshift contribution.')}><small>Weight at z ≤ 2.5</small><b>${skyWeight(d.tail)}</b></span></div>
 <div class="ix-key"><span class="good">━ Density · ${s.prior} prior</span>${s.prior!=='Flat'?'<span class="ix-purple">┄ Flat prior</span>':''}<span>Mean z ${fmt(d.mean,2)}</span></div>
 <div class="chart"><canvas id="pdfPlot" role="img" aria-label="Fitted density per unit redshift from 0 to 15. The highlighted range runs from ${W[s.b][0]} to ${W[s.b][1]}."></canvas></div>
 <div class="ix-key"><span class="ix-shade">Target ${skyRange()}</span><button class="flat" id="readPDF">How to read this ↗</button></div>
 <div class="small">${edges?' <span class="warn">'+edges+'</span> ':''}Model weights are uncalibrated. Inspect the fit residuals.</div>
 ${table(['Comparison','Redshift z',skyHelp('Relative density','Density at the listed redshift divided by density at the main peak. This ratio compares heights, not areas.')],[other('Other peak, |Δz| ≥ 0.5',d.secondary),other('Best outside range',d.outside),other('Best at z ≤ 2.5',d.low)])}
 ${fitNote(d)}<div class="row ix-actions"><button id="compare" class="flat small">Compare fits ↗</button><button id="basis" class="flat small">Model &amp; residuals ↗</button></div>`
 density($('#pdfPlot'),d)
 $('#basis').onclick=()=>basis(d)
 $('#readPDF').onclick=()=>modal('Reading the redshift distribution',`<div class="ix-dialog">
 <p>${skyMethod()} · ${skyPrior()}. The curve shows density per unit redshift z. Its total area is one. Density can exceed one, especially at a narrow peak.</p>
 <p><strong>Weight in range</strong> is the shaded area over ${skyRange()}. The area at z ≤ 2.5 tests a low-redshift interpretation. These are model-dependent fractions. Even a value near 100% can accompany large residuals or blue light that contradicts a dropout.</p>
 <p><strong>Peak z</strong> is the highest point. <strong>Mean z</strong> averages over the full curve. The peak can be inside a range that holds little area. The peak ratio divides each listed density by the maximum. A value of 1 means equal heights. Each restricted search may include the main peak if the peak lies in its range.</p>
 <p>The other peak must be a separate local maximum at least 0.5 away in z. A dash indicates no positive value in that comparison. When a constrained range has only zeros at stored precision, we compare log scores with the same prior. The ratio exp(Δ) reports the difference Δ in natural log density. This changes only the comparison. The grid runs from 0 to 15 in steps of 0.025. An endpoint maximum may mean the grid truncates a solution.</p>
 <details class="ix-expand"><summary>How does the prior affect the curve?</summary>${priorGuide()}<p>At an EM bin edge the two sides can differ. The highest side defines the peak. Equal maxima use the smallest z.</p></details></div>`)
 $('#compare').onclick=()=>modal(d.id+' · Compare fits',`<div class="ix-dialog">
 <p>Flat prior for all four methods · weight in ${skyRange()}. All four fits use the same measurements. Shared assumptions can make them agree even when the redshift is wrong.</p>
 ${table(['Method','Peak z','Weight in range'],meta.methods.map((m,i)=>[methodName(i),fmt(d.others[i]?.peak,3),skyWeight(d.others[i]?.q,2)]))}
 <p>The comparison holds the prior flat. Only Template average has a field EM prior.</p>
 <details class="ix-expand"><summary>How do these four methods differ?</summary>${fitGuide()}</details></div>`)
}
