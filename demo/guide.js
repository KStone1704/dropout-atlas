'use strict';
const methodLabels=['Best single','Template average','Blue pair','Mixed pair']
const methodNotes=[
 'Fit each of eight analytic shapes independently. Keep the best likelihood at each redshift.',
 'Fit each amplitude separately, then average all eight likelihoods with equal template weights.',
 'Fit a nonnegative mixture of two 121.6 nm break templates with different slopes.',
 'Fit a nonnegative combination of one 121.6 nm break and one 400 nm break template.'
]
function methodName(i){return methodLabels[i]}
function tip(t){return 'data-tip="'+esc(t)+'" aria-description="'+esc(t)+'"'}
const refLabels={model:'Input redshift'}
const photLabels=()=>({clean:'All detections',evidence:'Require depth'})
const ruleLabels={mode:'Peak in range',q:'Integrated weight'}
function colorNames(q){
 const b=q.b
 return {x:B[b+1]+' − '+B[b+2],y:B[b]+' − '+B[b+1],blue:B.slice(0,b).join(', ')}
}
function ruleLabel(k,q){
 const {x,y,blue}=colorNames(q)
 const b=q.b
 return {
  b0:[y+' >','Minimum dropout color in magnitudes. The source must also lie above the sloping line.'],
  xmax:[x+' <','Maximum color of the two redder filters in magnitudes.'],
  a:['Diagonal slope','Tilt the color cut. '+y+' must exceed this slope times ('+x+') plus the intercept.'],
  b1:['Intercept (mag)','Height of the sloping cut in '+y+' where '+x+' is zero.'],
  tau:['Fit weight >','Require more than this fraction of the fitted redshift distribution inside the target range. The weight is uncalibrated.'],
  primary:[B[b+1]+' S/N ≥','Minimum flux divided by its 1σ uncertainty in the first redder band.'],
  secondary:[B[b+2]+' S/N ≥','Minimum signal-to-noise ratio in the second redder band.'],
  veto:[b===1?'F062 S/N <':'Bluer S/N <',b?'Each of '+blue+' must have a valid flux with signal-to-noise below this value.':'No bluer filter is available for F062. This setting has no effect.'],
  k:['Flux limit (σ)','Use at least this many times the '+B[b]+' uncertainty when computing '+y+'. Only this color uses the limit. The fit keeps signed flux.']
 }[k]
}
function guideTip(key){
 return ({
  name:real(s.name)?'A synthetic sky. Choose a marked source to inspect its photometry.':'Four noisy observations per galaxy in a separate synthetic sample.',
  domain:'Replace the sample and load the prior learned in that dataset. No simulation prior is transferred to the sky.',
  b:'The validation controls use F087. Changing bands restores default cuts and peak selection.',
  window:'The lower boundary is included. The upper boundary is excluded.',
  method:methodNotes[s.method]+(page==='population'?' This changes inference on fixed Template average candidates.':''),
  prior:'Flat assigns equal mass to equal redshift intervals. Sky EM uses the final prior learned on the field sample at Δz = 1 and reapplies the rule.',
  quality:'Require depth checks both red bands, dropout depth and blue coverage.',
  ref:'Input redshift of the simulated galaxy. This value never enters a photo-z fit.',
  rule:'Peak uses the highest point. Weight integrates the normalized score over the target interval. A weight rule used alone ignores the color vote.',
  sample:'These are fixed F087 lists selected with Flat Template average. Changing the list replaces the sample.',
  members:'Selection uses a Flat prior. Prior updates never remove candidates from the active Population sample.',
  width:'Adjust how finely the parent prior is learned. All N(z) stacks are still evaluated in bins of 0.25.'
 })[key]||'View the scientific definitions.'
}
function fitGuide(){
 return `<p>Use all six signed fluxes. Fit eight analytic templates or a pair of shapes over 0 ≤ z ≤ 15 with Δz = 0.025. The filters are approximate top hats. Each fit uses independent Gaussian errors.</p>
 <div class="methods32">${methodLabels.map((t,i)=>`<div><b class="${s.method===i?'good':''}">${t}</b><span>${methodNotes[i]}</span></div>`).join('')}</div>
 <p>Optimize the nonnegative brightness at each redshift. Template average marginalizes over template identity. The pair fits optimize two nonnegative coefficients. After applying the prior, normalize the curve to unit area.</p>`
}
function simulationGuide(){
 return `<p>Simulate four independent noise draws for each of 640 galaxies. Keep all four together in a validation fold. Their known input redshifts provide the reference. The two families span a range of continuum slopes and break strengths.</p>
 <p>Detection requires the quadrature sum of positive band signal-to-noise ratios to reach ${meta.threshold}. Metrics use equal weights per draw. Recall counts detected targets in the denominator. End-to-end recall includes missed detections.</p>
 <p class="guideCaution">The source mix, depth and spectra are illustrative. These rates cannot measure the performance of a survey.</p>`
}
function qualityGuide(){
 return `<p>All detections have six signed flux measurements. Require depth also asks for S/N ≥ 3 in both redder bands, a 2σ limit deep enough to assess the default break and a usable bluer band if one exists.</p>`
}
function priorGuide(){
 return `<p>Flat assigns equal mass to equal redshift intervals. EM estimates a piecewise-constant prior from all detections in the chosen dataset. Only the selected sources contribute to the displayed N(z).</p>
 <p>Reweight each source’s original likelihood by the current prior, normalize, and average the bin masses over the parent sample. Repeat until the L1 change drops below 10⁻⁵ or 300 updates have run.</p>
 <p>EM maximizes the sum of the log marginal likelihoods of the photometry. Compare the stacked redshift distribution of the same candidates with the input histogram in bins of width 0.25. The reference never enters the updates.</p>
 <p>KL is measured from the reference to the stack in nats, with model probabilities floored at 10⁻¹⁵ for the logarithm. A better fit to the parent need not improve KL for selected galaxies.</p>`
}
function colorGuide(){
 const q=s,b=q.b,{x,y,blue}=colorNames(q)
 return `<p>A Lyman break can suppress light in ${B[b]} relative to ${B[b+1]}. This search uses two AB magnitude differences. Red colors can have other causes, including dust or a break at lower redshift.</p>
 <div class="guideFormula"><span style="color:var(--gold)">${y} &gt; ${q.b0}</span><br><span style="color:var(--aqua)">${x} &lt; ${q.xmax}</span><br><span style="color:var(--purple)">${y} &gt; ${q.a} × (${x}) + (${q.b1})</span></div>
 <p>${B[b+1]} and ${B[b+2]} need signal-to-noise ratios (S/N) of at least ${q.primary} and ${q.secondary}, respectively. ${b?'Each bluer band ('+blue+') must be measured with S/N below '+q.veto+'.':'F062 has no bluer filter to check.'}</p>
 <details><summary>Limits, missing flux and the color plot</summary>
 <p>Compute each color as −2.5 log₁₀(first flux / second flux). For the dropout color only, use the larger of the ${B[b]} flux and ${q.k} times its 1σ uncertainty. An up arrow on a highlighted source marks a lower limit. A nonpositive denominator makes the color undefined.</p>
 <p>A valid faint or negative flux still constrains a fit. A missing measurement supplies no such constraint. The color selection needs every band from F062 through ${B[b+2]}. The shaded region represents only the three color inequalities. Points need all required measurements, defined colors and coordinates inside the plotted limits to be visible. Counts also include candidates off the plot.</p></details>`
}
function rangeGuide(){
 const q=s
 return `<p>For the ${B[q.b]} dropout, use <b>${W[q.b].join(' ≤ z &lt; ')}</b>. A target in the simulation has its reference redshift in this range. Use Input model to reveal the field source’s simulated redshift.</p>
 <p><b>Peak in range</b> tests whether the highest point of the fitted redshift distribution is in the interval. Ties use the lowest redshift.</p>
 <p><b>Integrated weight</b> tests whether the fraction inside the interval is strictly greater than ${q.tau} (${pc(q.tau,1)}). A broad curve can peak inside and still put most of its weight outside.</p>
 <div class="guideFormula">Integrated weight = ∫<sub>${W[q.b][0]}</sub><sup>${W[q.b][1]}</sup> p(z) dz　where ∫<sub>0</sub><sup>15</sup> p(z) dz = 1</div>
 <p class="guideCaution">This is relative model support. It has no established calibration as a probability that the source is a target.</p>
 <p>The validation controls use F087. Other bands are exploratory. Weight uses linear interpolation of the density up to the exact upper boundary, including any fractional cell.</p>`
}
function fieldGuide(){
 return `<p>Explore a synthetic field with an independent set of galaxies. Image brightness follows their six noisy band fluxes. The stars, faint background, shapes and coordinates are for display only. Click a marker for its measurements, then choose Input model to check the generating redshift.</p>
 <p>Only the validation sample displays population reference metrics. The synthetic field is treated as unlabeled when fitting N(z).</p>`
}
function showGuide(key){
 const obs=real(s.name),pop=page==='population'
 const paths=`<p><b>Original union</b> accepts color cuts OR a peak in range. <b>${sampleLabel('F')}</b> is the F₂-tuned rule. Both presets use Template average with a Flat prior. The weight threshold is tuned within 19 alternatives on the validation sample.</p>
 <p>Intersection requires both tests. Color only and Fit only each require the other test to fail or be unavailable. In Sky viewer, the legend filters the current list. The diagram also shows the other measured colors in gray.</p>
 <p>Tabs retain independent settings. Test in Selection copies compatible cuts to the census. Use in Population opens a matching preset sample. Candidates stay fixed as the prior changes. Reset view restores one tab. Restart demo resets all three.</p>`
 const topics=[
 ['name',obs?'Synthetic field':'Simulated Roman photometry',obs?fieldGuide():simulationGuide()],
 ...(obs?[]:[['ref','Input redshifts',simulationGuide()]]),
 ['members',pop?'Sample selection':'How the selections combine',paths],
 ['b','Color cuts and signal-to-noise',colorGuide()],
 ['quality','Photometry cuts and depth',qualityGuide()],
 ['method','Template fitting methods',fitGuide()],
 ['rule','Target range and template selection',rangeGuide()],
 ['prior','Redshift prior and EM',priorGuide()]]
 const first=({window:'rule',sample:'members',width:'prior',domain:'name'})[key]||key||(pop?'members':'name')
 // Put the requested setting in sight on a small projection screen.
 const start=topics.findIndex(([k])=>k===first)
 if(start>0)topics.unshift(...topics.splice(start,1))
 modal('Guide to these settings',`<div class="guideIntro"><b>${obs?'Synthetic field':'Validation sample'}</b>　${B[s.b]} dropout · ${W[s.b].join(' ≤ z &lt; ')}</div><div class="guideTopics">${topics.map(([id,title,html])=>`<details data-section="${id}" ${id===first?'open':''}><summary>${title}</summary><div>${html}</div></details>`).join('')}</div>`)
 const all=$$('.guideTopics > details')
 for(const d of all)d.addEventListener('toggle',()=>{if(d.open){for(const other of all)if(other!==d)other.open=false; if(d.getBoundingClientRect().top<$('#modal .dialoghead').getBoundingClientRect().bottom||d.getBoundingClientRect().top>innerHeight*.48)$('#modal').scrollTop=d.offsetTop-$('#modal .dialoghead').offsetHeight-6}})
}
function enableHelp(){
 const hover=document.createElement('div')
 hover.id='shortHelp';hover.role='tooltip';hover.hidden=true
 document.body.append(hover)
 let job,active,activated=null
 const hide=()=>{clearTimeout(job);hover.hidden=true;active=null}
 const show=(target,delay)=>{
   const a=target.closest('[data-tip]')
   if(!a||active===a)return
   hide();active=a
   job=setTimeout(()=>{
     if(!a.isConnected||!a.getClientRects().length||!a.dataset.tip)return hide()
     const parent=a.closest('dialog')||document.body
     parent.append(hover)
     hover.textContent=a.dataset.tip;hover.hidden=false
     const rect=a.getBoundingClientRect(),w=hover.offsetWidth,h=hover.offsetHeight
     hover.style.left=clamp(rect.left+(rect.width-w)/2,8,innerWidth-w-8)+'px'
     hover.style.top=(rect.bottom+h+14<innerHeight?rect.bottom+7:Math.max(6,rect.top-h-7))+'px'
   },delay)
 }
 // Re-rendering a button below a stationary pointer can fire a second pointerover.
 // Hide its hint until the pointer actually leaves the activated control.
 document.addEventListener('pointerdown',e=>{
   const el=e.target.closest('[data-tip],button,input,select')||e.target
   activated=el.getBoundingClientRect()
   hide()
 },true)
 document.addEventListener('pointermove',e=>{
   if(!activated)return
   const {left,right,top,bottom}=activated
   if(e.clientX<left||e.clientX>right||e.clientY<top||e.clientY>bottom){
     activated=null
     if(e.pointerType==='mouse'&&e.buttons===0)show(e.target,470)
   }
 })
 document.addEventListener('pointerover',e=>{if(!activated&&e.pointerType==='mouse'&&e.buttons===0)show(e.target,470)})
 document.addEventListener('pointerout',e=>{if(active&&!active.contains(e.relatedTarget))hide()})
 document.addEventListener('focusin',e=>{if(!activated&&e.target.matches(':focus-visible'))show(e.target,360)})
 document.addEventListener('keydown',()=>{activated=null;hide()},true)
 for(const e of ['click','focusout','scroll','change'])document.addEventListener(e,hide,true)
 window.addEventListener('resize',hide)
 document.querySelector('#modal').addEventListener('close',hide)
 document.querySelector('#guide').onclick=()=>showGuide()
}
