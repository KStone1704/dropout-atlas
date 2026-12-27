'use strict';
// All method keys, numeric settings, and snapshot identifiers remain the V3.1 ones.
const methodLabels=['Best single','Template average','FSPS mixture','FSPS + Larson']
const methodNotes=[
 'Fit the brightness of each COSMOS template at every redshift. Keep the single template with the lowest χ² there.',
 'At each redshift, average the likelihoods of 31 COSMOS templates after fitting each brightness. Each template starts with equal weight.',
 'Fit a non-negative combination of 12 FSPS spectra at each redshift. Several templates can contribute at once.',
 'Fit a non-negative combination of the same 12 FSPS spectra and six young-galaxy spectra from Larson et al.'
]
function methodName(i){return methodLabels[i]}
function tip(t){return 'data-tip="'+esc(t)+'" aria-description="'+esc(t)+'"'}
const refLabels={z:'PDF median',zchi2:'Minimum χ²'}
const photLabels=observed=>observed?{clean:'Exclude detector matches',raw:'All detections',evidence:'Require depth'}:{clean:'All detections',evidence:'Require depth'}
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
function dataHint(){
 if(meta.demo)return 'Generated locally. No observed sources. Each of 128 synthetic objects has four independent noise draws.'
 if(real(s.name))return {
  expansion:'Observed Roman mosaic from four image tiles. Later visits check for matches in sky and detector coordinates.',
  real:'Observed Roman crop with extended checks across visits. Its segmentation differs from the mosaic.',
  legacy:'Same crop photometry. Apply only the original single-tile detector check when excluding matches.',
  interior:'Same mosaic photometry. Exclude matches using only the original inner area of the follow-up images.'
 }[s.name]
 return {
  virtual:'Use the COSMOS2025 median photometric redshift to set absorption in the synthetic spectrum. Simulate four noisy observations per source.',
  virtual_alt:'Infer the spectrum from photometry alone. The four noise realizations use the same sources and random numbers as the four-trial photo-z simulation.',
  validation_k8:'Same photo-z constraint and sources. Realizations 1–4 repeat the four-observation simulation exactly. Only 5–8 add new noise.'
 }[s.name]
}
function guideTip(key){
 const observed=real(s.name),q=s.b
 return ({
  name:dataHint(),
  b:'Choose the band where a Lyman break could suppress flux. Switching bands resets the color cuts, signal-to-noise thresholds and template selection rule.',
  window:'A source at the lower redshift boundary is inside the range. The upper boundary is excluded. This is a search range, not a distance measurement.',
  method:methodNotes[s.method]+(page==='population'&&V.lock?' Changing the estimator keeps the selected observations.':''),
  prior:s.prior==='Flat'?'Give equal prior weight to equal redshift intervals from 0 to 15. The fitted curves can still peak at particular redshifts.':'Use the final redshift prior learned by expectation–maximization (EM) from all eligible fits, including unselected sources.',
  quality:s.quality==='evidence'?(observed?'Exclude detector matches, then require':'Require')+' two red detections, sufficient '+B[q]+' depth'+(q?' and at least one valid bluer band':'')+'. This checks sensitivity, not the presence of a break.':
    observed&&s.quality==='clean'?'Exclude sources that recur at the predicted detector location across visits. They may be instrumental artifacts. The EM prior also omits them.':'Apply no additional photometry filter. Each selection method still has its own requirements.'+(observed?' Detector matches are included, even when learning the EM prior.':''),
  ref:'Use the COSMOS2025 '+(s.ref==='zchi2'?'minimum-χ² photometric redshift':'median of the redshift distribution')+' to define targets for evaluation. Changing this does not regenerate the photometry.',
  rule:s.rule==='mode'?'Select by template fitting when the highest peak of the redshift distribution falls in the target range.':'Select when the fraction of model weight in the target range exceeds the cutoff. This weight is not a calibrated success probability.',
  members:'Keep candidates compares estimates for the same observations. Reselect each step applies the current selection again after every prior update.'
 })[key]
}
function fitGuide(){
 if(meta.demo)return '<p>Fit a nonnegative brightness for each of eight toy spectra at 601 trial redshifts. Best single keeps the largest likelihood. Template average gives all eight equal weight and averages their likelihoods. The toy spectra sample a smooth step at band centers, without instrument throughput or physical absorption modeling.</p>'
 return `<p>At each trial redshift, fit the signed fluxes in all valid filters. A fit needs a detection and at least three valid filters including F184.</p>
 <div class="methods32">${methodLabels.map((t,i)=>`<div><b class="${s.method===i?'good':''}">${t}</b><span>${methodNotes[i]}</span></div>`).join('')}</div>
 <details><summary>Which parameters are fitted or marginalized?</summary>
 <p>Each model uses 601 fixed redshifts from 0 to 15 in steps of 0.025. For each valid filter, divide measured minus model flux by the reported uncertainty. Sum the squared residuals to get χ². The errors are treated as independent and Gaussian.</p>
 <p><b>Best single</b> and <b>Template average</b> optimize a separate non-negative amplitude for each of 31 COSMOS spectra. Best single takes the maximum likelihood. Template average marginalizes over template identity with equal prior weights, using Σ exp(−χ²/2) / 31. Both optimize the amplitude without integrating over its uncertainty.</p>
 <p><b>FSPS mixture</b> and <b>FSPS + Larson</b> minimize χ² over simultaneous non-negative coefficients. FSPS stands for Flexible Stellar Population Synthesis. The extended library adds three young stellar spectra and their three counterparts with nebular emission. A best-fitting mixture can be nonunique.</p>
 <p>All four methods use fixed libraries, filter responses and intergalactic absorption. The redshift prior reweights each curve before normalization. These are custom implementations. Official EAZY, LePHARE and BPZ pipelines have their own defaults and additional options.</p></details>`
}
function simulationGuide(){
 if(meta.demo)return '<p>128 artificial sources have a spectral step at 121.6 or 400 nm in their rest frame. Their input redshifts define the targets. Four noisy flux measurements per source use independent Gaussian errors. A source enters a trial when the norm of its positive signal-to-noise values reaches six. The nearer group receives eight times the weight of the more distant group. These choices illustrate how denominators change.</p>'
 return `<p><b>One trial</b> simulates a single six-band observation with new noise for each source. We reconstruct each source’s spectral energy distribution (SED) from COSMOS2025 photometry. A source can be selected in multiple trials.</p>
 <div class="methods32">${sourceNames.slice(4).map((n,i)=>`<div><b class="${n===s.name?'good':''}">${names[n]}</b><span>${[
  'The COSMOS2025 median photometric redshift sets the wavelengths of hydrogen absorption. Four noise realizations per source.',
  'Reconstruct the spectrum without imposing a redshift or hydrogen absorption. Pair the random numbers with the first simulation. Flux-dependent noise can differ.',
  'Keep the same photo-z constraint. The first four observations are identical to the original four. The next four use fresh noise.'
 ][i]}</span></div>`).join('')}</div>
 <details><summary>From COSMOS2025 fluxes to Roman photometry</summary>
 <p>All variants share 7,216 sources. Fit a smooth non-negative spectrum to the available fluxes in 15 bands. In the constrained variants, suppress light below rest-frame 912 Å and use intergalactic absorption up to 1216 Å. Integrate through six Roman filter responses and apply a source-dependent aperture fraction.</p>
 <p>Add a measured six-band blank-aperture residual and simulated source noise. Detection requires a noise-weighted combination of the fluxes at least six times the blank-aperture scatter. All six bands are valid in the simulation. Missing pixels and image blending are not simulated.</p>
 <p>Sampling weights represent 56,333 catalog sources. Each observation receives the source weight divided by four or eight. Repeated observations share a source. The photometric redshifts used for evaluation have uncertainty, and the constrained reconstruction already uses the catalog median.</p></details>`
}
function qualityGuide(){
 const b=s.b,obs=real(s.name),preset=meta.presets[b].b0
 return `<p>This filter applies to both color cuts and template fitting. <b>All detections</b> leaves each method’s own requirements in place.</p>
 ${obs?'<p><b>Exclude detector matches</b> removes sources that recur at the predicted detector position in later visits, including those that also match on the sky. They are suspected instrumental artifacts. This exclusion also applies when learning the EM prior.</p>':''}
 <p><b>Require depth</b> ${obs?'keeps that exclusion and ':''}requires ${B[b+1]} and ${B[b+2]} at ≥3σ, a valid ${B[b]} measurement with sufficient depth${b?' and at least one valid measurement in '+B.slice(0,b).join(' or '):''}. ${b?'A ≥3σ bluer detection can still pass this filter.':'F062 has no bluer filter.'}</p>
 <p class="guideCaution">Depth indicates sensitivity. It does not demonstrate a Lyman break. Changing the color cuts leaves this depth test and the EM training sample unchanged.</p>
 <details><summary>Exact depth threshold for ${B[b]}</summary><p>−2.5 log₁₀[2σ(${B[b]}) / flux(${B[b+1]})] ≥ ${fmt(preset)} mag. The test compares a 2σ limit to the original color threshold using the first redder flux. The measured ${B[b]} flux may be positive, zero or negative.</p></details>`
}
function priorGuide(){
 return `<p><b>Flat</b> assigns equal prior weight to equal intervals in redshift. <b>EM</b> uses expectation–maximization to estimate a redshift prior separately for each template method.</p>
 <p>Training uses all detected observations with valid fits${real(s.name)?s.quality==='raw'?', including detector matches':', excluding detector matches':''}, even if they fail the selection or depth cuts. The redshift distribution N(z) shown in Population uses only selected observations with valid fits.</p>
 <details><summary>What one EM update does</summary>
 <p>Start with equal weights for 60 bins of width 0.25. At each step, multiply each bin’s original average template score by its current prior mass. Normalize across bins for each observation, then take a sampling-weighted mean over the training observations to get the new prior. Observed sources have unit weight.</p>
 <p>Stop when the sum of absolute changes in bin masses falls below 10⁻⁵ or after 200 updates. Numerical convergence alone cannot establish the accuracy of N(z).</p></details>`
}

function colorGuide(){
 const q=page==='population'&&V.lock?V.lock:s,b=q.b,{x,y,blue}=colorNames(q)
 return `<p>A Lyman break can suppress light in ${B[b]} relative to ${B[b+1]}. This search uses two AB magnitude differences. Red colors can have other causes, including dust or a break at lower redshift.</p>
 <div class="guideFormula"><span style="color:var(--gold)">${y} &gt; ${q.b0}</span><br><span style="color:var(--aqua)">${x} &lt; ${q.xmax}</span><br><span style="color:var(--purple)">${y} &gt; ${q.a} × (${x}) + (${q.b1})</span></div>
 <p>${B[b+1]} and ${B[b+2]} need signal-to-noise ratios (S/N) of at least ${q.primary} and ${q.secondary}, respectively. ${b?'Each bluer band ('+blue+') must be measured with S/N below '+q.veto+'.':'F062 has no bluer filter to check.'}</p>
 <details><summary>Limits, missing flux and the color plot</summary>
 <p>Compute each color as −2.5 log₁₀(first flux / second flux). For the dropout color only, use the larger of the ${B[b]} flux and ${q.k} times its 1σ uncertainty. An up arrow on a highlighted source marks a lower limit. A nonpositive denominator makes the color undefined.</p>
 <p>A valid faint or negative flux still constrains a fit. A missing measurement supplies no such constraint. The color selection needs every band from F062 through ${B[b+2]}. The shaded region represents only the three color inequalities. Points need all required measurements, defined colors and coordinates inside the plotted limits to be visible. Counts also include candidates off the plot.</p></details>`
}
function rangeGuide(){
 const q=page==='population'&&V.lock?V.lock:s
 return `<p>For the ${B[q.b]} dropout, use <b>${W[q.b].join(' ≤ z &lt; ')}</b>. A target in the simulation has its reference photometric redshift in this range. Observed candidates have no such reference here.</p>
 <p><b>Peak in range</b> tests whether the highest point of the fitted redshift distribution is in the interval. Ties use the lowest redshift.</p>
 <p><b>Integrated weight</b> tests whether the fraction inside the interval is strictly greater than ${q.tau} (${pc(q.tau,1)}). A broad curve can peak inside and still put most of its weight outside.</p>
 <div class="guideFormula">Integrated weight = ∫<sub>${W[q.b][0]}</sub><sup>${W[q.b][1]}</sup> p(z) dz　where ∫<sub>0</sub><sup>15</sup> p(z) dz = 1</div>
 <p class="guideCaution">This is relative model support. It has no established calibration as a probability that the source is a target.</p>
 <p>Changing dropout band restores that band’s default cuts and peak rule. ${V.lock?'With Keep candidates, the highlighted template method estimates N(z) for the existing sample. The sample’s original selection is shown separately.':''}</p>`
}
function fieldGuide(){
 return `<p>EDFS-a is the observed Roman field from program 1062. All six filters use first-visit photometry. Later visits test whether a source reappears at a fixed position on the sky or at a predicted detector position.</p>
 <p><b>2×2 mosaic</b> combines four image tiles. <b>Original crop</b> covers part of the same sky with a different segmentation. IDs refer to detected sources in that field. Counts cannot be added across these overlapping views.</p>
 <p>The two <b>limited checks</b> options reuse the same images and initial photometry. They restrict the detector comparison to one tile for the crop or the inner follow-up area for the mosaic. Visit checks can also show the wider search.</p>
 <p class="guideCaution">A sky match supports repeatability. A detector match suggests a possible artifact. Neither determines redshift. No simulation purity estimate applies directly to these candidates.</p>`
}
function showGuide(key){
 const obs=real(s.name),pop=page==='population'
 const selected=pop&&V.lock?V.lock:s
 const paths=`<p>First apply the photometry cuts. Then test the colors and template fit separately. A candidate can pass either method or both.</p>
 <p><b>Union</b> counts every observation passing at least one method once. <b>Intersection</b> counts those passing both. <b>Color only</b> and <b>Fit only</b> each require the other method to fail or be unavailable.</p>
 <p>${obs?'Observed counts cover the field. In Sky viewer, choosing a category filters the markers and navigation list, even for sources outside the current view.':'Each noise realization counts once per source before weighting. See Counts &amp; rates in Selection for the weighted denominators.'} ${pop?'The selected sample follows '+choices[selected.branch]+'. '+guideTip('members'):''}</p>`
 const topics=[
 ['name',obs?'Observed Roman field':'Simulated Roman photometry',obs?fieldGuide():simulationGuide()],
 ...(obs||meta.demo?[]:[['ref','Reference photometric redshift',`<p>Use an estimate from the COSMOS2025 catalog for each simulated source. <b>PDF median</b> splits its redshift probability distribution in half. <b>Minimum χ²</b> uses the redshift of its best-fitting catalog model. Neither is a spectroscopic measurement.</p>
 <p>Current reference <b>${refLabels[s.ref]}</b>. This choice changes evaluation only. ${s.name==='virtual_alt'?'The simulated continuum uses photometry alone.':'The simulated spectrum always uses the catalog median, even when evaluating against minimum χ².'} ${pop?'Change the reference in Selection and send that sample to Population.':''}</p>`]]),
 ['members',pop?'Sample selection':'How the selections combine',paths],
 ['b','Color cuts and signal-to-noise',colorGuide()],
 ['quality','Photometry cuts and depth',qualityGuide()],
 ['method','Template fitting methods',fitGuide()],
 ['rule','Target range and template selection',rangeGuide()],
 ['prior','Redshift prior and EM',priorGuide()]]
 const first=key==='window'?'rule':key||(pop?'members':'name')
 // Put the requested setting in sight on a small projection screen.
 const start=topics.findIndex(([k])=>k===first)
 if(start>0)topics.unshift(...topics.splice(start,1))
 modal('Guide to these settings',`<div class="guideIntro"><b>${meta.demo?'Toy data':obs?'Observed sky':'COSMOS2025 simulation'}</b>　${B[s.b]} dropout · ${W[s.b].join(' ≤ z &lt; ')}</div><div class="guideTopics">${topics.map(([id,title,html])=>`<details data-section="${id}" ${id===first?'open':''}><summary>${title}</summary><div>${html}</div></details>`).join('')}</div>`)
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
