'use strict';
const $=(q,root=document)=>root.querySelector(q), $$=(q,root=document)=>Array.from(root.querySelectorAll(q))
const esc=x=>String(x).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;')
const ok=Number.isFinite, fmt=(x,n=2)=>ok(x)?x.toFixed(n):x==='∞'?'∞':'—', pc=(x,n=2)=>ok(x)?fmt(x*100,n)+'%':'—', sign=(x,n=2)=>ok(x)?(x>=0?'+':'')+fmt(x,n):'—', count=x=>Number(x).toLocaleString('en-US')
const clamp=(x,a,b)=>Math.max(a,Math.min(x,b)), sum=a=>a.reduce((x,y)=>x+y,0)
const table=(head,rows)=>`<div class="overflow"><table><thead><tr>${head.map(x=>`<th>${x}</th>`).join('')}</tr></thead><tbody>${rows.map(r=>'<tr>'+r.map(x=>`<td>${x}</td>`).join('')+'</tr>').join('')}</tbody></table></div>`
const names={expansion:'EDFS-a · 2×2 mosaic',real:'EDFS-a · Original crop',legacy:'Crop · Limited checks',interior:'2×2 · Limited checks',virtual:'Photo-z + fluxes · 4 trials',virtual_alt:'Fluxes only · 4 trials',validation_k8:'Photo-z + fluxes · 8 trials'}
const sourceNames=Object.keys(names),real=n=>sourceNames.slice(0,4).includes(n),regional=n=>['expansion','interior'].includes(n)?'expansion':'pilot'
const cats=['Neither','Color only','Fit only','Both'], ink=['#90a4be','#ffc071','#b9adff','#60e4cf'],symbol=['·','△','□','○']
const choices={union:'Union',D:'Color cuts',P:'Template fit',both:'Intersection',Donly:'Color only',Ponly:'Fit only',matched:'Fit + S/N cuts'}
const C={aqua:ink[3],purple:ink[2],gold:ink[1],fg:'#e1edf9',muted:'#9bb0c9',grid:'#263547',rose:'#ff9385'}
let page='sky',meta,B,W,views={},V,s,rev=0,detailRev=0,timer,busy=false
const p0=(b=1,name='virtual',quality='clean',ref='z')=>({...meta.presets[b],name,quality,ref,prior:'Flat',method:1})
function newView(k){
 const sky=k==='sky',pop=k==='population',base=p0(1,sky?'expansion':'virtual')
 return {s:{...base,prior:pop?'EM':'Flat'},lock:pop?base:null,proof:null,pick:sky?meta.first:'',tab:'color',filter:4,branch:'union',step:null,axis:'recall',scan:'break',custom:false}
}
function notify(t,ms=3500){clearTimeout(timer);$('#notice').textContent=t;$('#notice').hidden=!t;if(t)timer=setTimeout(()=>$('#notice').hidden=true,ms)}
function modal(title,body){$('#modal h2').textContent=title;$('#inside').innerHTML=body;if(!$('#modal').open)$('#modal').showModal();$('#modal').scrollTop=0}
function closeModal(){$('#modal').close()}
function failure(e){
 busy=true;$('#loading').hidden=true;$('#'+page).hidden=true
 modal('Results unavailable',`<p>${esc(e.message)} The previous result is hidden.</p><div class="line"><button id="retry">Retry</button><button id="res">Reset this view</button></div>`)
 $('#retry').onclick=()=>{closeModal();refresh()};$('#res').onclick=()=>{closeModal();reset()}
}
async function api(path,p){
 let x=await fetch('/'+path,p?{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(p)}:{}).catch(()=>{throw Error('Cannot reach the local viewer. Start python atlas.py and try again.')})
 if(!x.ok){
   const note=x.status===400?'Check the source ID, settings and saved sample. The ID must belong to the current data set.':x.status===403?'Use the loopback address shown at startup.':'The local calculation service is unavailable. Start python atlas.py if it stopped, then try again.'
   throw Error(note)
 }
 return x.json()
}
function opts(obj,val){return Object.entries(obj).map(([k,v])=>`<option value="${esc(k)}" ${String(k)===String(val)?'selected':''}>${esc(v)}</option>`).join('')}
function fieldTitle(key,title){
 const note=guideTip(key)
 return `<button class="fieldGuide" type="button" data-guide="${key}" aria-haspopup="dialog" aria-label="Explain ${esc(title)}" ${tip(note)}>${title}</button>`
}
function select(key,t,obj,val=s[key]){
 return `<div class="field">${fieldTitle(key,t)}<select aria-label="${t}" id="${key}" ${tip(guideTip(key))}>${opts(obj,val)}</select></div>`
}
function seg(label,values,on,key,cls=''){
 const explained=key==='b'||key==='members'
 return `<div class="field">${explained?fieldTitle(key,label):'<span>'+label+'</span>'}<div class="seg ${cls}">${Object.entries(values).map(([k,v])=>`<button data-${key}="${k}" ${explained?tip(guideTip(key)):''} class="${String(on)===k?'on':''}" aria-pressed="${String(on)===k}">${v}</button>`).join('')}</div></div>`
}
const branchLabel=s=>`${methodName(s.method)} · ${s.prior} prior · ${s.rule==='mode'?'Peak in range':'Weight > '+s.tau} · ${choices[s.branch]}`
function bar(){
 const isSky=page==='sky',pop=page==='population',actual=real(s.name),[l,h]=W[s.b]
 const datasets=Object.fromEntries((isSky?sourceNames.slice(0,4):pop?[...sourceNames.slice(4),'expansion','real','interior','legacy']:sourceNames.slice(4)).map(k=>[k,names[k]]))
 let str=select('name',meta.demo?'Synthetic demo':actual?'Observed · Roman 1062':'Simulated SED · COSMOS2025',meta.demo?{virtual:names.virtual}:datasets)+seg('Dropout band',B.slice(0,4),s.b,'b','bands')+
 `<div class="field window">${fieldTitle('window','Target range')}<span class="redshiftRange" ${tip(guideTip('window'))}>${fmt(l)} ≤ z &lt; ${fmt(h)}</span></div>`+
 select('method','Template fitting',methodLabels)
 if(!pop)str+=select('prior','Redshift prior',{Flat:'Flat',EM:'EM'})
 str+=select('quality','Photometry cuts',photLabels(actual))
 if(isSky)str+=select('rule','Fit rule',ruleLabels)
 if(pop)str+=seg('Sample selection',{fixed:'Keep candidates',live:'Reselect each step'},V.lock?'fixed':'live','members')
 if(!actual&&!pop&&!meta.demo)str+=select('ref','Reference photo-z',refLabels)
 $('#bar').innerHTML=str
 if(pop&&!meta.demo){
   const groups=$('#name')
   groups.innerHTML=['Simulated · COSMOS2025','Observed · Roman 1062'].map((g,i)=>`<optgroup label="${g}">${opts(Object.fromEntries(Object.entries(datasets).filter(([k])=>+real(k)===i)),s.name)}</optgroup>`).join('')
 }
 for(const a of $$('#bar select'))a.onchange=()=>setting(a.id,a.id==='method'?+a.value:a.value)
 for(const a of $$('[data-b]'))a.onclick=()=>setting('b',+a.dataset.b)
 for(const a of $$('[data-members]'))a.onclick=()=>membership(a.dataset.members)
 for(const a of $$('[data-guide]'))a.onclick=()=>showGuide(a.dataset.guide)
}
function setting(k,v){
 if(v===s[k])return
 const ctx=['name','b','quality','ref'].includes(k)
 if(ctx&&page==='population'&&V.lock){
  const label=k==='name'?names[v]:k==='b'?B[v]:k==='quality'?photLabels(real(s.name))[v]:refLabels[v]
  bar()
  modal('Replace the selected sample?',`<p>Switching to <strong>${label}</strong> starts a new selection. The previous candidate list will be replaced.</p><p>The new sample includes candidates that pass the default color cuts or have a Template average peak in the target range with a Flat prior. The selected estimator still controls the displayed redshift distribution.</p><div class="line"><button id="switch" class="primary">Use new sample</button><button id="cancelSwitch">Keep current sample</button></div>`)
  $('#cancelSwitch').onclick=closeModal;$('#switch').onclick=()=>{closeModal();applySetting(k,v)};return
 }
 applySetting(k,v)
}
function applySetting(k,v){
 const old=s.name
 s[k]=v
 if(k==='b')Object.assign(s,meta.presets[v],{quality:s.quality,branch:s.branch})
 if(k==='name'){
   if(real(old)!==real(v)){s.quality='clean';s.ref='z'}
   if(page==='sky'&&regional(old)!==regional(v)){V.pick=regional(v)==='expansion'?meta.first:meta.pilot;V.filter=4}
 }
 if(k==='rule'&&v==='q'&&page==='sky')V.tab='color'
 if(page==='population'){
  if(k!=='method'){
   if(V.lock){V.lock=p0(s.b,s.name,s.quality,s.ref);Object.assign(s,V.lock,{method:s.method});V.proof=null;V.custom=false}
   V.optional=false
  }
  V.step=null;s.prior='EM'
 }
 refresh()
}
function openPage(p){
 stopPlay()
 if(!['sky','selection','population'].includes(p))p='sky'
 if(meta.demo&&p==='sky')p='selection'
 page=p;V=views[p];s=V.s
 if(location.hash!=='#'+p)history.replaceState(null,'','#'+p)
 for(const a of $$('[data-page]'))a.setAttribute('aria-current',a.dataset.page===page?'page':'false')
 for(const el of $$('.desk'))el.hidden=el.id!==page
 notify('');window.scrollTo(0,0);refresh()
}
function reset(){
 if(page==='sky')AtlasSky.dispose()
 views[page]=newView(page);openPage(page)
}
function pending(value){
 busy=value;$('#loading').hidden=!value
 $('#'+page).style.visibility=value?'hidden':'visible'
}
function cacheKey(q){return JSON.stringify([q.name,q.b,q.method,q.prior,q.quality,q.ref,q.k,q.primary,q.secondary,q.veto])}
async function refresh(){
 const token=++rev,view=V;detailRev++
 $('#'+page).hidden=false;bar()
 try{
   if(page==='population'){await population(token);return}
   const key=cacheKey(s)
   if(!V.events||V.key!==key){
     pending(true)
     const r=await api('events',s);if(token!==rev)return
     r.index=new Map(r.ids.map((id,i)=>[id,i]));V.events=r;V.key=key;V.d=null
   }
   vote();pending(false)
   if(page==='sky'){
     V.before=null
     if(!V.pick)V.pick=V.events.ids[0]
     if(!V.d||V.d.id!==V.pick)await pick(V.pick,true)
     else {paintSky();inspector()}
   }else selection()
 }catch(e){if(token===rev)failure(e)}
}
const fitVote=(a,j,q)=>q.rule==='mode'?a.peaks[j]!=null&&a.peaks[j]>=W[q.b][0]&&a.peaks[j]<W[q.b][1]:a.q[j]!=null&&a.q[j]>q.tau
const colorVote=(a,j,q)=>!!(a.required[j]&&a.sn[j]&&a.x[j]!=null&&a.y[j]!=null&&a.x[j]<q.xmax&&a.y[j]>q.b0&&a.y[j]>q.a*a.x[j]+q.b1)
function vote(){
 const a=V.events,groups={},tot=[0,0,0,0],codes=new Uint8Array(a.ids.length)
 for(let j=0;j<codes.length;j++){
   if(!a.keep[j])continue
   const v=+colorVote(a,j,s)+2*fitVote(a,j,s)
   if(v)groups[a.ids[j]]=v
   codes[j]=v;tot[v]++
 }
 Object.assign(V,{groups,tot,codes})
}
function mapGroups(){return V.filter===4?V.groups:Object.fromEntries(Object.entries(V.groups).filter(([,n])=>n===V.filter))}
function legend(){
 const n=Object.keys(V.groups).length
 $('#legend').innerHTML=[4,3,1,2].map(i=>`<button data-show="${i}" ${tip(['','Passes color cuts only.','Passes template selection only.','Passes both color and template selection.','Union of color and template selections. Each candidate counts once.'][i]+' Filters the map and navigation. Counts cover the whole field.')} class="${V.filter===i?'on':''}" aria-pressed="${V.filter===i}">${i===4?'All candidates':`<span style="color:${ink[i]}">${symbol[i]}</span> ${cats[i]}`} <b>${count(i===4?n:V.tot[i])}</b></button>`).join('')+`<span class="delta" id="delta"></span>`
 for(const a of $$('[data-show]'))a.onclick=()=>{V.filter=+a.dataset.show;legend();AtlasSky.update(mapGroups())}
}
function paintSky(center=false){
 legend()
 const opts={region:regional(s.name),groups:mapGroups(),selected:V.pick,onPick:(id,stationary)=>pick(id,!stationary),center,restore:V.restore}
 delete V.restore
 return AtlasSky.mount($('#map'),opts)
}
async function pick(id,center=false){
 if(page!=='sky'||busy)return
 if(!V.events?.index.has(id)){notify('Source ID not found. Check the field or choose an example.');return}
 const t=++detailRev
 V.pick=id;V.d=null
 $('#title').textContent=id;$('#flags').textContent='Reading photometry…';$('#inspect').innerHTML=''
 $('#find').value=''
 paintSky(center)
 try{
   const d=await api('detail',{...s,id})
   if(t!==detailRev)return
   V.d=d;inspector()
 }catch(e){if(t===detailRev)failure(e)}
}
function next(n){
 if(busy)return
 const ids=Object.keys(mapGroups())
 if(!ids.length){notify('No candidates here. Select a different group or reset the cuts.');return}
 let i=ids.indexOf(V.pick)
 pick(ids[i<0?(n>0?0:ids.length-1):(i+n+ids.length)%ids.length],true)
}
function canvas(el){
 const w=el.clientWidth,h=el.clientHeight,r=Math.min(devicePixelRatio||1,2)
 if(!w||!h)return
 if(el.width!==Math.round(w*r)||el.height!==Math.round(h*r)){el.width=Math.round(w*r);el.height=Math.round(h*r)}
 const c=el.getContext('2d')
 c.setTransform(r,0,0,r,0,0);c.clearRect(0,0,w,h);c.font='12px -apple-system, Arial, sans-serif';c.lineCap='round';c.lineJoin='round';c.textBaseline='middle'
 const line=(x,y,u,v,t=C.grid,b=1,d=[])=>{c.strokeStyle=t;c.lineWidth=b;c.setLineDash(d);c.beginPath();c.moveTo(x,y);c.lineTo(u,v);c.stroke();c.setLineDash([])}
 const text=(m,x,y,t=C.muted,align='center')=>{c.fillStyle=t;c.textAlign=align;c.fillText(m,x,y)}
 const dot=(x,y,z,fill,border,width=1.6)=>{c.beginPath();c.arc(x,y,z,0,2*Math.PI);if(fill){c.fillStyle=fill;c.fill()}if(border){c.strokeStyle=border;c.lineWidth=width;c.stroke()}}
 return {w,h,c,line,text,dot}
}
function fill(inp){
 let n=(+inp.value-inp.min)/(inp.max-inp.min)
 inp.style.setProperty('--fill',n*100+'%')
}
const spec={b0:['',-1,5,0,2.5,C.gold],xmax:['',-1.5,2,-.6,1.5,C.aqua],a:['',0,3,0,3,C.purple],b1:['',-1,4,-.5,2.5,C.purple],tau:['',0,1,0,1,C.aqua],primary:['',0,50,0,15,C.gold],secondary:['',0,50,0,15,C.gold],veto:['',0,50,0,10,C.aqua],k:['',1,3,1,3,C.aqua]}
function rule(k,q=s){
 const prefix=page==='selection'?'seln':'n'
 const [,lo,hi,a,b,color]=spec[k],[label,note]=ruleLabel(k,q),t=esc(label)
 return `<div class="rule" style="--tone:${color}"><label ${tip(note)} for="${prefix}${k}">${t}</label><input type="range" aria-description="${esc(note)}" aria-label="${t} slider" min="${Math.min(q[k],a)}" max="${Math.max(q[k],b)}" step=".01" data-range="${k}" value="${q[k]}"><input id="${prefix}${k}" aria-description="${esc(note)}" aria-label="${t}" type="number" step="any" min="${lo}" max="${hi}" value="${+fmt(q[k])===q[k]?fmt(q[k]):q[k]}"></div>`
}
function rules(root,fn,q=s){
 for(const a of $$('[data-range]',root)){
   const k=a.dataset.range,b=$('input[type=number]',a.parentElement)
   fill(a)
   a.onpointerdown=()=>{if(page==='sky')V.before=V.groups}
   a.onpointerup=a.onlostpointercapture=a.onpointercancel=()=>{if(page==='sky')V.before=null}
   a.oninput=()=>{fill(a);b.value=+fmt(+a.value)===+a.value?fmt(+a.value):a.value;fn(k,+a.value)}
   b.onchange=()=>{
     if(!b.value||!ok(+b.value)||+b.value<+b.min||+b.value>+b.max){notify('Use a value from '+b.min+' to '+b.max);b.value=q[k];return}
     a.min=Math.min(spec[k][3],+b.value);a.max=Math.max(spec[k][4],+b.value);a.value=b.value;fill(a);fn(k,+b.value)
   }
 }
}
function colorPanel(d){
 $('#inspect').innerHTML=`<div class="row small"><span id="colorVote" ${tip("These are separate tests before the shared photometry cuts. Open Selection tests for all criteria.")}></span><button class="flat small" id="why">Selection tests ↗</button></div>
 <div class="chart"><canvas id="colorPlot" aria-label="Color diagram. Drag a ring or click a source. Use the fields below for keyboard input."></canvas></div>
 <div class="axisread"><span id="xy"></span><span id="hover" ${tip('Drag a ring to change a cut. An up arrow indicates a lower limit on the vertical color.')}>↑ marks limits</span></div>
 <div class="rules">${s.rule==='q'?'<div class="weightNote" id="weightNote"></div>':''}${['b0','xmax','a','b1',...(s.rule==='q'?['tau']:[])].map(k=>rule(k)).join('')}
 <div class="line"><button class="flat small" id="advanced">Signal &amp; limits ↗</button><button class="flat small" id="toPR" ${tip("Copy these cuts to Selection and replace its settings. Uses simulated photometry with four noise realizations per source.")}>Try in simulation →</button><button class="flat small" id="resetCuts" ${tip("Restore the default color, signal-to-noise and weight thresholds for this dropout band.")}>Reset cuts</button></div></div>`
 $('#why').onclick=()=>why(d);$('#advanced').onclick=advanced;$('#toPR').onclick=()=>transfer('selection')
 $('#resetCuts').onclick=()=>{const x=meta.presets[s.b];for(const k of Object.keys(spec))s[k]=x[k];refresh()}
 rules($('#inspect'),changeCut)
 const plot=$('#colorPlot')
 bindColor(plot);colorInfo()
}
function colorInfo(){
 const d=V.d,j=V.events.index.get(d.id),a=V.events
 const pass=colorVote(a,j,s),fit=fitVote(a,j,s)
 const desc=!d.required?'Missing band':!ok(d.x)||!ok(d.y)?'Undefined':pass?'Pass':!d.noncolor?'S/N cut':d.x==null||d.x>=s.xmax?'Too red':d.lim?'Limit too weak':'Below cut'
 const val=!d.good?'No fit':fit?'Pass':s.rule==='q'?'Weight too low':'Peak outside'
 const {x,y}=colorNames(s)
 if($('#weightNote'))$('#weightNote').textContent='Integrated weight '+(ok(d.q)?d.q>0&&d.q<.001?'<0.001':d.q<1&&d.q>.999?'>0.999':fmt(d.q,3):'unavailable')+' · uncalibrated'
 $('#colorVote').innerHTML=`Color <b class="${pass?'good':'warn'}">${desc}</b>　Fit <b class="${fit?'good':'warn'}">${val}</b>`
 $('#xy').innerHTML=`<span>${x} <b>${ok(d.x)?fmt(d.x,3):d.valid[s.b+1]&&d.valid[s.b+2]?'undefined':'missing'}</b></span><span>${y} ${d.lim&&ok(d.y)?'≥':''} <b>${ok(d.y)?fmt(d.y,3):d.valid[s.b]&&d.valid[s.b+1]?'undefined':'missing'}</b></span>`
 $('#xy').title='Cuts use unrounded colors. '+x+' '+fmt(d.x,9)+' · '+y+' '+(d.lim&&ok(d.y)?'≥ ':'')+fmt(d.y,9)
 drawColors()
}
function changeCut(k,v){
 if(s[k]===v)return
 s[k]=v
 const pre=V.before||V.groups
 vote();legend();status();colorInfo()
 const changed={}
 for(const id of new Set([...Object.keys(pre),...Object.keys(V.groups)])){
    const next=V.groups[id],old=pre[id]
    if(next!==old&&(V.filter===4||V.filter===old||V.filter===next))changed[id]=!next?-1:!old?1:2
 }
 AtlasSky.update(mapGroups(),changed)
 const ids=Object.keys(changed)
 if(ids.length){
   const n=v=>ids.filter(id=>changed[id]===v).length
   $('#delta').innerHTML='<button class="flat small" id="showDiff" title="Candidates that entered, left or changed category">+'+n(1)+' −'+n(-1)+' ⇄'+n(2)+'</button>'
   $('#showDiff').onclick=()=>{
    modal('Candidate changes', '<p>Changes since you began moving the cut, within the displayed group. Green rings mark new candidates, dashed coral rings mark those that left and white rings mark changes of category.</p>'+table(['Source','Before','Now'],ids.map(id=>['<button class="flat" data-goto="'+id+'">'+id+'</button>',cats[pre[id]||0],cats[V.groups[id]||0]])))
    for(const a of $$('[data-goto]'))a.onclick=()=>{closeModal();pick(a.dataset.goto,true)}
   }
 }
}
function drawColors(){
 const el=$('#colorPlot');if(!el)return
 const frame=canvas(el);if(!frame)return
 const {c,w,h,line,text,dot}=frame,L=51,R=w-11,T=10,U=h-38,dx=R-L,dy=U-T,a=V.events,b=s.b
 const X=x=>L+dx*(x+1.2)/3,Y=y=>U-dy*(y+.8)/4
 const ystep=dy<150?1:.5
 for(let x=-1;x<=1.5;x+=.5){line(X(x),T,X(x),U);text(x,X(x),U+13)}
 for(let y=0;y<3.2;y+=ystep){line(L,Y(y),R,Y(y));text(y,L-8,Y(y),C.muted,'right')}
 text(B[b+1]+' − '+B[b+2]+'   (mag)',(L+R)/2,h-6)
 c.save();c.translate(9,(T+U)/2);c.rotate(-Math.PI/2);text(B[b]+' − '+B[b+1]+'   (mag)',0,0);c.restore()
 c.save();c.beginPath();c.rect(L,T,dx,dy);c.clip()
 c.fillStyle='#5fe1ce19';c.beginPath()
 c.moveTo(L,T);c.lineTo(X(s.xmax),T);c.lineTo(X(s.xmax),Y(Math.max(s.b0,s.a*s.xmax+s.b1)))
 if(s.a>0){const edge=(s.b0-s.b1)/s.a;if(edge<s.xmax&&edge> -1.2)c.lineTo(X(edge),Y(s.b0))}
 c.lineTo(L,Y(Math.max(s.b0,-1.2*s.a+s.b1)));c.fill()
 const marked=[],pts=[]
 c.fillStyle='#a1b9d538'
 for(let j=0;j<a.ids.length;j++){
   if(!a.required[j]||a.x[j]==null||a.y[j]==null)continue
   const x=X(a.x[j]),y=Y(a.y[j]);if(x<L||x>R||y<T||y>U)continue
   const id=a.ids[j],v=V.codes[j]
   if(v||id===V.pick)marked.push([x,y,id,v,j]);else c.fillRect(x-.8,y-.8,1.6,1.6)
   pts.push([x,y,id,v])
 }
 for(const [x,y,id,v,j] of marked){dot(x,y,2.8,ink[v]);if(a.limit[j]){line(x,y-2,x,y-7,ink[v]);line(x-2,y-5,x,y-7,ink[v]);line(x+2,y-5,x,y-7,ink[v])}}
 line(L,Y(s.b0),R,Y(s.b0),C.gold,1.7);line(X(s.xmax),T,X(s.xmax),U,C.aqua,1.7)
 line(L,Y(s.b1-1.2*s.a),R,Y(s.b1+1.8*s.a),C.purple,1.8)
 const handles=[['b0',X(-1.06),Y(s.b0)],['xmax',X(s.xmax),T+12],['b1',X(0),Y(s.b1)],['a',X(1.25),Y(s.b1+1.25*s.a)]]
 for(const [k,x,y] of handles)dot(x,y,5,'#091523',spec[k][5],2.8)
 for(const [x,y,id,v] of marked)if(id===V.pick){dot(x,y,7.5,'#081321','#fff',2);dot(x,y,3.5,ink[v])}
 c.restore();el.geo={pts,handles,L,T,U,R,dx,dy}
}
function bindColor(el){
 let drag
 function point(e){const r=el.getBoundingClientRect();return [e.clientX-r.left,e.clientY-r.top]}
 function nearest(x,y){
   let best=10,id
   for(const [u,v,k,g] of el.geo.pts){const r=Math.hypot(x-u,y-v);let d=r<1?r:Math.max(1,r-(g?2:0));if(d<best){id=k;best=d}}
   return id
 }
 el.onpointerdown=e=>{
   const [x,y]=point(e)
   drag=el.geo.handles.find(([k,u,v])=>Math.hypot(x-u,y-v)<10)?.[0]
   if(drag){V.before=V.groups;el.setPointerCapture(e.pointerId);e.preventDefault()}
   else {const id=nearest(x,y);if(id)pick(id,true)}
 }
 el.onpointerleave=()=>{if($('#hover'))$('#hover').textContent='↑ marks limits'}
 el.onpointermove=e=>{
   const [x,y]=point(e),{U,L,dx,dy,handles}=el.geo
   if(!drag){const id=nearest(x,y);$('#hover').textContent=id||'↑ marks limits';el.style.cursor=handles.some(([k,u,v])=>Math.hypot(x-u,y-v)<11)?'grab':id?'pointer':'crosshair';return}
   const v=(U-y)*4/dy-.8,raw=drag==='xmax'?(x-L)*3/dx-1.2:drag==='a'?(v-s.b1)/1.25:v
   const q=+fmt(clamp(raw,spec[drag][1],spec[drag][2]))
   $('#n'+drag).value=fmt(q);const a=$('[data-range="'+drag+'"]');a.min=Math.min(q,spec[drag][3]);a.max=Math.max(q,spec[drag][4]);a.value=q;fill(a);changeCut(drag,q)
 }
 el.onpointerup=el.onlostpointercapture=el.onpointercancel=()=>{drag=null;if(page==='sky')V.before=null}
}

function boot(){
 if(!meta.report)$('a[href="report.html"]').remove()
 if(!Object.keys(meta.examples).length)$('#examples').hidden=true
 if(meta.demo){
   $('[data-page="sky"]').remove()
   $('.logo sup').textContent='TOY DATA'
   $('.logo sup').style.color=C.gold
   names.virtual='Toy spectra · 4 trials'
   methodLabels.length=2
   methodNotes.splice(0,4,'Keep the highest scoring of eight synthetic spectra at each redshift.','Average the scores of eight synthetic spectra at each redshift.')
 }
 enableHelp()
 for(const a of $$('[data-page]'))a.onclick=()=>openPage(a.dataset.page)
 for(const a of $$('[data-tab]'))a.onclick=()=>{V.tab=a.dataset.tab;inspector()}
 for(const a of $$('[data-jump]'))a.onclick=()=>next(+a.dataset.jump)
 $('#search').onsubmit=e=>{e.preventDefault();pick($('#find').value.trim().toUpperCase(),true)}
 $('#examples').onclick=examples;$('#reset').onclick=reset;$('#more').onclick=more
 $('#modal .dialoghead button').onclick=closeModal
 $('#modal').onclick=e=>{if(e.target===$('#modal')&&e.clientX>0){const a=e.target.getBoundingClientRect();if(e.clientX<a.left||e.clientX>a.right||e.clientY<a.top||e.clientY>a.bottom)closeModal()}}
 for(const k of ['sky','population','selection'])views[k]=newView(k)
 openPage(location.hash.slice(1)||'sky')
 let delay;window.addEventListener('resize',()=>{clearTimeout(delay);delay=setTimeout(()=>{if(busy)return;if(page==='sky'&&V.d)inspector();else if(page==='selection')paintPR();else if(page==='population')plotPath()},60)})
}
async function start(){
 if(location.protocol==='file:'){document.body.innerHTML='<div style="max-width:580px;margin:12vh auto"><h2>Dropout Atlas 3.2</h2><p>Start python atlas.py, then open <a href="http://127.0.0.1:8736/">the local viewer</a>. The interactive plots need the local measurement service.</p></div>';return}
 try{meta=await api('meta');B=meta.config.bands;W=meta.config.windows;boot()}
 catch(e){$('#loading').hidden=false;$('#loading').textContent=e.message+' Reload to retry.';console.error(e)}
}
start()
