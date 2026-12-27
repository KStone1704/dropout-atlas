'use strict';
const $=(q,root=document)=>root.querySelector(q), $$=(q,root=document)=>Array.from(root.querySelectorAll(q))
const esc=x=>String(x).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;')
const ok=Number.isFinite, fmt=(x,n=2)=>ok(x)?x.toFixed(n):x==='∞'?'∞':'—', pc=(x,n=2)=>ok(x)?fmt(x*100,n)+'%':'—', sign=(x,n=2)=>ok(x)?(x>=0?'+':'')+fmt(x,n):'—', count=x=>Number(x).toLocaleString('en-US')
const clamp=(x,a,b)=>Math.max(a,Math.min(x,b)), sum=a=>a.reduce((x,y)=>x+y,0)
const table=(head,rows)=>`<div class="overflow"><table><thead><tr>${head.map(x=>`<th>${x}</th>`).join('')}</tr></thead><tbody>${rows.map(r=>'<tr>'+r.map(x=>`<td>${x}</td>`).join('')+'</tr>').join('')}</tbody></table></div>`
const names={expansion:'Synthetic field',real:'Original crop · Explore',census:'Validation sample'}
const real=n=>n==='expansion'||n==='real', regional=n=>n==='expansion'?'expansion':'pilot'
const cats=['Neither','Color only','Fit only','Both'], ink=['#90a4be','#ffc071','#b9adff','#60e4cf'],symbol=['·','△','□','○']
const choices={union:'Union',D:'Color cuts',P:'Template fit',both:'Intersection',Donly:'Color only',Ponly:'Fit only'}
const C={aqua:ink[3],purple:ink[2],gold:ink[1],fg:'#e1edf9',muted:'#9bb0c9',grid:'#263547',rose:'#ff9385'}
let page='sky',meta,B,W,views={},V,s,rev=0,detailRev=0,timer,busy=false
const p0=(b=1,name='expansion')=>({...meta.presets[b],name,ref:'model',prior:'Flat',method:1})
function newView(k){
 if(k==='population')return {s:{...p0(1,'census'),domain:'sim',sample:'E',width:meta.learn},step:null,bin:0}
 if(k==='selection')return {s:p0(1,'census'),axis:'recall'}
 return {s:p0(),pick:meta.first,tab:'color',filter:4}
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
 let x=await fetch('/'+path,p?{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(p)}:{}).catch(()=>{throw Error('Cannot reach the local viewer. Use the local server and try again.')})
 if(!x.ok){
   const note=x.status===400?'Check the source ID, settings and saved sample. The ID must belong to the current data set.':x.status===403?'Use the loopback address shown at startup.':'The local calculation service is unavailable. Use the local server if it stopped, then try again.'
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
function context(key,t,value){
 return `<div class="field window">${fieldTitle(key,t)}<span class="redshiftRange">${value}</span></div>`
}
function presets(type){
 const old=s, q=p0(1,type==='sky'?'expansion':'census')
 if(type==='selection')q.ref=old.ref
 if(type==='sky'){
   if(old.name!=='expansion')V.pick=meta.first
   V.filter=4
 }
 return q
}
const skyRules={union:'Color or peak',P:'Integrated weight',both:'Color and peak',mix:'Color or weight',joint:'Color and weight',peak:'Peak in range',D:'Color cuts'}
function skyRule(){
 if(s.rule==='mode')return s.branch==='P'?'peak':s.branch
 return s.branch==='union'?'mix':s.branch==='both'?'joint':'P'
}
function skyBar(){
 const active=s.name==='expansion'&&s.b===1
 const fields=context('name','Synthetic field','Six-band simulation')+
 select('b',active?'Dropout band':'Explore only',B.slice(0,4))+context('window','Target range',W[s.b].join(' ≤ z &lt; '))+
 select('method','Template fitting',methodLabels)+select('prior','Redshift prior',active&&s.method===1&&s.quality!=='raw'?{Flat:'Flat',EM:'EM · Δz '+meta.learn/1000}:{Flat:'Flat'})+
 select('quality','Photometry cuts',photLabels(true))+select('rule','Selection rule',{...skyRules,P:'Weight > '+s.tau,mix:'Color or weight',joint:'Color and weight'},skyRule())
 return fields
}
function bar(){
 document.body.dataset.source=page==='sky'||(page==='population'&&s.domain==='real')?'observed':'simulation'
 document.body.dataset.workspace=page
 $('#bar').innerHTML=page==='sky'?skyBar():analysisBar()
 for(const a of $$('#bar select'))a.onchange=()=>setting(a.id,['b','method','width'].includes(a.id)?+a.value:a.value)
 for(const a of $$('#bar [data-guide]'))a.onclick=()=>showGuide(a.dataset.guide)
}
function setting(k,v){
 if(page!=='sky')return analysisSetting(k,v)
 if(k==='name'){V.pick=v==='expansion'?meta.first:meta.pilot;V.filter=4}
 if(k==='b')Object.assign(s,meta.presets[v],{quality:s.quality})
 if(k==='rule'){
   s.rule=['P','mix','joint'].includes(v)?'q':'mode'
   s.branch=({mix:'union',joint:'both',peak:'P'})[v]||v
 }else s[k]=v
 if(s.prior==='EM'&&(s.name!=='expansion'||s.method!==1||s.b!==1||s.quality==='raw')){
   s.prior='Flat';notify('Using Flat. The field EM prior requires the F087 field and Template average.')
 }
 V.filter=4
 refresh()
}
function openPage(p){
 clearTimeout(pollCut)
 if(!['sky','selection','population'].includes(p))p='sky'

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
 const token=++rev;detailRev++
 $('#'+page).hidden=false;bar()
 try{
   if(page!=='sky'){await analysis(token);return}
   const key=cacheKey(s)
   if(!V.events||V.key!==key){
     pending(true)
     const r=await api('events',s);if(token!==rev)return
     r.index=new Map(r.ids.map((id,i)=>[id,i]));V.events=r;V.key=key;V.d=null
   }
   vote();pending(false)
   {
     V.before=null
     if(!V.pick)V.pick=V.events.ids[0]
     if(!V.d||V.d.id!==V.pick)await pick(V.pick,true)
     else {paintSky();inspector()}
   }
 }catch(e){if(token===rev)failure(e)}
}
const fitVote=(a,j,q)=>q.rule==='mode'?a.peaks[j]!=null&&a.peaks[j]>=W[q.b][0]&&a.peaks[j]<W[q.b][1]:a.q[j]!=null&&a.q[j]>q.tau
const colorVote=(a,j,q)=>!!(a.required[j]&&a.sn[j]&&a.x[j]!=null&&a.y[j]!=null&&a.x[j]<q.xmax&&a.y[j]>q.b0&&a.y[j]>q.a*a.x[j]+q.b1)
function vote(){
 const a=V.events,groups={},tot=[0,0,0,0],codes=new Uint8Array(a.ids.length)
 for(let j=0;j<codes.length;j++){
   if(!a.keep[j])continue
   const v=+colorVote(a,j,s)+2*fitVote(a,j,s)
   if(s.branch==='union'?v:s.branch==='P'?v&2:s.branch==='D'?v&1:v===3){
     groups[a.ids[j]]=v;codes[j]=v;tot[v]++
   }else tot[0]++
 }
 Object.assign(V,{groups,tot,codes})
 if(V.d){
   const d=V.d,j=a.index.get(d.id)
   d.D=colorVote(a,j,s);d.P=fitVote(a,j,s)
   d.group=d.eligible?+d.D+2*d.P:0
   d.selected=!!codes[j]
   d.polygon=ok(d.x)&&ok(d.y)&&d.x<s.xmax&&d.y>s.b0&&d.y>s.a*d.x+s.b1
   d.ambiguous=d.required&&d.noncolor&&d.lim&&d.x<s.xmax&&!d.polygon
 }
}
function mapGroups(){return V.filter===4?V.groups:Object.fromEntries(Object.entries(V.groups).filter(([,n])=>n===V.filter))}
function recordingRule(){
 for(const key of ['E','F']){
   const base={...p0(),...(key==='F'?meta.tuned:{})}
   if(Object.keys(base).every(k=>k==='ref'||(k==='tau'&&base.rule==='mode')||s[k]===base[k]))return key
 }
 return ''
}
function legend(){
 const n=Object.keys(V.groups).length
 const show=({P:[4,3,2],both:[4,3],D:[4,3,1]})[s.branch]||[4,3,1,2]
 const c=meta.change
 $('#legend').innerHTML=show.map(i=>`<button data-show="${i}" class="${V.filter===i?'on':''}" aria-pressed="${V.filter===i}" ${tip('Filter markers and navigation within the active selection. Counts cover the field.')}>${i===4?'Candidates':`<span style="color:${ink[i]}">${symbol[i]}</span> ${cats[i]}`} <b>${count(i===4?n:V.tot[i])}</b></button>`).join('')+`<span class="delta" id="delta"></span>`
 const active=recordingRule()
 $('#skyRules')?.remove()
 $('.observatory').insertAdjacentHTML('beforeend',`<div id="skyRules"><span>F087 presets</span><div class="seg">${['E','F'].map(k=>`<button data-sky="${k}" aria-pressed="${k===active}" class="${k===active?'on':''}" ${tip('Apply the Flat Template average preset. '+(k==='E'?'Select by color OR fitted peak.':'Use the F₂-tuned rule from the simulated sample.'))}>${k==='E'?'Original union':sampleLabel('F')}</button>`).join('')}</div><span id="skyChange">${active?'Union → tuned · '+c.retained+' retained · −'+c.lost+' / +'+c.added:(s.name!=='expansion'||s.b!==1?'Exploratory view':s.prior==='EM'?'Reselected with field EM':'Custom settings')}</span></div>`)
 for(const a of $$('[data-sky]'))a.onclick=()=>{
   const q=presets('sky')
   if(a.dataset.sky==='F')Object.assign(q,meta.tuned)
   V.s=s=q;refresh()
 }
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
 id=V.events?.aliases?.[id]||id
 if(!V.events?.index.has(id)){notify('Source ID not found. Check the field or choose an example.');return}
 const t=++detailRev
 V.pick=id;V.d=null
 $('#title').textContent=id;$('#flags').textContent='Reading photometry…';$('#inspect').innerHTML=''
 $('#find').value=''
 const imageReady=paintSky(center)
 try{
   const d=await api('detail',{...s,id})
   await imageReady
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
 c.setTransform(r,0,0,r,0,0);c.clearRect(0,0,w,h);c.font=(w>920?16:w>610?14:w>380?13:12)+'px -apple-system, Arial, sans-serif';c.lineCap='round';c.lineJoin='round';c.textBaseline='middle'
 const line=(x,y,u,v,t=C.grid,b=1,d=[])=>{c.strokeStyle=t;c.lineWidth=b;c.setLineDash(d);c.beginPath();c.moveTo(x,y);c.lineTo(u,v);c.stroke();c.setLineDash([])}
 const text=(m,x,y,t=C.muted,align='center')=>{c.fillStyle=t;c.textAlign=align;c.fillText(m,x,y)}
 const dot=(x,y,z,fill,border,width=1.6)=>{c.beginPath();c.arc(x,y,z,0,2*Math.PI);if(fill){c.fillStyle=fill;c.fill()}if(border){c.strokeStyle=border;c.lineWidth=width;c.stroke()}}
 return {w,h,c,line,text,dot}
}
function fill(inp){
 let n=(+inp.value-inp.min)/(inp.max-inp.min)
 inp.style.setProperty('--fill',n*100+'%')
}
const spec={b0:['',-1,5,0,2.5,C.gold],xmax:['',-1.5,2,-.6,1.5,C.aqua],a:['',0,3,0,3,C.purple],b1:['',-1,4,-.5,2.5,C.purple],tau:['',0,1,0,1,C.aqua],primary:['',0,50,0,15,C.gold],secondary:['',0,50,0,15,C.gold],veto:['',0,50,0,10,C.aqua],k:['',.5,3,.5,3,C.aqua]}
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
 <div id="margin" class="small" ${tip("Vertical color minus the sloping threshold, in magnitudes. This is a geometric difference, not a statistical significance. The minimum color, red color and signal cuts apply separately.")}></div>
 <div class="rules">${s.rule==='q'?'<div class="weightNote" id="weightNote"></div>':''}${['b0','xmax','a','b1',...(s.rule==='q'?['tau']:[])].map(k=>rule(k)).join('')}
 <div class="line"><button class="flat small" id="advanced">Signal &amp; limits ↗</button><button class="flat small" id="resetCuts" ${tip("Restore the default color, signal-to-noise and weight thresholds for this dropout band.")}>Reset cuts</button></div></div>`
 $('#why').onclick=()=>why(d);$('#advanced').onclick=advanced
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
 if($('#weightNote'))$('#weightNote').textContent='Model weight '+(ok(d.q)?d.q>0&&d.q<.001?'<0.001':d.q>.999?'>0.999':fmt(d.q,3):'unavailable')+' · uncalibrated'
 $('#colorVote').innerHTML=`Color <b class="${pass?'good':'warn'}">${desc}</b>　Fit <b class="${fit?'good':'warn'}">${val}</b>`
 $('#xy').innerHTML=`<span>${x} <b>${ok(d.x)?fmt(d.x,3):d.valid[s.b+1]&&d.valid[s.b+2]?'undefined':'missing'}</b></span><span>${y} ${d.lim&&ok(d.y)?'≥':''} <b>${ok(d.y)?fmt(d.y,3):d.valid[s.b]&&d.valid[s.b+1]?'undefined':'missing'}</b></span>`
 $('#xy').title='Cuts use unrounded colors. '+x+' '+fmt(d.x,9)+' · '+y+' '+(d.lim&&ok(d.y)?'≥ ':'')+fmt(d.y,9)
 const cut=s.a*d.x+s.b1,delta=d.y-cut
 const mag=v=>fmt(v,Math.abs(delta)<.001?6:3)
 let note
 if(!d.required)note='Missing required band · color selection unavailable'
 else if(!ok(d.x)||!ok(d.y))note='Undefined color · no diagonal comparison'
 else if(!a.sn[j])note='Signal cut failed · see Selection tests'
 else if(d.x>=s.xmax)note='Red color exceeds or meets its maximum'
 else{
   const gap=(delta>0?'+':'')+mag(delta)
   note='<span>Diagonal requires <b>'+y+' &gt; '+mag(cut)+'</b></span>'+
     '<strong class="'+(delta>0?'good':'warn')+'">'+(d.lim?'Limit − cut ':'Margin ')+gap+' mag</strong>'
 }
 $('#margin').innerHTML=note
 drawColors()
}
function changeCut(k,v){
 if(s[k]===v)return
 s[k]=v
 if(k==='tau')bar()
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
 // Match the sky reticle. Keep the exact color at the center and the label clear of it.
 const pick=marked.find(p=>p[2]===V.pick)
 if(pick){
   const [x,y,id,v,j]=pick
   const dir=x<(L+R)/2?1:-1,dy=y<T+48?1:-1
   c.font='600 12px -apple-system, Arial, sans-serif'
   const width=c.measureText(id).width+14
   const left=clamp(x+dir*27-(dir<0?width:0),L+2,R-width-2),top=clamp(y+dy*62-10,T+2,U-22)
   const endpoint=dir>0?left:left+width
   for(const [color,width] of [['#081321',4],['#fff',1.5]]){
     line(x,y,x+dir*16,top+10,color,width)
     line(x+dir*16,top+10,endpoint,top+10,color,width)
   }
   c.fillStyle='#081321';c.fillRect(left,top,width,20)
   c.strokeStyle='#dfefff';c.lineWidth=1;c.strokeRect(left,top,width,20)
   text(id,left+width/2,top+10,'#fff')
   dot(x,y,12,'#081321c9','#081321',5)
   dot(x,y,12,null,'white',2.5)
   dot(x,y,5,ink[v],'#081321',1)
   if(a.limit[j]){
     line(x,y-6,x,y-19,'white',1.7)
     line(x-3,y-16,x,y-19,'white',1.7);line(x+3,y-16,x,y-19,'white',1.7)
   }
 }else{
   const j=a.index.get(V.pick)
   if(a.required[j]&&ok(a.x[j])&&ok(a.y[j])){
     c.fillStyle='#081321';c.fillRect(L,T,dx,21)
     text(V.pick+' · outside plot range',(L+R)/2,T+11,C.fg)
   }
 }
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
 if(meta.version!==5)throw Error('Wrong server. Use the local server.')
 enableHelp()
 for(const a of $$('[data-page]'))a.onclick=()=>openPage(a.dataset.page)
 for(const a of $$('[data-tab]'))a.onclick=()=>{V.tab=a.dataset.tab;inspector()}
 for(const a of $$('[data-jump]'))a.onclick=()=>next(+a.dataset.jump)
 $('#search').onsubmit=e=>{e.preventDefault();pick($('#find').value.trim().toUpperCase(),true)}
 $('#examples').onclick=examples;$('#reset').onclick=reset;$('#record').onclick=()=>{
   closeModal();AtlasSky.dispose()
   for(const k of ['sky','population','selection'])views[k]=newView(k)
   openPage('sky')
 }
 $('#modal .dialoghead button').onclick=closeModal
 $('#modal').onclick=e=>{if(e.target===$('#modal')&&e.clientX>0){const a=e.target.getBoundingClientRect();if(e.clientX<a.left||e.clientX>a.right||e.clientY<a.top||e.clientY>a.bottom)closeModal()}}
 for(const k of ['sky','population','selection'])views[k]=newView(k)
 openPage(location.hash.slice(1)||'sky')
 let delay;window.addEventListener('resize',()=>{clearTimeout(delay);delay=setTimeout(()=>{if(busy)return;if(page==='sky'&&V.d)inspector();else if(page==='selection'&&V.data)paintPR();else if(page==='population'&&V.data)plotPath()},60)})
}
async function start(){
 if(location.protocol==='file:'){document.body.innerHTML='<div style="max-width:580px;margin:12vh auto"><h2>Dropout Atlas</h2><p>Run <code>python atlas.py</code>, then open <a href="http://127.0.0.1:8736/">the local viewer</a>.</p></div>';return}
 try{meta=await api('meta');B=meta.config.bands;W=meta.config.windows;boot()}
 catch(e){$('#loading').hidden=false;$('#loading').textContent=e.message+' Reload to retry.';console.error(e)}
}
start()
