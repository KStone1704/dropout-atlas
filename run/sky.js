/* Native sky explorer. Pixel transforms never feed the measurement pipeline. */
(() => {
  'use strict';
  const bands=['F062','F087','F106','F129','F158','F184'];
  const regionNames={pilot:'Original crop',expansion:'2×2 mosaic'};
  const visits=['Sep 29 · 2','Oct 11 · 1','Oct 11 · 2'];
  const clamp=(a,b,c)=>Math.max(b,Math.min(a,c));
  const fmt=(x,n=2)=>Number.isFinite(x)?x.toFixed(n):'—';
  const pm=(x,e)=>Number.isFinite(x)&&Number.isFinite(e)?fmt(x,1)+' ± '+fmt(e,1):'—';
  const esc=x=>String(x).replace(/[&<>"']/g,k=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[k]));
  const row=(...items)=>'<tr>'+items.map(x=>'<td>'+x+'</td>').join('')+'</tr>';
  const table=(names,rows)=>'<div class="as-table"><table><thead><tr>'+names.map(x=>'<th scope="col">'+x+'</th>').join('')+'</tr></thead><tbody>'+rows.join('')+'</tbody></table></div>';
  const details=(title,body)=>'<details><summary>'+title+'</summary>'+body+'</details>';
  const caption=x=>'<p class="as-caption">'+x+'</p>';
  const raster=new Map(),tables=new Map();
  function cached(map,url,cap,loader){
    if(map.has(url)){
      const hit=map.get(url);map.delete(url);map.set(url,hit);return hit;
    }
    const item=loader(url).catch(err=>{map.delete(url);throw err});
    map.set(url,item);
    if(map.size>cap)map.delete(map.keys().next().value);
    return item;
  }
  const image=url=>cached(raster,url,20,(src)=>new Promise((ok,fail)=>{
    const img=new Image();
    img.decoding='async';
    img.onload=()=>ok(img);
    img.onerror=()=>fail(new Error('Image unavailable. Reload this view to retry.'));
    img.src=src;
  }));
  const json=url=>cached(tables,url,14,async src=>{
    const response=await fetch(src);
    if(!response.ok)throw new Error('Sky records are unavailable. Check the local server and reload.');
    return response.json();
  });
  const newCanvas=(w,h)=>Object.assign(document.createElement('canvas'),{width:w,height:h});
  function instrumentStatus(pt){
    if(pt[3]&&pt[4])return 'Sky + detector match';
    if(pt[3])return 'Detector match';
    if(pt[4])return 'Sky match';
    return !pt[5]||!pt[6]?'Limited follow-up':'No repeat match';
  }
  function evidence(d,pt){
    const key=d.key,pilot=!!d.common;
    const flag=instrumentStatus(pt),note=meta.notes[key];
    const meaning=pt[3]&&pt[4]?'Later peaks fit both hypotheses. Sky light and detector structure may overlap.':
      pt[3]?'The peaks follow the detector position as the telescope moves. An instrumental artifact is possible.':
      pt[4]?'Later peaks recur at this position on the sky. That supports repeatability. The redshift remains unknown.':
      !pt[5]||!pt[6]?'Follow-up images have too little coverage to test both positions fully. A missing catalog match provides no flux limit.':
      'Neither position meets the repeat rule. A faint, variable or blended source may go undetected.';
    const summary=(label,matched,covered,tested)=>{
      const hits=matched.filter(x=>x>=2).length, available=covered.filter(x=>x>=2).length;
      return '<span><small>'+label+'</small><b>'+(available?hits+' of '+available+' visits':'No usable visits')+'</b><small>'+(tested?'with ≥2 matching bands':'insufficient coverage')+'</small></span>';
    };
    let html='<div class="as-note'+(pt[3]||d.weak?' as-alert':'')+'"><strong>'+flag+'.</strong> '+meaning+'</div>';
    html+='<div class="as-checks">'+summary('Fixed sky position',d.fixed,d.fixedCoverage,pt[6])+summary('Predicted detector position',d.inst,d.instrumentCoverage,pt[5])+'</div>';
    html+=caption('Each total counts later visits with at least two covered bands. A match requires two or more bands in at least two visits. Neither test confirms a high redshift.');
    if(note)html+='<p class="as-case"><b>'+esc(note[0])+'.</b> '+esc(note[1])+'</p>';
    if(!pt[5]||!pt[6])html+=caption('Insufficient coverage at the '+[!pt[5]?'detector':'',!pt[6]?'sky':''].filter(Boolean).join(' and ')+' position.');
    if(pt[3]&&!pt[7])html+=caption(pilot?'The detector match appears only when later visits include nearby tiles beyond the original tile.':'The detector match requires later coverage beyond the four original tiles. The first-visit image is unchanged.');
    if(d.weak)html+=caption('Separate aperture check · On Sep 29 both F062 and F087 exceed 3σ at the predicted detector position in the second visit. Each is below 2σ at the fixed sky and control positions. This warning alone does not change the selection.');
    if(d.refit){
      const [band,z0,q0,z1,q1,z4]=d.refit;
      html+='<p class="as-case"><b>What if the next F062 measurement belongs here?</b> Adding it moves the Template average peak from z = '+fmt(z0,3)+' to '+fmt(z1,3)+' under a Flat prior. Weight in the '+esc(band)+' range falls from '+fmt(q0,3)+' to '+(q1<.001?'below 0.001':fmt(q1,3))+'. Quadrupling that measurement’s error gives z = '+fmt(z4,3)+'. The main fit keeps the first visit alone.</p>';
    }
    const neighbor='<button type="button" class="as-textbutton flat" data-object="'+esc(d.nearId)+'" '+tip('Inspect this nearby source in the current field. The catalog distance above can differ at tile edges.')+'>'+esc(d.nearId)+'</button>';
    html+='<div class="as-neighbor">Nearest source in this field '+neighbor+' · '+fmt(d.nearDist)+'″ away</div>';
    const frame=(n,c)=>'<span class="as-pair">'+n+' / '+c+'</span>';
    const rows=visits.map((v,j)=>row(v,frame(d.fixed[j],d.fixedCoverage[j]),frame(d.inst[j],d.instrumentCoverage[j]),fmt(d.shift[j],1)+(Number.isFinite(d.shift[j])?'″':''),...(pilot?[d.extra[j]]:[])));
    let repeat='<p>The sky test keeps the first visit’s coordinates fixed. The detector test predicts where a detector feature would land on the sky after a change of pointing and orientation. Both checks can succeed for one source.</p>';
    repeat+=caption('Entries count matching / covered bands. In each band, predicted position and catalog peak must be mutual nearest neighbors less than 0.10″ apart. Shift is the separation of the two predicted positions'+(pilot?'. Extra counts detector matches in adjacent tiles.':'.'));
    repeat+=table(['Visit','Sky','Detector','Shift',...(pilot?['Extra']:[])],rows);
    repeat+=caption('The first visit was Sep 29, 2026. Dates use UTC. The number after the date identifies the visit that day. A dash means no prediction was available.');
    if(pilot){
      repeat+=caption('The original one-tile check found '+d.legacySky.join(', ')+' sky matches and '+d.legacyInst.join(', ')+' detector matches in bands across these three visits, in order. The wider test checks coverage and pointing for each band.');
    }else{
      repeat+=caption('Restricting follow-up to the inner four tiles gives '+d.legacyInst.join(', ')+' detector matches in bands across the three visits, in order.');
    }
    html+=details('Where do later peaks appear?',repeat);
    if(pilot){
      let catalogs=caption('The catalog tables use the original point spread function (PSF) and formal aperture errors. S/N is flux divided by its quoted error. Missing rows provide no flux limit.');
      catalogs+=table(['Sky S/N',...bands],['Sep 29 · 1',...visits].map((v,j)=>row(v,...d.sn[j].map((x,k)=>fmt(x,1)+(d.near[j][k]?'†':'')+(d.warning[j][k]>0?'!':'')))));
      catalogs+=caption('This separate sky comparison uses a 0.15″ catalog search with isolation checks. † marks a neighbor within 0.6″. ! marks a catalog warning. A dash means no unique measurement. All six filters cover the center on '+['Sep 29 · 1',...visits].filter((v,i)=>d.common[i]).join(', ').replace(/^$/,'none of the visits')+'.');
      if(d.instrumentSN.flat().some(Number.isFinite)){
        catalogs+=table(['Detector S/N',...bands],visits.map((v,j)=>row(v,...d.instrumentSN[j].map(x=>fmt(x,1)))));
        catalogs+=caption('The detector-position measurements require the stricter 0.10″ mutual match. A dash means no usable match.');
      }
      html+=details('Catalog signal-to-noise by visit',catalogs);
      const short={'v01001':'1','v01002':'2','instrument':'detector','sky':'sky','shift1arcsec':'control'};
      let text='<p>Compare two visits on Sep 29 with the same 0.20″ radius aperture. Visit 1 fixes the sky position. Visit 2 checks that position, the detector prediction and a control shifted by 1″ from the detector prediction along the image x axis.</p>';
      text+=caption('Flux ± estimated 1σ error is in nJy. Each cutout spans 2.47″ and shows the original PSF. Rose marks unusable pixels. The last column is the distance to the nearest catalog peak.');
      for(const b of ['f062','f087']){
        const q=d.revisit.filter(z=>z[0].endsWith(b));
        if(!q.length)continue;
        const group='<div class="as-pairs">'+q.map(([name,pos,f,e,m,me,near,other,has,dx,dy])=>{
          const title='Visit '+short[name.split('_')[0]]+' · '+short[pos];
          const url='sky/pilot/'+name+'_'+key+'_'+pos+'.png';
          return '<figure>'+(has?'<div class="as-img" style="--dx:'+(dx*100/45)+'%;--dy:'+(-dy*100/45)+'%"><img loading="lazy" alt="'+b.toUpperCase()+' '+title+'" src="'+url+'"></div>':'')+'<figcaption><b>'+title+'</b>'+pm(f,e)+'</figcaption></figure>';
        }).join('')+'</div>';
        text+='<h4>'+b.toUpperCase()+'</h4>'+group;
        text+=table(['Visit · position','Original PSF','PSF-matched','Nearest'],q.map(([name,pos,f,e,m,me,near])=>row(short[name.split('_')[0]]+' · '+short[pos],pm(f,e),pm(m,me),fmt(near,3)+(Number.isFinite(near)?'″':''))));
      }
      text+=caption('A dash indicates missing data. This independent extraction requires a usable 17 × 17 pixel patch and a local background estimate. Matching to F184 requires 49 × 49 pixels. Errors combine blank-aperture scatter with excess formal variance.');
      text+=caption('Neighboring light and local background can bias these measurements because the apertures do not mask other sources. They leave the first-visit fit unchanged.');
      html+=details('Compare apertures across two visits',text);
    }
    let loc=d.cell?'Image tile '+esc(d.cell)+' · WFI detector numbers by filter, from F062 to F184, are '+d.detectors.map(x=>x>0?x:'—').join(', ')+(d.pilot?'. Corresponding source in the crop '+esc(d.pilot):'')+'.':('Original crop · WFI detector 03.'+(d.counterpart?' Corresponding mosaic source '+esc(d.counterpart)+'.':''));
    let context='<p>The original detection contains '+d.child+' source'+(d.child===1?'':'s')+' after separating overlapping peaks. Neighboring detections mask '+fmt(100*d.inMask,1)+'% of the aperture. The nearest other bright peak is '+fmt(d.bright,1)+'″ away.</p>';
    context+=caption('Bright peaks have a detection statistic above 300 in the combined image. Catalog neighbors and the nearest source inside this field can differ near the edges.');
    context+=caption(loc+' The crop and mosaic overlap. Their source IDs depend on how each image was segmented.');
    if(d.flags)context+=caption('Catalog notes · '+esc(d.flags).replace(/coverage edge/g,'masked or missing pixels').replace(/partial depth/g,'uneven exposure coverage').replace(/star risk/g,'possible star').replace(/off-segment center/g,'center outside the source pixels').replace(/blend mask/g,'masked aperture area').replace(/deblend ×/g,'sources in original detection ×'));
    html+=details('Neighbors and source identification',context);
    const measurement=bands.map((b,j)=>{
      const reason=d.valid[j]?'Usable':!d.coverage[j]?'No coverage':!d.guard[j]?'Masked pixels':d.inMask>=.2?'Blended':'Invalid value';
      return row(b,pm(d.native[j],d.nativeErr[j]),pm(d.raw[j],d.rawErr[j]),'<span class="'+(d.valid[j]?'':'as-fail')+'">'+reason+'</span>',String(Number(d.contributors[j]).toString(2).split('1').length-1));
    });
    html+=details('Aperture fluxes and masks from the first visit',caption('Flux ± formal 1σ error in nJy for the original point spread function (PSF) and for the PSF matched to F184. The values precede masking. The last column counts exposures contributing at the center.')+table(['Band','Original PSF','PSF-matched','Status','Exposures'],measurement)+
      caption('The fit uses empirical errors on usable fluxes. It excludes bands with bad pixels in a 17 × 17 patch (11 × 11 for F184), invalid flux or error, or at least 20% of the aperture masked by neighbors. An excluded band supplies no flux limit.')+
      (pilot?caption('Missing fraction of the absolute PSF kernel weights, F062 through F158 in order · '+d.pixelLoss.map(x=>fmt(x,3)+'%').join(', ')+'. Large-aperture F062 fluxes of bright control sources differ by about 14% between September and October. The results include no adjustment for this difference.'):''));
    return html;
  }
  function controls(pilot){
    const layer=(key,label,note)=>'<label '+tip(note)+'><input type="checkbox" data-layer="'+key+'"> '+label+'</label>';
    const range=(key,label,lo,hi)=>'<label>'+label+' <input type="range" min="'+lo+'" max="'+hi+'" data-style="'+key+'" aria-label="'+label+' in percent"><output data-readout="'+key+'">100%</output></label>';
    const control=(act,label,note)=>'<button data-act="'+act+'" '+tip(note)+'>'+label+'</button>';
    return '<div class="as-view"><div class="as-toolbar">'+
      '<label for="asBand">Image</label><select id="asBand" aria-label="Display band" '+tip('Show one filter or a six-band color image. This changes the display only.')+'>'+['RGB',...bands].map(b=>'<option>'+b+'</option>').join('')+'</select>'+
      '<button data-act="options" aria-expanded="false" aria-controls="asOptions" id="toggleLayers" '+tip('Show image layers, marker definitions and display controls.')+'>Layers ⌄</button><span class="as-guide"></span>'+
      '<button data-step="0.625" aria-label="Zoom out" '+tip('Zoom out by a factor of 1.6.')+'>−</button><button data-step="1.6" aria-label="Zoom in" '+tip('Zoom in by a factor of 1.6.')+'>+</button>'+
      control('fit','Full field','Show the whole observed field. This is 1× zoom.')+control('focus','Locate','Center the image on the current source and zoom in if needed.')+'</div>'+
      '<div class="as-options" hidden id="asOptions"><div class="optrow">'+
      layer('cuts','Candidates','Show markers for the candidate group selected below the image.')+
      layer('peaks','All detections','Show all source centers as small white dots, including excluded sources. Click a center to inspect it.')+
      layer('inst','× Detector matches','Mark positions that match the detector prediction across visits. They can include real sky light.')+
      layer('legacy',pilot?'Limit × to one tile':'Limit × to four tiles','Use the narrower follow-up search for detector markers only. To change selection, choose the field with limited checks.')+
      layer('seg','Source pixels','Aqua marks groups of pixels assigned to detected sources.')+
      layer('bad','Coverage gaps','Orange marks incomplete band coverage and violet marks no usable band. This layer combines all six filters.')+
      '</div><div class="optrow">'+range('brightness','Brightness',40,240)+range('contrast','Contrast',60,190)+
      '<label '+tip('Interpolate the display between pixels when zooming.')+'><input type="checkbox" data-style="smooth"> Smooth pixels</label>'+
      control('restore','Reset display','Restore RGB, default layers and display settings. Keep the selected source, position and zoom.')+'</div>'+
      '<div class="as-layer-note"></div><details class="as-how"><summary>Read the image and cutouts</summary>'+
      '<p>White brackets locate the selected source. The scale bar shows arcseconds and the arrow points north. The zoom factor is relative to Full field. A white dot marks a detection when All detections is on.</p>'+
      '<p>Each cutout spans 2.47″. A solid circle shows a usable aperture of radius 0.20″. A dashed circle and † mark a band excluded from the fit. '+(pilot?'Rose pixels lack usable data in that filter.':'Orange pixels lack some of the six bands. Rose pixels lack all six. The colors summarize coverage across filters.')+' Open Photometry for the signed fluxes and reasons for exclusion.</p>'+
      '<p>Drag to pan or scroll to zoom. After focusing the image, use arrow keys to pan, + and − to zoom, Home for the full field and Enter to inspect the nearest source to the center.</p></details></div>'+
      '<div class="as-viewport"><canvas tabindex="0" class="as-map" aria-label="Roman sky image. Click a source to inspect it. Drag to pan, scroll to zoom or press Home for the full field."></canvas><span role="status" class="as-hint">Loading image…</span><div id="mapStatus" aria-label="Display band and zoom relative to the full field"></div></div></div>'+
      '<div class="as-selected" aria-live="polite"></div>';
  }
  let state=null, serial=0;
  const alive=s=>state===s&&s.host.isConnected;
  const dataPath=s=>'sky/'+s.region+'/';
  function paintSetup(s){
    const root=s.host,map=s.map,$=s.$;
    const point=ev=>{const r=map.getBoundingClientRect();return {x:ev.clientX-r.left,y:ev.clientY-r.top}};
    const pointerDistance=(x,y)=>Math.hypot(x-s.drag.x,y-s.drag.y);
    function nearest(x,y,limit=13){
      let chosen=null,d=limit;
      for(const p of s.field.positions){
        const [px,py]=screen(s,p[1],p[2]);
        if(px<0||py<0||px>s.w||py>s.h)continue;
        const r=Math.hypot(x-px,y-py);const score=r-(s.layers.cuts&&!s.layers.peaks&&s.groups?.[p[0]]&&r<8?8:0);
        if(score<d){chosen=p;d=score}
      }
      return chosen;
    }
    function report(m){
      $('.as-guide').textContent=m||'Drag to pan · click a source';
    }
    map.onpointerdown=e=>{
      if(e.button!==0)return;
      map.focus({preventScroll:true});
      map.setPointerCapture(e.pointerId);s.$('.as-options').hidden=true;s.$('#toggleLayers').setAttribute('aria-expanded','false');s.drag={...point(e),cx:s.cx,cy:s.cy,uid:e.pointerId,moved:false};
    };
    map.onpointermove=e=>{
      const p=point(e);
      if(s.drag&&s.drag.uid===e.pointerId){
        if(pointerDistance(p.x,p.y)>4)s.drag.moved=true;
        if(s.drag.moved){s.cx=s.drag.cx-(p.x-s.drag.x)/s.zoom;s.cy=s.drag.cy-(p.y-s.drag.y)/s.zoom;redraw(s)}
        return;
      }
      const candidate=nearest(p.x,p.y);
      report(candidate?candidate[0]+' · '+instrumentStatus(candidate):null);
    };
    map.onpointerleave=()=>report();
    map.onpointercancel=map.onlostpointercapture=()=>{s.drag=null};
    map.onpointerup=e=>{
      const p=point(e);
      if(!s.drag||s.drag.uid!==e.pointerId)return;
      const click=!s.drag.moved&&pointerDistance(p.x,p.y)<5;
      s.drag=null;
      if(click){
        const q=nearest(p.x,p.y);
        if(q)s.onPick(q[0],true);
        else report('No nearby source center');
      }
    };
    map.ondblclick=e=>{const p=point(e);magnify(s,1.7,p.x,p.y)};
    map.onwheel=e=>{
      if(innerWidth<870&&document.activeElement!==map&&!e.shiftKey)return;
      e.preventDefault();
      const p=point(e);
      magnify(s,Math.exp(clamp(-e.deltaY*.002,-.5,.5)),p.x,p.y);
    };
    map.onkeydown=e=>{
      const d={ArrowUp:[0,-1],ArrowDown:[0,1],ArrowLeft:[-1,0],ArrowRight:[1,0]}[e.key];
      if(d){s.cx+=d[0]*70/s.zoom;s.cy+=d[1]*70/s.zoom;redraw(s)}
      else if(e.key==='+'||e.key==='=')magnify(s,1.6);
      else if(e.key==='-')magnify(s,.625);
      else if(e.key==='Home')fit(s);
      else if(e.key==='Enter'){const q=nearest(s.w/2,s.h/2,Infinity);if(q)s.onPick(q[0])}
      else return;
      e.preventDefault();
    };
    root.onclick=e=>{
      const btn=e.target.closest('button');
      if(!btn||!root.contains(btn))return;
      const a=btn.dataset;
      if(a.step)magnify(s,+a.step);
      if(a.object)s.onPick(a.object);
      if(a.act==='fit')fit(s);
      if(a.act==='focus')locate(s);
      if(a.act==='options'){
        $('.as-options').hidden=!$('.as-options').hidden;
        btn.setAttribute('aria-expanded',String(!$('.as-options').hidden));
      }
      if(a.act==='restore'){
        s.band='RGB';s.brightness=s.contrast=100;s.smooth=true;
        Object.assign(s.layers,{seg:false,bad:false,inst:false,peaks:false,legacy:false,cuts:true});
        $('#asBand').value='RGB';
        for(const q of root.querySelectorAll('[data-layer]'))q.checked=s.layers[q.dataset.layer];
        for(const q of root.querySelectorAll('input[type=range]'))q.value='100';
        $('[data-style=smooth]').checked=true;
        redraw(s);stampOptions(s);
      }
      if(a.band){$('#asBand').value=s.band=a.band;redraw(s);stampOptions(s)}
    };
    root.oninput=e=>{
      const t=e.target;
      if(t.id==='asBand')s.band=t.value;
      if(t.dataset.layer){
        s.layers[t.dataset.layer]=t.checked;
        if(t.dataset.layer==='legacy'&&t.checked){s.layers.inst=true;$('[data-layer=inst]').checked=true}
      }
      if(t.dataset.style)s[t.dataset.style]=t.type==='checkbox'?t.checked:+t.value;
      redraw(s);stampOptions(s);
    };
    report();
    s.$('.as-options').onkeydown=e=>{
      if(e.key==='Escape'){
        s.$('.as-options').hidden=true;
        s.$('#toggleLayers').setAttribute('aria-expanded','false');
        s.$('#toggleLayers').focus();
      }
    };
    s.ro=new ResizeObserver(()=>{
      if(!alive(s)||!s.host.clientWidth)return;
      size(s);
      if(s.fitting)fit(s);
      else redraw(s);
    });
    s.ro.observe($('.as-viewport'));
  }
  function size(s){
    const r=s.map.getBoundingClientRect();
    s.w=r.width;s.h=r.height;s.dpr=Math.min(devicePixelRatio||1,2);
    s.map.width=Math.max(1,Math.round(s.w*s.dpr));
    s.map.height=Math.max(1,Math.round(s.h*s.dpr));
    s.min=Math.min(s.w/s.W,s.h/s.H)||.01;
  }
  function fit(s){
    s.cx=s.W/2;s.cy=s.H/2;s.zoom=s.min;redraw(s);s.fitting=true;
  }
  function locate(s){
    if(!s.point){fit(s);return}
    s.cx=s.point[1];s.cy=s.point[2];s.zoom=Math.max(s.zoom,1.35);redraw(s);
  }
  function magnify(s,factor,x=s.w/2,y=s.h/2){
    const z=clamp(s.zoom*factor,s.min,11);
    s.cx+=(x-s.w/2)*(1/s.zoom-1/z);s.cy+=(y-s.h/2)*(1/s.zoom-1/z);
    s.zoom=z;redraw(s);
  }
  const screen=(s,x,y)=>[s.w/2+(x-s.cx)*s.zoom,s.h/2+(y-s.cy)*s.zoom];
  function redraw(s){
    if(!alive(s)||!s.field)return;
    s.fitting=false;
    s.zoom=clamp(s.zoom,s.min,11);
    for(const [axis,width,h] of [['cx',s.W,s.w],['cy',s.H,s.h]]){
      const edge=(h/2-27)/s.zoom;
      s[axis]=edge*2>=width?width/2:clamp(s[axis],edge,width-edge);
    }
    if(s.pending)return;
    s.pending=requestAnimationFrame(()=>{s.pending=0;paint(s)});
  }
  function tiles(s,bounds){
    const {w,h,n}=s.field;
    const out=[];
    for(let j=0;j<n;j++)for(let i=0;i<n;i++){
      const x=i*w,y=(n-1-j)*h;
      if(x+w<=bounds[0]||y+h<=bounds[1]||x>=bounds[2]||y>=bounds[3])continue;
      out.push({x,y,w,h,suffix:'_'+i+'_'+j});
    }
    return out;
  }
  function texture(s,b,t){
    return image(dataPath(s)+b+t.suffix+(['coverage','segments','missing'].includes(b)?'.png':'.jpg'));
  }
  async function paint(s){
    if(!alive(s)||!s.w||!s.h||!s.host.clientWidth)return;
    const stage=++s.revision;
    const oldBand=s.lastBand;
    s.lastBand=s.band;
    const x=s.w/s.zoom/2,y=s.h/s.zoom/2;
    const whole=s.zoom<.27||(s.zoom<.42&&s.region==='expansion');
    const fragments=whole?[{x:0,y:0,w:s.W,h:s.H,suffix:'_overview'}]:tiles(s,[s.cx-x,s.cy-y,s.cx+x,s.cy+y]);
    const layers=[s.band,...(s.layers.bad?['coverage']:[]),...(s.layers.seg?['segments']:[])];
    const hint=s.$('.as-hint');
    const ctx=s.map.getContext('2d');
    ctx.setTransform(s.dpr,0,0,s.dpr,0,0);
    if(oldBand!==s.band){ctx.clearRect(0,0,s.w,s.h);hint.hidden=false;hint.textContent='Loading '+s.band+'…'}
    const wait=setTimeout(()=>{
      if(alive(s)&&s.revision===stage){hint.hidden=false;hint.textContent='Loading local image…'}
    },160);
    const legend=s.$('.as-layer-note');
    const area=s.region==='pilot'?(s.layers.legacy?'One-tile':'Four-tile'):(s.layers.legacy?'Four-tile':'Extended');
    legend.textContent=[
      s.layers.inst?area+' follow-up finds '+s.field.positions.reduce((n,p)=>n+p[s.layers.legacy?7:3],0)+' detector matches (×) in this field.':'',
      s.layers.bad?'Orange marks partial six-band coverage. Violet marks no coverage.':'',
      s.layers.seg?'Aqua marks pixels assigned to sources.':'',
      s.band==='RGB'?'RGB pairs F158 + F184 in red, F106 + F129 in green and F062 + F087 in blue.':'Showing '+s.band+'.',
      'Display changes leave all candidate counts and fits unchanged.'
    ].filter(Boolean).join(' ');
    for(const el of s.host.querySelectorAll('[data-readout]'))el.value=s[el.dataset.readout]+'%';
    try{
      const jobs=layers.flatMap(b=>fragments.map(t=>texture(s,b,t).then(img=>({img,b,t}))));
      const blocks=await Promise.all(jobs);
      if(!alive(s)||s.revision!==stage||s.pending)return;
      hint.hidden=true;
      ctx.fillStyle='#090f17';ctx.fillRect(0,0,s.w,s.h);
      for(const {img,b,t} of blocks){
        const [x,y]=screen(s,t.x,t.y);
        ctx.imageSmoothingEnabled=s.smooth&&b===s.band;
        ctx.filter=b===s.band&&(s.brightness!==100||s.contrast!==100)?'brightness('+s.brightness+'%) contrast('+s.contrast+'%)':'none';
        ctx.drawImage(img,x,y,t.w*s.zoom,t.h*s.zoom);
      }
      ctx.filter='none';ctx.imageSmoothingEnabled=true;
      overlay(s,ctx);
      s.host.dataset.skyReady=s.region+'-'+s.band;
    }catch(err){
      if(!alive(s)||s.revision!==stage)return;
      ctx.clearRect(0,0,s.w,s.h);
      hint.hidden=false;hint.textContent=err.message;
    }finally{clearTimeout(wait)}
  }
  function overlay(s,c){
    c.save();
    c.lineJoin='round';c.lineCap='round';
    const stroke=(color,width)=>{
      c.lineWidth=width+1.7;c.strokeStyle='#091115bb';c.stroke();
      c.lineWidth=width;c.strokeStyle=color;c.stroke();
    };
    const mark=(x,y,g,r)=>{
      c.beginPath();
      if(g===1){c.moveTo(x-r,y+r*.80);c.lineTo(x,y-r);c.lineTo(x+r,y+r*.80);c.closePath()}
      else if(g===2)c.rect(x-r*.82,y-r*.82,r*1.64,r*1.64);
      else if(g===3)c.arc(x,y,r,0,Math.PI*2);
      else if(g===4){c.moveTo(x-r,y-r);c.lineTo(x+r,y+r);c.moveTo(x-r,y+r);c.lineTo(x+r,y-r)}
      stroke(['','#ffc368','#b9adff','#56f4d5','#ff7996'][g],g===4?1.35:1.75);
    };
    const radius=clamp(5+8*s.zoom,4,12);
    for(const p of s.field.positions){
      const [x,y]=screen(s,p[1],p[2]);
      if(x<0||x>s.w||y<0||y>s.h)continue;
      const g=s.groups instanceof Map?s.groups.get(p[0]):s.groups?.[p[0]];
      if(s.layers.peaks){
        c.fillStyle='#eaf3ff99';c.beginPath();c.arc(x,y,clamp(s.zoom*1.6,.65,1.9),0,2*Math.PI);c.fill();
      }
      if(s.layers.cuts&&g>=1&&g<=3)mark(x,y,g,radius);
      const diff=s.changes?.[p[0]];
      if(s.layers.cuts&&diff){
        c.beginPath();c.arc(x,y,radius+4,0,2*Math.PI);
        if(diff<0)c.setLineDash([3,4]);
        stroke(diff<0?'#ff9288':diff===1?'#60f4c8':'#f6f5ff',1.6);c.setLineDash([]);
      }
      if(s.layers.inst&&p[s.layers.legacy?7:3])mark(x,y,4,radius*.62);
    }
    c.font='600 12px system-ui';c.fillStyle='white';
    if(s.point){
      const [x,y]=screen(s,s.point[1],s.point[2]);
      if(x>0&&x<s.w&&y>0&&y<s.h){
        const r=clamp(.2/s.scale*s.zoom+9,15,48);
        c.beginPath();
        for(let j=0;j<4;j++){const a=j*Math.PI/2; c.moveTo(x+r*Math.cos(a+.14),y+r*Math.sin(a+.14));c.arc(x,y,r,a+.14,a+Math.PI/2-.14)}
        stroke('#fff',1.6);
        const w=c.measureText(s.point[0]).width+12;
        const lx=clamp(x-w/2,4,s.w-w-4),ly=y>r+29?y-r-24:y+r+5;
        c.fillStyle='#0d1723d6';c.fillRect(lx,ly,w,20);c.fillStyle='white';c.fillText(s.point[0],lx+6,ly+14);
      }
    }
    const available=Math.min(95,s.w*.20);
    const bar=[.1,.2,.5,1,2,5,10,20,30,60,120].filter(v=>v/s.scale*s.zoom<available).pop()||.1;
    const L=bar/s.scale*s.zoom;
    c.shadowColor='#04090f';c.shadowBlur=4;
    c.fillStyle='#fff';c.fillText(bar+'″',15,s.h-21);
    c.beginPath();c.moveTo(15,s.h-16);c.lineTo(15,s.h-12);c.lineTo(15+L,s.h-12);c.lineTo(15+L,s.h-16);stroke('#fff',1.6);
    c.translate(s.w-22,38);c.rotate((s.field.north>180?s.field.north-360:s.field.north)*Math.PI/180);
    c.fillText('N',-5,-17);c.beginPath();c.moveTo(0,10);c.lineTo(0,-12);c.lineTo(-3,-6);c.moveTo(0,-12);c.lineTo(3,-6);stroke('#fff',1.45);
    c.restore();s.$('#mapStatus').textContent=s.band+' · '+(s.zoom/s.min).toFixed(1)+'× zoom';
  }
  function stampOptions(s){
    for(const b of s.host.querySelectorAll('button[data-band]')){
      b.setAttribute('aria-pressed',String(b.dataset.band===s.band));
      const c=b.querySelector('canvas');
      c.style.imageRendering=s.smooth?'auto':'pixelated';
      c.style.filter='brightness('+s.brightness+'%) contrast('+s.contrast+'%)';
    }
  }
  async function stamps(s,d,stage){
    const pilot=s.region==='pilot',u=45,S=180,scale=S/u;
    const x=Math.floor(s.point[1])-22,y=Math.floor(s.point[2])-22;
    const fragments=tiles(s,[x,y,x+u,y+u]);
    const valid=()=>alive(s)&&s.item===stage;
    // Read a 45-pixel native crop from registered science display tiles.
    async function small(b){
      const canvas=newCanvas(u,u);
      const c=canvas.getContext('2d',{willReadFrequently:true});
      c.imageSmoothingEnabled=false;
      for(const t of fragments){
        const img=await texture(s,b,t);
        if(!valid())return;
        c.drawImage(img,t.x-x,t.y-y);
      }
      return c.getImageData(0,0,u,u);
    }
    const mask=await small(pilot?'missing':'coverage');
    if(!valid())return;
    await Promise.all(bands.map(async (b,k)=>{
      const src=await small(b);
      if(!valid())return;
      for(let j=0;j<src.data.length;j+=4){
        if(src.data[j+3]===0){src.data.set([32,43,51,255],j)}
        // Pilot carries six independent mask bits. In the wider mosaic
        // the coverage overlay can only identify incomplete six-band support.
        else if(pilot&&(mask.data[j]&(1<<k)))src.data.set([149,49,82,255],j);
        else if(!pilot&&mask.data[j+3]>0){
          if(mask.data[j+3]>150)src.data.set([149,49,82,255],j);
          else {src.data[j]=Math.min(255,src.data[j]+48);src.data[j+1]=Math.min(255,src.data[j+1]+20)}
        }
      }
      const tile=newCanvas(u,u);tile.getContext('2d').putImageData(src,0,0);
      const out=s.$('button[data-band="'+b+'"] canvas');
      const c=out.getContext('2d');
      c.imageSmoothingEnabled=false;
      c.drawImage(tile,0,0,S,S);
      c.beginPath();c.arc((s.point[1]-x)*scale,(s.point[2]-y)*scale,.2*scale/s.scale,0,Math.PI*2);
      c.lineWidth=3.2;c.strokeStyle='#0000009e';c.stroke();
      c.lineWidth=2;c.strokeStyle=d.valid[k]?'#72ffdf':'#ffbd65';
      if(!d.valid[k])c.setLineDash([5,3]);
      c.stroke();
    }));
  }
  async function selection(s,id){
    const dst=s.$('.as-selected');
    const stage=++s.item;
    s.host.removeAttribute('data-sky-id');
    const i=s.byId.get(id);
    s.point=s.field.positions[i]||null;
    s.selected=id;
    if(!s.point){
      dst.innerHTML=caption(id?'Source ID unavailable in this field.':'Select a source to inspect its six cutouts.');
      redraw(s);return;
    }
    dst.innerHTML=caption('Loading cutouts for '+esc(id)+'…');
    const [px,py]=screen(s,s.point[1],s.point[2]);
    if(!s.started||px<30||py<30||px>s.w-30||py>s.h-30||s.center){
      s.cx=s.point[1];s.cy=s.point[2];
      if(!s.started)s.zoom=s.region==='expansion'?.225:.235;
    }
    s.started=true;s.center=false;redraw(s);
    try{
      const data=await json(dataPath(s)+'objects-'+String(Math.floor(i/128)).padStart(3,'0')+'.json');
      if(!alive(s)||s.item!==stage)return;
      const d=data[i%128];
      if(!d||d.key!==id)throw new Error('The source ID and image record disagree. Reload the page.');
      s.record=d;
      const label='First visit · 2.47″ cutouts · 0.20″ radius';
      const html='<div class="as-stamp-label"><span>'+label+'</span><span>'+(d.valid.every(Boolean)?'Select a cutout to change the image':'† Dashed circle = excluded band')+'</span></div><div class="as-stamps">'+bands.map((b,j)=>{
        const tag=d.valid[j]?'':' †';
        const why=d.valid[j]?'Usable aperture.':!d.coverage[j]?'No usable center pixel.':!d.guard[j]?'The surrounding image contains masked pixels.':d.inMask>=.2?'Neighbors mask at least 20% of this aperture.':'Invalid measurement or uncertainty.';
        const meaning=s.region==='pilot'?'Rose marks missing pixels in this band.':'Orange marks incomplete six-band coverage. Rose marks no coverage.';
        return '<button type="button" data-band="'+b+'" aria-label="Display '+b+(d.valid[j]?' · usable':' · excluded from fit')+'" '+tip('Display '+b+'. '+why+' '+meaning+' The analysis keeps the same dropout band.')+'><canvas aria-hidden="true" width="180" height="180"></canvas><span class="'+(d.valid[j]?'':'as-missing')+'">'+b+tag+'</span></button>';
      }).join('')+'</div>';
      dst.innerHTML=html;
      stampOptions(s);
      await stamps(s,d,stage);
      if(!alive(s)||s.item!==stage)return;
      s.host.dataset.skyId=id;
    }catch(error){
      if(alive(s)&&s.item===stage){
        s.selected=undefined;
        dst.innerHTML='<div class="as-problem" role="alert">'+esc(error.message)+'</div>';
      }
    }
  }
  function dispose(){
    if(!state)return;
    state.ro?.disconnect();
    if(state.pending)cancelAnimationFrame(state.pending);
    state.host.onclick=state.host.oninput=null;
    state=null;
  }
  const layerKeys=['cuts','peaks','inst','seg','bad','legacy'];
  function capture(){
    const s=state;
    if(!s?.field||!alive(s)||!s.host.dataset.skyId||!s.host.dataset.skyReady)return null;
    return {region:s.region,id:s.host.dataset.skyId,band:s.band,zoom:s.zoom,cx:s.cx,cy:s.cy,fitting:s.fitting,
      layers:{...s.layers},brightness:s.brightness,contrast:s.contrast,smooth:s.smooth};
  }
  function validView(v,region){
    return !!v&&v.region===region&&['RGB',...bands].includes(v.band)&&
      [v.cx,v.cy,v.zoom,v.brightness,v.contrast].every(Number.isFinite)&&v.zoom>0&&v.zoom<=11&&
      v.brightness>=40&&v.brightness<=240&&v.contrast>=60&&v.contrast<=190&&
      [v.smooth,v.fitting].every(x=>typeof x==='boolean')&&!!v.layers&&
      layerKeys.every(k=>typeof v.layers[k]==='boolean');
  }
  function applyView(s,v){
    if(!validView(v,s.region)||s.selected!==v.id)return;
    for(const key of ['cx','cy','zoom','brightness','contrast','band','smooth'])s[key]=v[key];
    for(const key of layerKeys)s.layers[key]=v.layers[key];
    s.$('#asBand').value=s.band;
    for(const el of s.host.querySelectorAll('[data-layer]'))el.checked=s.layers[el.dataset.layer];
    for(const el of s.host.querySelectorAll('[data-style]')){
      if(el.type==='checkbox')el.checked=s[el.dataset.style];
      else el.value=s[el.dataset.style];
    }
    if(v.fitting)fit(s);
    else redraw(s);
    stampOptions(s);
  }
  async function mount(host,options){
    const mountSequence=++serial;
    const {region,selected,groups,onPick}=options;
    if(!host)return;
    if(!Object.prototype.hasOwnProperty.call(regionNames,region)){
      dispose();host.textContent='No image for this data source.';return;
    }
    host.classList.add('at-sky');
    if(state&&host===state.host&&region===state.region&&state.map?.isConnected&&state.field){
      clearTimeout(state.fade);state.changes=null;state.groups=groups;state.onPick=onPick;
      if(state.selected!==selected){state.center=options.center;await selection(state,selected);}
      else redraw(state);
      return;
    }
    const old=state?.region===region?state:null;
    const previous=old?.field?{zoom:old.zoom,cx:old.cx,cy:old.cy,fitting:old.fitting,band:old.band,layers:{...old.layers},smooth:old.smooth,brightness:old.brightness,contrast:old.contrast}:null;
    dispose();
    host.removeAttribute('data-sky-id');
    host.removeAttribute('data-sky-ready');
    host.innerHTML=caption('Loading '+regionNames[region]+'…');
    const s=state={host,region,groups,onPick,$:sel=>host.querySelector(sel),revision:0,item:0,zoom:0,
      band:'RGB',brightness:100,contrast:100,smooth:true,
      layers:{cuts:true,peaks:false,inst:false,legacy:false,bad:false,seg:false},...previous};
    try{
      const field=await json(dataPath(s)+'lookup.json');
      if(!alive(s)||mountSequence!==serial)return;
      s.field=field;s.scale=+field.scale;
      s.W=field.n*field.w;s.H=field.n*field.h;
      s.byId=new Map(field.positions.map((p,i)=>[p[0],i]));
      host.innerHTML=controls(region==='pilot');
      s.map=s.$('.as-map');
      s.$('#asBand').value=s.band;
      for(const el of host.querySelectorAll('[data-layer]'))el.checked=s.layers[el.dataset.layer];
      for(const el of host.querySelectorAll('[data-style]')){
        if(el.type==='checkbox')el.checked=s[el.dataset.style];
        else el.value=s[el.dataset.style];
      }
      size(s);paintSetup(s);
      if(!previous)fit(s);
      const load=selection(s,selected);
      if(previous&&old.selected===selected){
        Object.assign(s,previous);
        redraw(s);s.fitting=previous.fitting;
      }
      await load;
      if(alive(s)&&mountSequence===serial&&options.restore)applyView(s,options.restore);
    }catch(error){
      if(!alive(s)||mountSequence!==serial)return;
      dispose();
      host.innerHTML='<div class="as-problem" role="alert">'+esc(error.message)+'</div>';
    }
  }
  function update(groups,changes){
    if(state?.field&&alive(state)){
      const s=state;s.groups=groups;s.changes=changes;
      clearTimeout(s.fade);redraw(s);
      if(changes)s.fade=setTimeout(()=>{if(alive(s)){s.changes=null;redraw(s)}},1550);
    }
  }
  function visitsPanel(){
    const s=state;
    return s?.record&&s.record.key===s.selected?evidence(s.record,s.point):'Record still loading. Reopen to inspect it.';
  }
  window.AtlasSky={mount,dispose,capture,validView,update,visitsPanel};
})();
