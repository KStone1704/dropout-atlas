/* A deterministic visualization of the synthetic aperture catalog.
   Coordinates, profiles and display noise are invented. The fit uses signed fluxes
   directly, never pixel values from these contrast-stretched display buffers. */
'use strict';
function renderField({ids, flux, first}) {
  const w=1560, h=1080, N=w*h, n=1;
  let seed=94832;
  const random=()=>((seed=Math.imul(1664525,seed)+1013904223>>>0)/4294967296);
  const normal=()=>Math.sqrt(-2*Math.log(1-random()))*Math.cos(random()*Math.PI*2);
  const planes=Array.from({length:6},()=>new Float32Array(N));
  const positions=[], records=[], sources=[];
  const origin=ids.indexOf(first);
  for(let j=0;j<ids.length;j++){
    let x,y;
    do {
      x=j===origin?w/2:32+random()*(w-64);
      y=j===origin?h/2:32+random()*(h-64);
    } while(j!==origin && ((x-w/2)**2+(y-h/2)**2<42**2 ||
      positions.some(p=>(x-p[1])**2+(y-p[2])**2<11**2)));
    positions.push([ids[j],x,y]);
    records.push({key:ids[j],valid:Array(6).fill(true)});
    const f=flux[j], size=1.15+3.1*random()**2;
    sources.push([x,y,size,.45+.55*random(),Math.PI*random(),f]);
  }
  // Add faint background structure and a handful of foreground point sources.
  // These give visual context and have no entries in the detection table.
  for(let j=0;j<6500;j++){
    const x=random()*w,y=random()*h;
    const l=1.1+random()**5*15, c=random()-.48;
    sources.push([x,y,.7+random(),.64+random()*.36,random()*Math.PI,
                  planes.map((_,k)=>l*Math.exp((k-3)*c*.55))]);
  }
  const stars=[[.35,.6,1800],[.63,.35,840],[.72,.67,2850],[.19,.38,820],[.43,.29,520],[.78,.26,460],[.19,.68,600]];
  for(const [u,v,L] of stars){
    const x=u*w,y=v*h,c=random()*.4-.23;
    const f=planes.map((_,j)=>L*Math.exp(c*(j-2)));
    for(const [width,scale] of [[1.4,1],[4,.85],[10,.68],[22,.52]])
      sources.push([x,y,width,1,0,f.map(t=>t*scale)]);
    for(let j=0;j<4;j++)
      sources.push([x,y,L/80+9,.79/(L/80+9),j*Math.PI/4+.15,f.map(t=>t*(j%2?.074:.125))]);
  }
  for(const [cx,cy,a,ratio,theta,f] of sources){
    const co=Math.cos(theta),si=Math.sin(theta),b=Math.max(.62,a*ratio);
    const r=Math.ceil(3.7*a), area=1/(2*Math.PI*a*b);
    const xmax=Math.min(w,Math.ceil(cx+r)), ymax=Math.min(h,Math.ceil(cy+r));
    for(let y=Math.max(0,Math.floor(cy-r));y<ymax;y++){
      for(let x=Math.max(0,Math.floor(cx-r));x<xmax;x++){
        const dx=x+.5-cx,dy=y+.5-cy;
        const rr=((dx*co+dy*si)/a)**2+((dy*co-dx*si)/b)**2;
        if(rr>13)continue;
        const profile=Math.exp(-.5*rr)*area;
        for(let k=0;k<6;k++)planes[k][y*w+x]+=profile*Math.max(0,f[k]);
      }
    }
  }
  const layers=new Map();
  const canvas=()=>Object.assign(document.createElement('canvas'),{width:w,height:h});
  const rgb=new Uint8ClampedArray(4*N);
  const bands=['F062','F087','F106','F129','F158','F184'];
  for(let k=0;k<6;k++){
    const tile=canvas(),c=tile.getContext('2d'),img=c.createImageData(w,h);
    const channel=2-Math.floor(k/2);
    for(let j=0;j<N;j++){
      const val=planes[k][j]+normal()*.12;
      const grey=28+Math.asinh(val*3.2)*57;
      const i=j*4;
      img.data[i]=img.data[i+1]=img.data[i+2]=grey;
      img.data[i+3]=255;
      rgb[i+channel]+=Math.max(0,6+Math.asinh(val*2.55)*25);
      rgb[i+3]=255;
    }
    c.putImageData(img,0,0);
    layers.set(bands[k],tile);
  }
  const color=canvas();
  color.getContext('2d').putImageData(new ImageData(rgb,w,h),0,0);
  layers.set('RGB',color);
  const apertures=canvas(),c=apertures.getContext('2d');
  c.strokeStyle='#61e6d9';c.lineWidth=1;
  for(const [,x,y] of positions){
    c.beginPath();c.arc(x,y,.2/.055,0,2*Math.PI);c.stroke();
  }
  layers.set('segments',apertures);
  return {n,w,h,scale:.055,north:0,positions,records,layers};
}
