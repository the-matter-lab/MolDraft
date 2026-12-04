'use strict';
const data=JSON.parse(document.getElementById('structures').textContent);
for(const [side,s] of Object.entries(data)){
  const host=document.getElementById(side), scene=host.querySelector('.scene');
  const viewer=$3Dmol.createViewer(scene,{backgroundColor:'white',antialias:true});
  const model=viewer.addModel();
  model.addAtoms(s.atoms.map(([elem,x,y,z,bonds],i)=>({elem,x,y,z,serial:i,index:i,bonds,bondOrder:bonds.map(()=>1)})));
  viewer.setStyle({},{stick:{radius:.10},sphere:{scale:.19}});
  viewer.setStyle({elem:'H'},{stick:{radius:.045,opacity:.45},sphere:{scale:.1,opacity:.45}});
  const ringLayer=host.querySelector('.rings');
  const marks=s.focus.map(i=>{
    const ring=document.createElement('span'); ring.className='ring';
    const label=document.createElement('b');label.textContent=s.atoms[i][0]+i;ring.append(label);ringLayer.append(ring);
    const [,x,y,z]=s.atoms[i];return {ring,point:{x,y,z}};
  });
  function position(){const box=scene.getBoundingClientRect();for(const {ring,point} of marks){
    const p=viewer.modelToScreen(point);
    ring.style.left=(p.x-window.scrollX-box.left)+'px';ring.style.top=(p.y-window.scrollY-box.top)+'px';
  }}
  const frame=()=>requestAnimationFrame(position);
  viewer.setViewChangeCallback(frame);
  const reset=()=>{viewer.zoomTo({index:s.focus});viewer.zoom(.82);viewer.render();position()};
  host.querySelector('button').onclick=()=>{viewer.setView(initial);viewer.render();position()};
  if(s.focus.length===5) viewer.rotate(48,"x");
  reset();const initial=viewer.getView();
  new ResizeObserver(()=>{viewer.resize();viewer.render();position()}).observe(scene);
  window.addEventListener('scroll',frame,{passive:true});frame();
}
