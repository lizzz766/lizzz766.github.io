/* Local-only conceptual explainer; shared time axis via a single clipping window. */
(() => {
 const root=document.querySelector('.demo');if(!root)return;
 const play=root.querySelector('.demo-play'),pause=root.querySelector('.demo-pause'),status=root.querySelector('.demo-status'),win=root.querySelector('.demo-window');
 if(!win||typeof requestAnimationFrame!=='function')return;
 play.hidden=false;pause.hidden=false;let raf=0,elapsed=0,last=null,running=false;const duration=6200;
 const render=()=>win.setAttribute('width',String(630*Math.min(1,elapsed/duration)));
 function tick(now){if(!running)return;if(last!==null)elapsed+=now-last;last=now;render();if(elapsed>=duration){running=false;pause.disabled=true;status.textContent='Complete · IILT decays, EMT grows';return;}raf=requestAnimationFrame(tick);}
 play.addEventListener('click',()=>{cancelAnimationFrame(raf);running=false;elapsed=0;last=null;
 if(matchMedia('(prefers-reduced-motion: reduce)').matches){win.setAttribute('width','630');pause.disabled=true;status.textContent='Reduced-motion preference: static comparison shown.';return;}
 render();running=true;pause.disabled=false;pause.textContent='Pause';play.textContent='Replay animation';status.textContent='Playing · shared normalized time axis';raf=requestAnimationFrame(tick);});
 pause.addEventListener('click',()=>{if(pause.disabled)return;if(running){running=false;cancelAnimationFrame(raf);pause.textContent='Resume';status.textContent='Paused';}else{running=true;last=null;pause.textContent='Pause';status.textContent='Playing · shared normalized time axis';raf=requestAnimationFrame(tick);}});
})();