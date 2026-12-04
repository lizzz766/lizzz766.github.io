import {createCore} from './emt-core.js';
import {weightBundle} from './emt-weights.js';
const core=createCore();
self.onmessage=({data:p})=>{
 try{
  if(![...p.D,...p.M,p.dv,p.alpha].every(x=>Number.isFinite(x)&&x>0)||p.D.length!==3||p.M.length!==3||!['frozen','diagonal'].includes(p.weight))throw Error('Invalid positive model parameters.');
  self.postMessage({stage:'Computing the two linearized time responses…'});
  const time=core.simulate(p);
  self.postMessage({stage:'Computing frequency response and structured μ bounds…'});
  const freq=core.scan(p,weightBundle);
  const peaks=freq.filter((v,i)=>i>0&&i<freq.length-1&&v.upper>=freq[i-1].upper&&v.upper>=freq[i+1].upper).sort((a,b)=>b.upper-a.upper).slice(0,3);
  for(const peak of peaks){
   const h=Math.max(.01,peak.om*.0003),lo=peak.om-20*h;
   for(let j=0;j<=40;j++){const om=lo+j*h;if(om>1&&om<3162.28)freq.push({om,...core.bounds(core.loop(om,p,weightBundle))});}
  }
  freq.sort((a,b)=>a.om-b.om);
  if(!freq.every(x=>[x.om,x.lower,x.upper,x.unscaled].every(Number.isFinite)))throw Error('Nonfinite frequency response.');
  self.postMessage({done:true,time,freq,parameters:p,op:core.operatingPoint,residual:core.eqResidual(p),source:weightBundle.sha});
 }catch(e){self.postMessage({error:String(e.message||e)});}
};