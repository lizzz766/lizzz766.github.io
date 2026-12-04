// Browser-only numerical core. Rebuilt from the published three-bus topology and repository parameter conventions. No network calls.
export function createCore(){
 const w0=100*Math.PI,Cf=.044/w0,Lf=.012/w0,kip=20,kii=52.35987755982989,kvi=.1,rf=.0001,kvp=[.2,.15,.25];
 const theta=[0,.191869898008926,.0968455557534247],g=[.0371,.0371,.0758].map(x=>x*.5),b=[.0011,.0011,.0022].map(x=>x*.5);
 const edges=[[0,1,.36,1.2],[0,2,.18,.6]];
 const zero=(n,m)=>Array.from({length:n},()=>Array(m).fill(0));
 const eye=n=>zero(n,n).map((r,i)=>r.map((_,j)=>+(i===j)));
 const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sub=(a,b)=>[a[0]-b[0],a[1]-b[1]],mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],sc=(a,k)=>[a[0]*k,a[1]*k],conj=a=>[a[0],-a[1]],abs=a=>Math.hypot(...a),div=(a,b)=>sc(mul(a,conj(b)),1/(b[0]*b[0]+b[1]*b[1])),rot=t=>[Math.cos(t),Math.sin(t)];
 const v0=theta.map(rot),i0=v0.map((v,j)=>mul(v,[g[j],-b[j]]));
 const currents=edges.map(([a,b,R,X])=>{const i=div(sub(v0[a],v0[b]),[R,X]);i0[a]=add(i0[a],i);i0[b]=sub(i0[b],i);return i;});
 const shunts=v0.map((v,j)=>mul(v,[0,-b[j]]));
 const s0=v0.map((v,j)=>sc(mul(v,conj(i0[j])),1.5));
 const eq=v0.flatMap((v,j)=>{const io=mul(i0[j],rot(-theta[j])),il=add(io,[0,w0*Cf]);return [1,0,0,0,...il,...sc(il,rf/kii),theta[j],0]}).concat(currents.flat(),shunts.flat());
 function net(v,state){
  const i=v.map((z,j)=>sc(z,g[j])),dx=[];
  edges.forEach(([a,b,R,X],k)=>{const z=state.slice(2*k,2*k+2);i[a]=add(i[a],z);i[b]=sub(i[b],z);dx.push(...sc(sub(sub(v[a],v[b]),mul([R,X],z)),w0/X))});
  for(let j=0;j<3;j++){const z=state.slice(4+2*j,6+2*j);i[j]=add(i[j],z);dx.push(...sc(sub(v[j],mul([0,1/b[j]],z)),w0*b[j]))}
  return {i,dx};
 }
 function emtRhs(x,p){
  const v=theta.map((_,j)=>mul(x.slice(10*j,10*j+2),rot(x[10*j+8]))),n=net(v,x.slice(30)),d=[];
  for(let j=0;j<3;j++){
   const a=10*j,vo=x.slice(a,a+2),zv=x.slice(a+2,a+4),il=x.slice(a+4,a+6),zi=x.slice(a+6,a+8),t=x[a+8],f=x[a+9],io=mul(n.i[j],rot(-t)),s=sc(mul(vo,conj(io)),1.5);
   const ev=sub([1-p.dv*(s[1]-s0[j][1]),0],vo),ir=add(add(add(sc(ev,kvp[j]),sc(zv,kvi)),io),mul([0,w0*Cf],vo)),ei=sub(ir,il);
   const vi=add(add(add(sc(ei,kip),sc(zi,kii)),vo),mul([0,w0*Lf],il));
   const dil=sc(sub(sub(sub(vi,vo),sc(il,rf)),mul([0,w0*(1+f)*Lf],il)),1/Lf),dvo=sc(sub(sub(il,io),mul([0,w0*(1+f)*Cf],vo)),1/Cf);
   d.push(...dvo,...ev,...dil,...ei,w0*f,(s0[j][0]-s[0]-p.D[j]*f)/p.M[j]);
  }
  return d.concat(n.dx);
 }
 function jac(f,x){const a=zero(x.length,x.length);for(let j=0;j<x.length;j++){const h=1e-7,u=x.slice(),v=x.slice();u[j]+=h;v[j]-=h;const y=f(u),z=f(v);for(let i=0;i<x.length;i++)a[i][j]=(y[i]-z[i])/(2*h)}return a;}
 function netLin(u,x){
  const v=theta.map((_,j)=>mul(v0[j],[u[2*j+1],u[2*j]])),n=net(v,x);
  return {dx:n.dx,y:v.flatMap((z,j)=>sc(add(mul(z,conj(i0[j])),mul(v0[j],conj(n.i[j]))),1.5))};
 }
 const za=Array(10).fill(0),zu=Array(6).fill(0);
 const basis=(n,j)=>Array.from({length:n},(_,i)=>+(i===j));
 const transpose=a=>a[0].map((_,j)=>a.map(r=>r[j]));
 const na=transpose(za.map((_,j)=>netLin(zu,basis(10,j)).dx)),nb=transpose(zu.map((_,j)=>netLin(basis(6,j),za).dx)),nc=transpose(za.map((_,j)=>netLin(zu,basis(10,j)).y)),nd=transpose(zu.map((_,j)=>netLin(basis(6,j),za).y));
 function solve(A,B){const n=A.length,m=B[0].length,z=A.map((r,i)=>r.map(x=>x.slice()).concat(B[i].map(x=>x.slice())));for(let k=0;k<n;k++){let pivot=k;for(let i=k+1;i<n;i++)if(abs(z[i][k])>abs(z[pivot][k]))pivot=i;if(abs(z[pivot][k])<1e-14)throw Error("Singular matrix");[z[k],z[pivot]]=[z[pivot],z[k]];const a=z[k][k];for(let j=k;j<n+m;j++)z[k][j]=div(z[k][j],a);for(let i=0;i<n;i++)if(i!==k){const f=z[i][k];for(let j=k;j<n+m;j++)z[i][j]=sub(z[i][j],mul(f,z[k][j]));}}return z.map(r=>r.slice(n));}
 const cmat=a=>a.map(r=>r.map(x=>[x,0]));
 function mm(a,b){return a.map(r=>b[0].map((_,j)=>r.reduce((s,x,k)=>s+x*b[k][j],0)))}
 function cm(a,b){return a.map(r=>b[0].map((_,j)=>r.reduce((s,x,k)=>add(s,mul(x,b[k][j])),[0,0])))}
 function nominalRhs(x,p){
  const u=theta.flatMap((_,j)=>[x[j],0]),z=x.slice(6),raw=netLin(u,z).y;
  const mat=theta.map((_,i)=>theta.map((_,j)=>[(i===j?1:0)+p.dv*nd[2*i+1][2*j+1],0]));
  const vv=solve(mat,theta.map((_,j)=>[[-p.dv*raw[2*j+1],0]]));
  theta.forEach((_,j)=>u[2*j+1]=vv[j][0][0]);const n=netLin(u,z);
  return theta.map((_,j)=>w0*x[3+j]).concat(theta.map((_,j)=>(-p.D[j]*x[3+j]-n.y[2*j])/p.M[j]),n.dx);
 }
 function nominalMatrix(p){return transpose(Array.from({length:16},(_,j)=>nominalRhs(basis(16,j),p)))}
 function response(om,p){
  const a=na.map((r,i)=>r.map((v,j)=>[-v,i===j?om:0])),N=cm(cmat(nc),solve(a,cmat(nb))).map((r,i)=>r.map((v,j)=>add(v,[nd[i][j],0])));
  // H^-1 + N; T=-(H^-1+N)^-1 N. H is diagonal VSG.
  const K=N.map((r,i)=>r.map((v,j)=>i!==j?v:add(v,i%2?[1/p.dv,0]:[-p.M[i/2]*om*om/w0,p.D[i/2]*om/w0])));
  return solve(K,N).map(r=>r.map(v=>sc(v,-1)));
 }
 function polyval(a,s){return a.reduce((v,x)=>add(mul(v,s),[x,0]),[0,0]);}
 function loop(om,p,bundle){
  const T=response(om,p),s=[0,om];
  if(p.weight==="diagonal"){
   const weights=kvp.flatMap(k=>{const a=mul([Cf,0],mul(s,s)),v=div(a,add(add(a,sc(s,k)),[kvi,0]));return [v,v]});
   return T.map(r=>r.map((v,j)=>mul(v,sc(weights[j],p.alpha))));
  }
  const w=bundle.weights.map(v=>sc(div(polyval(v.num,s),polyval(v.den,s)),p.alpha));
  const idx=Array.from({length:12},(_,j)=>[2*Math.floor(j/4)+Math.floor((j%4)/2),2*Math.floor(j/4)+j%2]);
  return idx.map(([,col])=>idx.map(([row],j)=>mul(T[col][row],w[j])));
 }
 function bounds(A){
  // Complex scalar diagonal uncertainty. Every positive diagonal similarity
  // gives an upper bound via ||D A D^-1||_2. Diagonal witness gives lower.
  const n=A.length,lo=Math.max(...A.map((r,i)=>abs(r[i])));let S=A.map(r=>r.map(v=>v.slice())),upper=Infinity,unscaled=Infinity;
  const normUpper=M=>{
   // For G=M* M, ||M||_2 <= ||G^4||_inf^(1/8).
   const G=cm(transpose(M).map(r=>r.map(conj)),M),G2=cm(G,G),G4=cm(G2,G2);
   return Math.pow(Math.max(...G4.map(r=>r.reduce((s,v)=>s+abs(v),0))),1/8);
  };
  for(let it=0;it<7;it++){
   const v=normUpper(S);if(it===0)unscaled=v;upper=Math.min(upper,v);
   const d=S.map((r,i)=>{const row=r.reduce((s,v)=>s+abs(v)**2,0),col=S.reduce((s,r)=>s+abs(r[i])**2,0);return Math.min(4,Math.max(.25,Math.pow((col+1e-30)/(row+1e-30),.25)))});
   S=S.map((r,i)=>r.map((v,j)=>sc(v,d[i]/d[j])));
  }
  return {lower:lo,upper:Math.max(lo,upper)*(1+1e-12),unscaled:unscaled*(1+1e-12)};
 }
 function scan(p,bundle){
  const freq=[...new Set([...Array.from({length:161},(_,i)=>Math.pow(10,3.5*i/160)),...Array.from({length:201},(_,i)=>20+i*.2),...Array.from({length:101},(_,i)=>280+i*.7)])].sort((a,b)=>a-b);
  return freq.map(om=>({om,...bounds(loop(om,p,bundle))}));
 }
 function expm(A,dt){
  const n=A.length,inf=Math.max(...A.map(r=>r.reduce((s,v)=>s+Math.abs(v),0)))*dt,k=Math.max(0,Math.ceil(Math.log2(Math.max(inf,.5)/.5))),scale=dt/2**k,B=A.map(r=>r.map(v=>v*scale));let S=eye(n),P=eye(n);
  for(let j=1;j<=16;j++){P=mm(P,B).map(r=>r.map(v=>v/j));S=S.map((r,i)=>r.map((v,l)=>v+P[i][l]));}
  for(let j=0;j<k;j++)S=mm(S,S);return S;
 }
 function simulate(p,seconds=8){
  const J=jac(x=>emtRhs(x,p),eq),A=nominalMatrix(p),dt=.01,F=expm(J,dt),R=expm(A,dt);
  const fidx=[9,19,29],ridx=[3,4,5];let x=Array(40).fill(0),y=Array(16).fill(0);x[9]=.001;y[3]=.001;
  const mv=(A,x)=>A.map(r=>r.reduce((s,v,j)=>s+v*x[j],0));
  const out=[];for(let j=0;j<=Math.round(seconds/dt);j++){out.push({t:j*dt,emt:fidx.map(i=>x[i]*50),iilt:ridx.map(i=>y[i]*50)});x=mv(F,x);y=mv(R,y);if(!x.every(Number.isFinite)||!y.every(Number.isFinite))throw Error("Numerical overflow in linear response");}
  return out;
 }
 const defaults=()=>({D:[3.5,3.5,3.5],M:[1.5,1.5,1.5],dv:.001,alpha:1,weight:"frozen"});
 return {defaults,scan,simulate,response,loop,bounds,nominalMatrix,emtMatrix:p=>jac(x=>emtRhs(x,p),eq),eqResidual:p=>Math.max(...emtRhs(eq,p).map(Math.abs)),operatingPoint:{theta,p:s0.map(s=>s[0]),q:s0.map(s=>s[1])},parameters:{w0,Cf,Lf,kip,kii,kvi,rf,kvp}};
}
