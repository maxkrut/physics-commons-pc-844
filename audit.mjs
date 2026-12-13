// Separate exact audit, using ordinary polynomial coefficients and BigInt.
// No Python imports or generated intermediates apart from the two input JSON files.
import {readFileSync} from "node:fs";
import assert from "node:assert/strict";
function read(name) {
  const text=readFileSync(new URL(name,import.meta.url),"utf8");
  // Only integral JSON tokens occur in these fixed certificates.
  return JSON.parse(text.replace(/-?\d+/g, x=>'"'+x+'"'),(_,v)=>
      typeof v==="string" && /^-?\d+$/.test(v) ? BigInt(v) : v);
}
const {p,r:R,scale:S,n:N,L,degree}=read("profile.json");
const {rows,scale:D}=read("inverse.json");
assert(N===24n && L===8n && degree===8n && S===2n**52n && R>S*2n && R<S*3n);
const m=192,n=24,count=2*m+2;
const abs=x=>x<0n?-x:x;
const max=(x,y)=>x>y?x:y;
const zeros=d=>Array(d).fill(0n);
const fac=[1n]; for(let j=1;j<=26;j++)fac.push(fac[j-1]*BigInt(j));
const bin=(d,j)=>fac[d]/fac[j]/fac[d-j];
const P=fac[26];
const wt=i=>256n>>BigInt(Math.floor((i%(m+1))/24));
function multiply(a,b){
  const c=zeros(a.length+b.length-1);
  a.forEach((v,i)=>b.forEach((w,j)=>{c[i+j]+=v*w;}));
  return c;
}
function power(b){
  // expansion by forward differences at the left endpoint
  let out=[],a=b.slice();
  while(a.length){
    out.push(bin(8,out.length)*a[0]);
    a=a.slice(1).map((x,i)=>x-a[i]);
  }
  return out;
}
function flip(a) {
  const b=zeros(a.length);
  for(let i=0;i<a.length;i++)for(let j=0;j<=i;j++)
    b[j]+=(j%2?-1n:1n)*bin(i,j)*a[i];
  return b;
}
const mom=(a,k)=>a.reduce((s,v,i)=>s+v*(P/BigInt(i+k+1)),0n);
const coeff=[],cube=[],sq=[],moments=[];
for(let side=0;side<2;side++){
  assert.equal(p[side].length,m);
  for(let i=0;i<m;i++){
    const b=p[side][i],j=side*m+i;
    assert.equal(b.length,9);
    assert(b.every(v=>v>=0n && v<=S && v*v*256n<=2n*S*S*wt(i)));
    if(i>0)assert.equal(p[side][i-1][8],b[0]);
    if(i>=m-n)assert(b.every(v=>v===0n));
    const a=power(b),d=multiply(a,a),f=multiply(a,d);
    coeff.push(a);sq.push(d);cube.push(f);
    const u=mom(a,0),v=mom(a,1),w=mom(a,2);
    moments.push([3n*(u-2n*v+w),3n*(v-w),3n*w,mom(f,0)-mom(f,1),mom(f,1)]);
  }
}
assert(p[0][0][0]*2n>S);
const du=N*N*S**4n*P;
let err=abs(sq[0][0]-sq[m][0])*(du/(S*S))*P;
function forcing(shift,sign,i){
  // y = shift/n - sign*(i+t)/n, determine signed half and outward orientation
  const mid=2*shift-sign*(2*i+1);
  const a=Math.floor(Math.abs(mid)/2);
  if(a>=m)return zeros(25);
  const f=cube[a+(mid<0?m:0)];
  return mid*sign>0 ? flip(f) : f;
}
for(const side of [0,1]){
  let u=0n,v=0n;
  for(let i=m-1;i>=0;i--){
    const j=side*m+i,sign=1-2*side;
    const a=forcing(n,sign,i),b=forcing(-n,sign,i);
    const g=a.map((z,k)=>S*z+R*b[k]-(S+R)*cube[j][k]);
    u=u-v+mom(g,1);v-=mom(g,0);
    // Here v is the slope in local cell units at the new left endpoint.
    const delta=[u,v,...g.map((z,k)=>z*(P/(BigInt(k+1)*BigInt(k+2))))];
    sq[j].forEach((z,k)=>{delta[k]-=z*(du/(S*S));});
    for(let k=0;k<=26;k++){
      let beta=0n;
      for(let l=0;l<=k;l++) beta+=delta[l]*bin(k,l)*(P/bin(26,l));
      err=max(err,abs(beta)*(256n/(k===26?wt(i+1):wt(i))));
    }
  }
}
function check(label,a,b,limit){
  console.log(label,Number(a)/Number(b));
  assert(a*limit[1]<b*limit[0]);
}
check('residual',err,du*P,[25n,10n**15n]);

// Multiply each supplied row by the hinge kernel directly at all breakpoints.
const dK=2n*N*N*S*S*P, dV=N*N*S**3n*P;
let worst=0n,forcingBound=0n;
assert(rows.length===count+1 && D>0n);
for(let i=0;i<=count;i++){
  const row=rows[i],jump=row[count];
  assert(row.length===count+1);
  const wout=i===count?1024n:wt(i);
  const table=[];
  for(let u=-m-n;u<=m+n;u++){
    let value=0n;
    for(let j=0;j<Math.abs(u)&&j<=m;j++)
      value+=BigInt(Math.abs(u)-j)*row[j+(u<0?m+1:0)];
    table.push(value);
  }
  const at=v=>table[v+m+n];
  let e=row.slice(0,count).map((x,j)=>((i===j?D:0n)-x)*dK);
  e[0]-=jump*dK;e[m+1]+=jump*dK;
  let last=i===count?D*dV:0n;
  let bound=768n*abs(jump)*dK;
  for(let j=0;j<2*m;j++){
    const l=j<m?j:j+1,sign=j<m?1:-1,t=(j%m)*sign;
    const h=y=>S*at(n-y)+R*at(-n-y)-(S+R)*at(y);
    const V=y=>at(-n-y)-at(y);
    const x=h(t),y=h(t+sign);
    const [a,b,c,q,r]=moments[j];
    e[l]+=x*a+y*b;e[l+1]+=x*b+y*c;
    last+=q*V(t)+r*V(t+sign);
    bound+=(abs(x)*(a+b)+abs(y)*(b+c))*wt(l);
  }
  let sum=e.reduce((s,x,j)=>s+abs(x)*wt(j),0n);
  worst=max(worst,(sum*dV+abs(last)*1024n*dK)*(1024n/wout));
  forcingBound=max(forcingBound,bound*(1024n/wout));
}
check('matrix defect',worst,D*dK*dV*1024n,[1n,10n**8n]);
check('preconditioned forcing bound',forcingBound,D*dK*1024n,[18n,1n]);
// Coarser constants than the Python path: C0 < 19.1, C < 24.
assert(10n*18n*10n**8n<181n*(10n**8n-1n));
assert(191n*8n*N*N<24n*(10n*8n*N*N-191n*42n));
assert(24n*5n*(18n*10n**6n+48n)*1000n<3n*10n**12n);
assert(24n*25n+3n<610n);
assert(34284578114942n*(R*10n**12n+4n*S)<S*10n**26n);
assert(34284578115037n*(R*10n**12n-4n*S)>S*10n**26n);
console.log("PASS. Integer audit of the finite certificate.");
