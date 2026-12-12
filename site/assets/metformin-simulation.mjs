// Fully synthetic teaching simulation. No patient data, no PK units, no clinical estimate.
// Seeded development (32) and independent (96) synthetic subjects. One clinical proxy;
// 96 candidate predose features; optional postdose outcome proxy. Residual ridge (penalty 1).
// Global feature selection deliberately leaks held-out outcomes. Bootstrap intervals descriptive.
export function simulate({baseline='clinical',fold='local',timing='predose',signal='null',target='auc',preprocess='scaled',independent=true}={}){
 let seed=381729;
 const u=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed+0.5)/4294967296};
 const norm=()=>Math.sqrt(-2*Math.log(u()))*Math.cos(2*Math.PI*u());
 const make=n=>Array.from({length:n},()=>{const x=norm(),z=Array.from({length:96},norm),y=(target==='clr'?-.65:target==='glucose'?.4:.85)*x+(signal==='present'?1.8*z[0]:0)+norm();return {x,y,z:[...z.map((v,j)=>v*10**((j%5)-2)),y+.08*norm()]}});
 const dev=make(32),test=make(96),mean=a=>a.reduce((s,v)=>s+v,0)/a.length;
 const simple=(rows,feature,ys)=>{const a=rows.map(feature),mx=mean(a),my=mean(ys),slope=a.reduce((s,v,i)=>s+(v-mx)*(ys[i]-my),0)/(a.reduce((s,v)=>s+(v-mx)**2,0)+1);return r=>my+slope*(feature(r)-mx)};
 const base=rows=>baseline==='clinical'?simple(rows,r=>r.x,rows.map(r=>r.y)):(()=>{const m=mean(rows.map(r=>r.y));return ()=>m})();
 const transform=(rows,j)=>{const a=rows.map(r=>r.z[j]),m=mean(a),sd=Math.sqrt(mean(a.map(v=>(v-m)**2)))||1;return preprocess==='scaled'?r=>(r.z[j]-m)/sd:r=>r.z[j]};
 const select=rows=>{const b=base(rows),res=rows.map(r=>r.y-b(r));let best=-1,score=-1;for(let j=0;j<(timing==='postdose'?97:96);j++){const feature=transform(rows,j),a=rows.map(feature),m=mean(a),c=Math.abs(a.reduce((s,x,i)=>s+(x-m)*res[i],0));if(c>score){best=j;score=c}}return best};
 const fit=(rows,j)=>{const b=base(rows),adjust=simple(rows,transform(rows,j),rows.map(r=>r.y-b(r)));return r=>[b(r),b(r)+adjust(r)]};
 const all=select(dev);
 const cv=dev.map((r,i)=>{const train=dev.filter((_,k)=>k!==i),j=fold==='all'?all:select(train);return {y:r.y,p:fit(train,j)(r),j}});
 const full=fit(dev,all),external=!independent||all===96?null:test.map(r=>({y:r.y,p:full(r)}));
 const summarize=rows=>{const e=rows.map(r=>r.p.map(p=>Math.abs(p-r.y))),diff=e.map(a=>a[1]-a[0]),mae=[0,1].map(j=>mean(e.map(a=>a[j]))),rmse=[0,1].map(j=>Math.sqrt(mean(e.map(a=>a[j]**2))));const boot=Array.from({length:999},()=>mean(diff.map(()=>diff[Math.floor(u()*diff.length)]))).sort((a,b)=>a-b);return {mae,rmse,delta:mean(diff),interval:[boot[24],boot[974]],n:rows.length}};
 return {cv:summarize(cv),external:external?summarize(external):null,selected:all,selectionStability:cv.filter(r=>r.j===all).length,postdoseFolds:cv.filter(r=>r.j===96).length};
}
