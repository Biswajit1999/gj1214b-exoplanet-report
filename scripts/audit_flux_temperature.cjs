// GJ 1214 b: directly fit the 14 published MIRI flux-ratio bins, rather than averaging inverted temperatures.
// Run node scripts/audit_flux_temperature.cjs
// Data Kempton et al. Nature (2023), doi:10.1038/s41586-023-06159-5; doi:10.5281/zenodo.7703086.
// Literature checked 2026-12-22: published joint spectra 553 +/-9 and 437 +/-19 K.
// This is not that retrieval: both star and planet approximate blackbodies; stellar T fixed 3101 K;
// radius ratio fixed per bin, no instrument response, no joint day/night covariance.
// Asymmetric error approximation uses the error toward the predicted flux. Equicorrelation cases
// use symmetric averaged errors. Signed measurements retained. Grid profile intervals conditional.
// Coding assistance; executed on retained public data, synthetic checks separate.
function analyze(text){
const rows=text.trim().split(/\r?\n/).filter(x=>!x.trim().startsWith("#")).map(x=>x.trim().split(/\s+/).map(Number));if(rows.length!==14||rows.some(r=>r.length!==18||r.some(x=>!Number.isFinite(x))))throw Error("unexpected source schema");
const C=14387.76877,star=3101;
function model(r,t,integrated){const [lo,hi]=r,k=r[11];function spec(w,T){return 1/(w**5*Math.expm1(C/(w*T)))}if(!integrated){const w=(lo+hi)/2;return k*k*spec(w,t)/spec(w,star)}let p=0,s=0;for(let i=0;i<=20;i++){const w=lo+(hi-lo)*i/20,m=i===0||i===20?1:i%2?4:2;p+=m*spec(w,t);s+=m*spec(w,star)}return k*k*p/s}
function fit(data,side,integrated,rho=0,asym=true){const j=side==="day"?8:14;const grid=[];for(let t=100;t<=1000;t++){let sq=0,sum=0;for(const r of data){const pred=model(r,t,integrated),res=r[j]-pred,sigma=asym?(pred<r[j]?r[j+1]:r[j+2]):(r[j+1]+r[j+2])/2;if(!(sigma>0))throw Error("nonpositive uncertainty");const z=res/sigma;sq+=z*z;sum+=z}grid.push({t,chi:(sq-rho*sum*sum/(1+(data.length-1)*rho))/(1-rho)})}const b=grid.reduce((x,y)=>x.chi<y.chi?x:y),region=grid.filter(x=>x.chi<=b.chi+1);return {T:b.t,chi2:b.chi,dof:data.length-1,interval:[region[0].t,region.at(-1).t]}}
const results={};for(const side of ["day","night"]){const baseline=fit(rows,side,false);const variants=[{label:"center asymmetric",...baseline},{label:"bin integrated asymmetric",...fit(rows,side,true)},...([0,.25,.5].map(rho=>({label:"symmetric equicorrelation",rho,...fit(rows,side,true,rho,false)})))];const loo=rows.map((_,i)=>fit(rows.filter((_,j)=>j!==i),side,false).T);const synthetic=rows.map(r=>{const a=[...r];a[side==="day"?8:14]=model(r,500,false);return a});if(fit(synthetic,side,false).T!==500)throw Error("synthetic temperature recovery");results[side]={baseline,variants,loo,looRange:[Math.min(...loo),Math.max(...loo)]}}
return {n:rows.length,negativeNightLower:rows.filter(r=>r[14]-r[15]<=0).length,checks:["18-column finite schema","positive uncertainties","day synthetic 500 K recovery","night synthetic 500 K recovery"],results}}
if(require.main===module)console.log(JSON.stringify(analyze(require("node:fs").readFileSync(require("node:path").join(__dirname,"../data/miri_phasecurve_spectral_results.txt"),"utf8")),null,2));
module.exports={analyze};
