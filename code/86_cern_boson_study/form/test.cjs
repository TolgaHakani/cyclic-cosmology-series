// Synthetic sessions only. Minimal DOM, deterministic test draws and in-memory download.
const vm=require('node:vm'),fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict');
const pool=['H86_Deney_Formu_TR.html','H86_Experiment_EN.html'];
const blobs=new Map();
for(const form of pool)for(const policy of ['transfer','sign','wrongControls'])for(let sign=0;sign<=1;sign++)for(let info=0;info<=1;info++){
 const src=fs.readFileSync(path.join(__dirname,form),'utf8').split('<script>')[1].split('</script>')[0];
 const el={},seq=[sign,info];let z=42,csvOut='';
 const ctx=vm.createContext({document:{
  getElementById(id){return el[id]??={focus(){},id}},
  createElement(){return {click(){},remove(){}}},body:{appendChild(){}}
 },crypto:{getRandomValues(x){z=(Math.imul(1664525,z)+1013904223)>>>0;x[0]=seq.length?seq.shift():z;return x}},
 window:{scrollTo(){}},setTimeout:f=>f(),Blob:class {constructor(p){csvOut=p.join('')}},
 URL:{createObjectURL(){return 'mock'},revokeObjectURL(){}}});
 vm.runInContext(src,ctx);
 const click=id=>el[id].onclick({detail:1});
 click('next');
 for(let i=0;i<37;i++){
    if(i===26){click('next');continue}
    const [m,f]=vm.runInContext('deck[rows.length]',ctx);
    const feedback=info && i>26 && m===2;
    let choose=4*m-f+(feedback?(sign?3:-3):0)>0;
    if(policy==='sign'&&feedback)choose=!!sign;
    if(policy==='wrongControls'&&m!==2&&i>26)choose=!choose;
    click(choose?'T':'G');
    if(i<16)click('next');
 }
 const rows=vm.runInContext('rows',ctx);
 assert.equal(rows.length,37);
 assert.equal(vm.runInContext('count("before","core")',ctx),2);
 assert.equal(vm.runInContext('count("after","core")',ctx),info?4:2);
 assert.equal(vm.runInContext('count("after","control")',ctx),policy==='wrongControls'?0:4);
 assert.equal(vm.runInContext('count("after","guard")',ctx),(policy==='sign'&&info)?1:2);
 assert.equal(vm.runInContext('balanced("before")',ctx),.75);
 assert.equal(vm.runInContext('balanced("after")',ctx),info&&policy!=='sign'?1:.75);
 assert.equal(rows[26][7],info);
 click('csv');
 assert.equal(csvOut.trim().split('\n').length,38);
 const key=policy+sign+info;
 if(blobs.has(key)) assert.equal(csvOut,blobs.get(key));
 else blobs.set(key,csvOut);
 if(process.argv[2] && policy==='transfer'){
   fs.mkdirSync(process.argv[2],{recursive:true});
   fs.writeFileSync(path.join(process.argv[2],'fixture_'+sign+info+'.csv'),csvOut);
 }
}
console.log('Verified 24 simulated sessions, two languages, three policies, four treatment cells.');
