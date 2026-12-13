import zipfile,csv,json,collections,hashlib, pathlib
base=pathlib.Path(__file__).resolve().parent; out=base
z=zipfile.ZipFile(base/'cpm_milestone06.zip'); p=zipfile.ZipFile(base/'CPM_Milestone05_Results.zip')
def rows(z,name): return list(csv.DictReader(z.read(name).decode().splitlines()))
def key(r): return (str(r.get('chrom',r.get('chromosome'))),int(r.get('pos',r.get('position'))),r['ref'],r['alt'])
raw={}
for n in z.namelist():
 if n.startswith('raw_ensembl/'):
  obj=json.loads(z.read(n)); assert not set(obj)&set(raw); raw.update(obj)
refs=rows(z,'reference_vcf.csv'); pops=rows(z,'population_audit.csv'); recs=rows(z,'reference_recovery.csv'); pairs=rows(z,'candidate_pairs.csv'); meta=json.loads(z.read('provenance.json')); summary=json.loads(z.read('summary.json'))
# Independent cross-check using raw mappings and reference rows.
keys={}
for rs,d in raw.items():
 assert d['name']==rs
 ks=set()
 for m in d['mappings']:
  a=m.get('allele_string','').split('/')
  if m.get('assembly_name')=='GRCh38' and m.get('strand')==1 and m.get('coord_system')=='chromosome' and m.get('seq_region_name') in [str(x) for x in range(1,23)] and m.get('start')==m.get('end') and isinstance(m.get('start'),int) and all(x in ['A','C','G','T'] for x in a):
   ks.update((m['seq_region_name'],m['start'],a[0],x) for x in a[1:] if x!=a[0])
 keys[rs]=ks
assert set(raw)==set(z.read('sampled_rsids.txt').decode().split())
refset={(r['rsid'],key(r),r['variation_id']) for r in refs}
assert len(refset)==1102
recovered={(rs,k,v) for rs,k,v in refset if k in keys[rs]}
assert recovered=={(r['rsid'],key(r),r['variation_id']) for r in recs if r['exact_recovered']=='True'}
expected={(rs,k,g,v) for rs,g,v in refset for k in keys[rs]}
actual={(r['rsid'],key(r),(r['vcf_chrom'],int(r['vcf_pos']),r['vcf_ref'],r['vcf_alt']),r['variation_id']) for r in pairs}
assert expected==actual and len(expected)==1554
assert all((key(r)==(r['vcf_chrom'],int(r['vcf_pos']),r['vcf_ref'],r['vcf_alt']))==(r['exact_match']=='True') for r in pairs)
assert len(pops)==10784 and len({(r['rsid'],key(r),r['population']) for r in pops})==len(pops)
assert len(recovered)==1027
D={rs:{'scope':'benchmark','alleles':[],'references':[],'conditions':[]} for rs in raw}
for r in refs:
 D[r['rsid']]['references'].append({'key':key(r),'id':r['variation_id'],'classification':r['classification'].replace('_',' '),'review':r['review_status'].replace('_',' '),'matched':key(r) in keys[r['rsid']]})
by=collections.defaultdict(list)
for r in pops: by[r['rsid'],key(r)].append([r['population'],r['allele_count'],r['denominator'],r['frequency'],r['status']])
for rs,ks in keys.items():
 for k in sorted(ks): D[rs]['alleles'].append({'key':k,'pop':by[rs,k]})
for r in rows(p,'discovered_condition_evidence.csv'):
 rs=r['rsid']; k=key(r); d=D.setdefault(rs,{'scope':'pilot','alleles':[],'references':[],'conditions':[]})
 if not any(tuple(a['key'])==k for a in d['alleles']): d['alleles'].append({'key':k,'pop':[]})
 d['conditions'].append({'key':k,'id':r['variation_id'],'rcv':r['rcv'],'condition':r['condition'],'classification':r['classification'],'review':r['review_status'],'conflict':r['conflict_reported']=='True'})
for r in rows(p,'corrected_population_frequencies.csv'):
 d=D[r['rsid']]; a=next(a for a in d['alleles'] if tuple(a['key'])==key(r)); a['pop'].append([r['population'],r['allele_count'],r['denominator'],r['frequency'],r['status']])
# Add pilot unmatched allele explicitly, no frequency fabricated.
D['rs334']['alleles'].append({'key':('11',5227002,'T','C'),'pop':[]})
payload=json.dumps(D,separators=(',',':'),ensure_ascii=True).replace('<','\\u003c')
(out/'data.json').write_text(json.dumps(D,separators=(',',':')))
report={'raw_identifiers':len(raw),'reference_associations':len(refset),'recovered':len(recovered),'candidate_pairs':len(expected),'nonconcordant':sum(k!=g for _,k,g,_ in expected),'population_rows':len(pops),'pilot_condition_rows':sum(len(d['conditions']) for d in D.values()),'population_status':dict(collections.Counter(r['status'] for r in pops)),'script_checksum_matches':hashlib.sha256((base/'cpm_milestone06.py').read_bytes()).hexdigest()==meta['script_sha256']}
(out/'audit.json').write_text(json.dumps(report,indent=2))
html='''<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>CPM | Genomic Evidence Explorer</title><style>
*{box-sizing:border-box}body{font:16px/1.55 system-ui,sans-serif;margin:0;background:#f5f7fa;color:#182535}main{max-width:1080px;margin:auto;padding:24px}header{background:#123244;color:#fff;padding:28px 24px}header div{max-width:1032px;margin:auto}h1{font-size:clamp(24px,4vw,36px);margin:0}h2{font-size:21px;margin-top:0}p{margin:8px 0 16px}.muted{color:#536575}.small{font-size:13px}section{background:#fff;border:1px solid #dce3eb;border-radius:12px;padding:20px;margin:16px 0}label{display:block;font-weight:600;margin:0 0 6px}input,select,button{font:inherit;max-width:100%;padding:10px 12px;border:1px solid #8293a3;border-radius:7px;background:#fff;color:#182535}button{background:#146b64;color:white;border-color:#146b64;cursor:pointer}button:focus-visible,input:focus-visible,select:focus-visible,a:focus-visible{outline:3px solid #d69225;outline-offset:2px}.controls{display:flex;gap:8px;flex-wrap:wrap;align-items:end}.controls input{width:220px}.tablewrap{overflow:auto}table{border-collapse:collapse;width:100%;font-size:14px}th,td{text-align:left;border-bottom:1px solid #e3e8ed;padding:10px;vertical-align:top}th{background:#edf2f6}.ok{color:#146b64;font-weight:600}.warn{color:#985219;font-weight:600}.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(140px,1fr));gap:12px}.metric{padding:12px;background:#edf2f6;border-radius:8px}.metric b{display:block;font-size:24px}a{color:#075e8d}.bar{background:#146b64;height:8px;min-width:0;border-radius:4px}.barbg{width:100px;background:#e5e9ef;border-radius:4px;height:8px}.notice{border-left:4px solid #b97b29;padding:10px 14px;background:#fff8ed}footer{color:#536575;font-size:13px}#status{min-height:24px}@media(max-width:500px){main{padding:12px}section{padding:14px}header{padding:18px}.controls input{width:170px}}
</style></head><body><header><div><p class="small" style="margin:0">CPM / TECHNICAL PORTFOLIO · OFFLINE PREVIEW</p><h1>Genomic Evidence Explorer</h1><p style="margin:6px 0 0">Allele-specific evidence and reference-panel data availability</p></div></header><main><div class="notice"><strong>Research and education only.</strong> Not for diagnosis, treatment or personal genetic interpretation. This is a frozen evidence snapshot, not a live lookup service.</div><section><h2>Benchmark snapshot</h2><div class="cards"><div class="metric"><b>1,000</b> sampled rsIDs</div><div class="metric"><b>93.19%</b> reference recovery</div><div class="metric"><b>527 / 1,554</b> nonconcordant baseline pairs</div><div class="metric"><b>10,784</b> population comparisons</div></div><p class="small muted">ClinVar GRCh38 VCF: 8 Dec 2026; Ensembl release 116, retrieved 13 Dec 2026. Exact matching is coordinate/allele concordance, not clinical accuracy. The rsID-only comparator deliberately assigns each reference record to every alternative allele.</p></section><section><h2>Explore a variant</h2><form id="form" class="controls"><div><label for="query">Variant identifier</label><input id="query" list="ids" value="rs334" autocomplete="off" pattern="rs[0-9]+" required><datalist id="ids"></datalist></div><button type="submit">Search snapshot</button><button type="button" id="example">Benchmark example</button></form><p id="status" role="status" class="muted"></p><div id="detail"></div></section><footer><p>Sources: <a href="https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar_20261208.vcf.gz">ClinVar dated VCF</a> · <a href="https://rest.ensembl.org/">Ensembl REST</a> · <a href="https://www.ncbi.nlm.nih.gov/clinvar/">ClinVar</a>. Source links require internet. The application itself makes no network requests and accepts only snapshot rsIDs, not patient data.</p><p>Population panels are reference samples, not national estimates. No returned record does not mean zero frequency. A VCF classification is not necessarily condition-specific.</p></footer></main><script id="snapshot" type="application/json">__PAYLOAD__</script><script>
'use strict';const D=JSON.parse(document.getElementById('snapshot').textContent);const $=id=>document.getElementById(id);let current=null;let selected=0;const names={explicit:'Explicit frequency',explicit_partial_panel:'Explicit / partial panel',zero_complete_panel:'Observed zero / complete panel',population_not_returned:'Population not returned',invalid_panel:'Invalid panel',absent_alt_partial_panel:'Unresolved / partial panel',ambiguous_or_unsupported_mapping:'Unsupported mapping'};const esc=x=>String(x??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));const fmt=k=>`chr${k[0]}:${k[1]} ${k[2]} → ${k[3]}`;const eq=(a,b)=>a.join('|')===b.join('|');const table=(headers,rows)=>`<div class="tablewrap"><table><thead><tr>${headers.map(h=>`<th scope="col">${esc(h)}</th>`).join('')}</tr></thead><tbody>${rows.map(r=>`<tr>${r.map(c=>`<td>${c}</td>`).join('')}</tr>`).join('')}</tbody></table></div>`;const link=(id,label)=>/^\d+$/.test(String(id))?`<a href="https://www.ncbi.nlm.nih.gov/clinvar/variation/${id}/" target="_blank" rel="noopener">${esc(label||id)}</a>`:esc(id);Object.keys(D).sort().forEach(k=>{let o=document.createElement('option');o.value=k;$('ids').append(o)});
function render(){const d=D[current];if(!d){$('detail').innerHTML='';$('status').textContent='Not in this frozen snapshot. This does not establish absence from any database.';return}const a=d.alleles[selected];$('status').textContent=`${current} · ${d.scope==='pilot'?'Pilot condition-level records':'Benchmark VCF records'} · GRCh38`;const ref=d.references;const cs=d.conditions.filter(c=>eq(c.key,a.key));const ar=ref.filter(r=>eq(r.key,a.key));let h=`<label for="allele">Genomic allele</label><select id="allele">${d.alleles.map((x,i)=>`<option value="${i}" ${i===selected?'selected':''}>${esc(fmt(x.key))}</option>`).join('')}</select><h3>Evidence for selected allele</h3>`;if(d.scope==='benchmark'){h+=ar.length?table(['ClinVar ID','VCF classification','Review status'],ar.map(r=>[link(r.id),esc(r.classification),esc(r.review)])):'<p>No exact ClinVar VCF match for this allele in the sampled records. This is not a benign classification.</p>';h+='<h3>All reference associations at this rsID</h3>'+table(['Reference allele','ClinVar ID','Concordance'],ref.map(r=>[esc(fmt(r.key)),link(r.id),r.matched?'<span class="ok">Recovered</span>':'<span class="warn">Not recovered</span>']));h+='<p class="small muted">Condition-specific XML was not fetched for benchmark variants.</p>'}else{h+=cs.length?table(['RCV / variation','Condition','Classification','Review status'],cs.map(c=>[esc(c.rcv)+' / '+link(c.id),esc(c.condition),esc(c.classification)+(c.conflict?' <span class="warn">Reported conflict</span>':''),esc(c.review)])):'<p>No exact ClinVar match in the pilot search. Not evidence of absence.</p>'}h+='<h3>1000 Genomes reference-panel frequencies</h3>';h+=a.pop.length?table(['Panel','Allele count / denominator','Frequency','Data status'],a.pop.map(p=>[esc(p[0]),p[1]===''||p[2]===''?'—':esc(p[1]+' / '+p[2]),p[3]===''?'—':(Number(p[3])*100).toFixed(3)+'%'+`<div class="barbg" aria-hidden="true"><div class="bar" style="width:${Math.max(0,Math.min(100,Number(p[3])*100))}%"></div></div>`,esc(names[p[4]]||p[4])])):'<p>Population frequencies were not evaluated for this pilot allele.</p>';$('detail').innerHTML=h;$('allele').addEventListener('change',e=>{selected=Number(e.target.value);render();$('allele').focus()})}
function search(rs){current=rs.trim().toLowerCase();selected=0;render()}
$('form').addEventListener('submit',e=>{e.preventDefault();search($('query').value)});$('example').addEventListener('click',()=>{$('query').value='rs10033581';search($('query').value)});search('rs334');
</script></body></html>'''.replace('__PAYLOAD__',payload)
(out/'index.html').write_text(html)

print(json.dumps(report,indent=2))
