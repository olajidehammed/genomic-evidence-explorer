"""CPM 006: reproducible GRCh38 SNV concordance and population coverage audit.
Research only. VCF concordance is not clinical accuracy. No patient data.
"""
import argparse, csv, gzip, hashlib, heapq, json, math, re, time, zipfile
from collections import defaultdict, Counter
from datetime import datetime, timezone
from pathlib import Path
import requests

URL='https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar_20261208.vcf.gz'
API='https://rest.ensembl.org/variation/human'
PANEL=dict(YRI=216,ESN=198,GWD=226,LWK=198,MSL=170,CEU=198,CHB=206,JPT=208)
PILOTS={'rs334','rs1801133','rs6025'}
BASES=set('ACGT'); CHROMS=set(map(str,range(1,23)))
SEED='CPM006-v1-20261213'

def stamp(): return datetime.now(timezone.utc).isoformat()
def digest(path, algorithm='sha256'):
    h=hashlib.new(algorithm)
    with open(path,'rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()
def write_csv(path,rows,fields):
    with open(path,'w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=fields); w.writeheader(); w.writerows(rows)
def request(s,method,url,**kw):
    for i in range(4):
        try:
            r=s.request(method,url,timeout=(30,180),**kw)
            r.raise_for_status(); return r
        except requests.RequestException as e:
            if i==3 or (e.response is not None and e.response.status_code not in (429,500,502,503,504)): raise
            retry=e.response.headers.get('Retry-After','') if e.response is not None else ''
            time.sleep(max(2**i,min(120,float(retry))) if retry.replace('.','',1).isdigit() else 2**i)
def acquire(s,path):
    # Never silently substitute a newer release.
    checksum=request(s,'GET',URL+'.md5').text
    m=re.search(r'\b[0-9a-fA-F]{32}\b',checksum)
    if not m: raise ValueError('No published MD5 checksum found')
    expected=m.group().lower()
    if not path.exists() or digest(path,'md5')!=expected:
        tmp=path.with_suffix('.part')
        with request(s,'GET',URL,stream=True) as r, open(tmp,'wb') as f:
            for b in r.iter_content(1024*1024): f.write(b)
        if digest(tmp,'md5')!=expected: raise ValueError('Downloaded VCF checksum mismatch')
        tmp.replace(path)
    return expected

def parse(line):
    a=line.rstrip('\n').split('\t',8)
    if len(a)<8: return None
    c,p,vid,ref,alt,_,_,info=a[:8]
    # Scope: biallelic autosomal SNVs, numeric ClinVar ID and exactly one rsID.
    if c not in CHROMS or not p.isdigit() or not vid.isdigit() or ref not in BASES or alt not in BASES or ref==alt: return None
    info=dict(x.split('=',1) for x in info.split(';') if '=' in x)
    rs=info.get('RS','')
    if not rs.isdigit(): return None
    return ('rs'+rs,(c,int(p),ref,alt),vid,info.get('CLNSIG',''),info.get('CLNREVSTAT',''))
def score(rs): return int.from_bytes(hashlib.sha256((SEED+'|'+rs).encode()).digest(),'big')
def select(path,n):
    # Bottom-k hash sample over distinct eligible rsIDs; O(n) memory.
    heap=[]; selected=set(); header=[]; eligible_rows=0
    with gzip.open(path,'rt') as f:
        for line in f:
            if line.startswith('#'): header.append(line.rstrip()); continue
            rec=parse(line)
            if rec is None: continue
            rs=rec[0]
            if rs in PILOTS: continue
            eligible_rows+=1
            if rs in selected: continue
            item=(-score(rs),rs)
            if len(heap)<n: heapq.heappush(heap,item); selected.add(rs)
            elif item>heap[0]:
                _,old=heapq.heapreplace(heap,item); selected.remove(old); selected.add(rs)
    if len(selected)!=n: raise ValueError(f'Only {len(selected)} eligible distinct rsIDs, requested {n}')
    if not any('GRCh38' in h for h in header if h.startswith('##reference')): raise ValueError('GRCh38 reference header not confirmed')
    # Second pass retains every eligible VCF row for each chosen rsID.
    records=set()
    with gzip.open(path,'rt') as f:
        for line in f:
            if line.startswith('#'): continue
            rec=parse(line)
            if rec and rec[0] in selected: records.add(rec)
    return sorted(selected,key=score),sorted(records),header,eligible_rows

def keys(data):
    out=set()
    for m in data.get('mappings',[]) or []:
        a=m.get('allele_string','').split('/')
        if (m.get('assembly_name')!='GRCh38' or m.get('strand')!=1 or m.get('coord_system')!='chromosome' or m.get('seq_region_name') not in CHROMS or type(m.get('start')) is not int or m.get('start')!=m.get('end') or not all(x in BASES for x in a)): continue
        for alt in a[1:]:
            if alt!=a[0]: out.add((m['seq_region_name'],m['start'],a[0],alt))
    return out

def frequency(data,key,code):
    kk=keys(data); expected=PANEL[code]
    if key not in kk or len({k[:3] for k in kk})!=1: return None,None,None,'ambiguous_or_unsupported_mapping'
    allowed={k[3] for k in kk}|{key[2]}
    rows=[r for r in (data.get('populations') or []) if r.get('population')=='1000GENOMES:phase_3:'+code]
    if not rows: return None,None,None,'population_not_returned'
    counts={}
    for r in rows:
        a,n,f=r.get('allele'),r.get('allele_count'),r.get('frequency')
        if a not in allowed or a in counts or type(n) is not int or n<0 or not isinstance(f,(int,float)) or not 0<=f<=1: return None,None,None,'invalid_panel'
        counts[a]=n
    total=sum(counts.values())
    if not 0<total<=expected or not all(math.isclose(r['frequency'],r['allele_count']/total,abs_tol=1e-6) for r in rows): return None,None,None,'invalid_panel'
    if key[3] in counts: return counts[key[3]],total,counts[key[3]]/total,'explicit' if total==expected else 'explicit_partial_panel'
    if total==expected: return 0,total,0.0,'zero_complete_panel'
    return None,total,None,'absent_alt_partial_panel'

def evaluate(records, responses, errors):
    by=defaultdict(set)
    for rs,key,vid,_,_ in records: by[rs].add((key,vid))
    ids=[]; pairs=[]; pop=[]; refs=[]
    for rs,gold in sorted(by.items()):
        data=responses.get(rs)
        status='request_error' if rs in errors else 'not_returned' if not isinstance(data,dict) or not data else 'identifier_mismatch' if data.get('name')!=rs else 'returned'
        kk=keys(data) if status=='returned' else set()
        if status=='returned' and not kk: status='no_supported_mapping'
        for key,vid in sorted(gold):
            refs.append(dict(rsid=rs,chrom=key[0],pos=key[1],ref=key[2],alt=key[3],variation_id=vid,exact_recovered=key in kk,status=status))
        # Same-rsID baseline assigns each VCF record to every returned Ensembl allele.
        # Exact method only attaches evidence when all key fields match.
        for key in sorted(kk):
            for gold_key,vid in sorted(gold):
                equal=key==gold_key
                pairs.append(dict(rsid=rs,chrom=key[0],pos=key[1],ref=key[2],alt=key[3],variation_id=vid,vcf_chrom=gold_key[0],vcf_pos=gold_key[1],vcf_ref=gold_key[2],vcf_alt=gold_key[3],exact_match=equal))
            for code,expected in PANEL.items():
                count,den,f,flag=frequency(data,key,code)
                pop.append(dict(rsid=rs,chrom=key[0],pos=key[1],ref=key[2],alt=key[3],population=code,expected_alleles=expected,allele_count=count,denominator=den,frequency=f,status=flag,clinvar_vcf_match=any(key==g[0] for g in gold)))
        ids.append(dict(rsid=rs,status=status,ensembl_alleles=len(kk),vcf_records=len(gold),exact_recovered=sum(k in kk for k,v in gold),error=errors.get(rs,'')))
    return ids,pairs,pop,refs

def summary(ids,pairs,pop,refs):
    exact=sum(p['exact_match'] for p in pairs); recovered=sum(r['exact_recovered'] for r in refs)
    def ratio(a,b): return a/b if b else None
    return dict(rsids=len(ids),retrieval_status=dict(Counter(x['status'] for x in ids)),vcf_reference_pairs=len(refs),vcf_reference_pairs_recovered=recovered,vcf_reference_recovery=ratio(recovered,len(refs)),rsid_only_candidate_pairs=len(pairs),exact_coordinate_allele_pairs=exact,rsid_only_nonconcordant_pairs=len(pairs)-exact,rsid_only_nonconcordant_fraction=ratio(len(pairs)-exact,len(pairs)),population_comparisons=len(pop),population_status=dict(Counter(x['status'] for x in pop)),population_by_panel={c:dict(Counter(x['status'] for x in pop if x['population']==c)) for c in PANEL})

def self_test():
    import tempfile
    k=('11',5227002,'T','A'); g=('11',5227002,'T','G')
    d={'name':'rs334','mappings':[dict(assembly_name='GRCh38',strand=1,coord_system='chromosome',seq_region_name='11',start=5227002,end=5227002,allele_string='T/A/C/G')], 'populations':[dict(population='1000GENOMES:phase_3:YRI',allele='T',allele_count=186,frequency=186/216),dict(population='1000GENOMES:phase_3:YRI',allele='A',allele_count=30,frequency=30/216)]}
    tests=[]
    def check(name,ok): tests.append(dict(check=name,status='PASS' if ok else 'FAIL'))
    check('three distinct alleles',len(keys(d))==3)
    check('explicit frequency',frequency(d,k,'YRI')==(30,216,30/216,'explicit'))
    check('complete-panel zero',frequency(d,g,'YRI')==(0,216,0.0,'zero_complete_panel'))
    check('missing population not zero',frequency(d,k,'ESN')[2] is None)
    partial=dict(d,populations=[dict(population='1000GENOMES:phase_3:YRI',allele='T',allele_count=100,frequency=1.)])
    check('partial panel unresolved',frequency(partial,g,'YRI')[2] is None)
    invalid=dict(d,populations=d['populations']*2); check('duplicate counts rejected',frequency(invalid,k,'YRI')[3]=='invalid_panel')
    check('wrong assembly rejected',not keys(dict(d,mappings=[dict(d['mappings'][0],assembly_name='GRCh37')])))
    check('reverse strand rejected',not keys(dict(d,mappings=[dict(d['mappings'][0],strand=-1)])))
    ids,pairs,pop,refs=evaluate([('rs334',k,'15333','',''),('rs334',g,'15175','','')],{'rs334':d},{})
    check('rsid baseline six pairs',len(pairs)==6)
    check('exact retains two correct pairs',sum(p['exact_match'] for p in pairs)==2)
    check('no incorrect allele transfer',all(p['alt']==p['vcf_alt'] for p in pairs if p['exact_match']))
    check('new allele population coverage',any(p['alt']=='G' for p in pop))
    ids2,_,_,refs2=evaluate([('rs334',k,'15333','','')],{}, {'rs334':'network'})
    check('failed request retained in reference denominator',len(refs2)==1 and not refs2[0]['exact_recovered'] and ids2[0]['status']=='request_error')
    with tempfile.TemporaryDirectory() as td:
        path=Path(td)/'test.gz'
        rows=['1\t10\t1\tA\tC\t.\t.\tRS=1','1\t10\t2\tA\tG\t.\t.\tRS=1','2\t20\t3\tC\tT\t.\t.\tRS=2','3\t30\t4\tT\tA\t.\t.\tRS=3','3\t31\t5\tTT\tA\t.\t.\tRS=4']
        with gzip.open(path,'wt') as f: f.write('##reference=GRCh38\n'+'\n'.join(rows)+'\n')
        a,b,_,_=select(path,3)
        check('distinct rsID sampling retains both alleles',len(a)==3 and len(b)==4)
        check('sampling deterministic',select(path,2)[0]==select(path,2)[0])
    check('multiallelic VCF row excluded',parse('1\t10\t1\tA\tC,G\t.\t.\tRS=1') is None)
    return tests

def main():
    p=argparse.ArgumentParser(); p.add_argument('--n',type=int,default=1000); p.add_argument('--out',default='cpm_milestone06'); p.add_argument('--vcf',default='clinvar_20261208.vcf.gz'); p.add_argument('--self-test',action='store_true'); a=p.parse_args()
    tests=self_test(); print('SELF TESTS:',sum(x['status']=='PASS' for x in tests),'/',len(tests),flush=True)
    if any(x['status']!='PASS' for x in tests): raise RuntimeError(tests)
    if a.self_test: return
    if not 1<=a.n<=10000: raise ValueError('n must be 1..10000')
    out=Path(a.out); out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()): raise ValueError('Use a new empty output directory')
    raw=out/'raw_ensembl'; raw.mkdir(); s=requests.Session(); start=stamp(); path=Path(a.vcf)
    print('Acquiring dated ClinVar release on Colab server...',flush=True)
    md5=acquire(s,path); sha=digest(path); print('Verified VCF:',sha,flush=True)
    ids,recs,header,eligible=select(path,a.n); print('Selected',len(ids),'rsIDs;',len(recs),'eligible VCF records',flush=True)
    (out/'vcf_header.txt').write_text('\n'.join(header)+'\n')
    (out/'sampled_rsids.txt').write_text('\n'.join(ids)+'\n')
    write_csv(out/'reference_vcf.csv',[dict(rsid=rs,chrom=k[0],pos=k[1],ref=k[2],alt=k[3],variation_id=v,classification=c,review_status=r) for rs,k,v,c,r in recs],['rsid','chrom','pos','ref','alt','variation_id','classification','review_status'])
    responses={}; errors={}; logs=[]
    try:
        r=request(s,'GET','https://rest.ensembl.org/info/data',headers={'Accept':'application/json'}); (out/'ensembl_release.json').write_bytes(r.content)
    except Exception as e: (out/'ensembl_release_error.txt').write_text(str(e))
    for i in range(0,len(ids),50):
        batch=ids[i:i+50]; t=stamp(); name=f'batch_{i//50:04d}.json'
        try:
            r=request(s,'POST',API,params={'pops':1},json={'ids':batch},headers={'Accept':'application/json'}); (raw/name).write_bytes(r.content); obj=r.json()
            if not isinstance(obj,dict): raise ValueError('Expected response dictionary')
            responses.update({rs:obj[rs] for rs in batch if rs in obj}); flag='success'
        except Exception as e:
            errors.update({rs:str(e) for rs in batch}); flag='error'
        logs.append(dict(batch=name,requested=len(batch),requested_ids=' '.join(batch),status=flag,retrieved_at=t)); print(f'Batch {i//50+1}/{math.ceil(len(ids)/50)}: {flag}',flush=True); time.sleep(0.5)
    x,y,z,w=evaluate(recs,responses,errors)
    write_csv(out/'rsid_audit.csv',x,['rsid','status','ensembl_alleles','vcf_records','exact_recovered','error'])
    write_csv(out/'candidate_pairs.csv',y,['rsid','chrom','pos','ref','alt','variation_id','vcf_chrom','vcf_pos','vcf_ref','vcf_alt','exact_match'])
    write_csv(out/'population_audit.csv',z,['rsid','chrom','pos','ref','alt','population','expected_alleles','allele_count','denominator','frequency','status','clinvar_vcf_match'])
    write_csv(out/'reference_recovery.csv',w,['rsid','chrom','pos','ref','alt','variation_id','exact_recovered','status'])
    write_csv(out/'requests.csv',logs,['batch','requested','requested_ids','status','retrieved_at'])
    write_csv(out/'self_tests.csv',tests,['check','status'])
    result=summary(x,y,z,w); (out/'summary.json').write_text(json.dumps(result,indent=2))
    meta=dict(started=start,finished=stamp(),vcf_url=URL,vcf_sha256=sha,vcf_published_md5=md5,seed=SEED,n=a.n,eligible_nonpilot_vcf_rows=eligible,scope='Autosomal GRCh38 biallelic SNV VCF rows with one numeric RS and numeric Variation ID; excludes three pilot rsIDs. All eligible records for sampled rsIDs retained.',limitations='VCF-based agreement, not independent clinical validity. Exact matching is defined against VCF coordinates, not evaluated on independent labels. Population sample completeness is not ancestry representation or clinical evidence coverage. No live XML condition-level benchmark.',api=API,script_sha256=digest(Path(__file__)))
    (out/'provenance.json').write_text(json.dumps(meta,indent=2)); print(json.dumps(result,indent=2),flush=True)
    with zipfile.ZipFile(str(out)+'.zip','w',zipfile.ZIP_DEFLATED) as zipf:
        for f in sorted(out.rglob('*')):
            if f.is_file(): zipf.write(f,f.relative_to(out))
    print('EXPORT:',str(out)+'.zip',flush=True)
if __name__=='__main__': main()
