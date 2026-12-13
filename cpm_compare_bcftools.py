"""Compare exact genomic keys with bcftools isec on archived CPM006 inputs.
No live genomic API requests. Python 3.10+ and bcftools on PATH.
"""
import argparse, csv, io, json, shutil, subprocess, zipfile
from collections import Counter
from pathlib import Path


def prepare(archive, out):
    with zipfile.ZipFile(archive) as z:
        refs=list(csv.DictReader(io.StringIO(z.read('reference_vcf.csv').decode())))
        raw={}
        for n in z.namelist():
            if n.startswith('raw_ensembl/') and n.endswith('.json'):
                block=json.loads(z.read(n)); assert not set(raw)&set(block); raw.update(block)
        old=list(csv.DictReader(io.StringIO(z.read('reference_recovery.csv').decode())))
    def key(r): return (r['chrom'],int(r['pos']),r['ref'],r['alt'])
    by={}
    for rs,d in raw.items():
        assert rs==d['name']
        ks=set()
        for m in d.get('mappings',[]):
            chrom=m.get('seq_region_name'); pos=m.get('start'); alleles=m.get('allele_string','').split('/')
            if (m.get('assembly_name'),m.get('strand'),m.get('coord_system'))!=('GRCh38',1,'chromosome') or chrom not in set(map(str,range(1,23))) or type(pos) is not int or pos!=m.get('end') or any(x not in {'A','C','G','T'} for x in alleles): continue
            ks.update((chrom,pos,alleles[0],a) for a in alleles[1:] if a!=alleles[0])
        by[rs]=ks
    refkeys={key(r) for r in refs}; enskeys=set().union(*by.values())
    assert set(by)=={r['rsid'] for r in refs}
    # Verify global coordinate keys cannot accidentally match a different rsID in this sample.
    global_match={(r['rsid'],key(r),r['variation_id']) for r in refs if key(r) in enskeys}
    per_id_match={(r['rsid'],key(r),r['variation_id']) for r in refs if key(r) in by[r['rsid']]}
    assert global_match==per_id_match, 'Global vs rsID-restricted recovery differs; stratify by rsID before comparison.'
    assert per_id_match=={(r['rsid'],key(r),r['variation_id']) for r in old if r['exact_recovered']=='True'}
    def write_vcf(name, keys):
        with (out/name).open('w') as f:
            f.write('##fileformat=VCFv4.2\n##reference=GRCh38\n')
            for c in range(1,23): f.write(f'##contig=<ID={c}>\n')
            f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
            for c,p,r,a in sorted(keys,key=lambda k:(int(k[0]),k[1],k[2],k[3])): f.write(f'{c}\t{p}\t.\t{r}\t{a}\t.\tPASS\t.\n')
    write_vcf('clinvar.vcf',refkeys); write_vcf('ensembl.vcf',enskeys)
    missing=[]
    for r in refs:
        k=key(r)
        if k in by[r['rsid']]: continue
        same=sorted(x[3] for x in by[r['rsid']] if x[:3]==k[:3])
        missing.append({**r,'ensembl_alts_same_locus_ref':','.join(same),'reason':'different_alternative_allele' if same else 'other_or_unsupported'})
    with (out/'unrecovered_reference_audit.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(refs[0])+['ensembl_alts_same_locus_ref','reason']); w.writeheader(); w.writerows(missing)
    report={'reference_associations':len(refs),'unique_reference_keys':len(refkeys),'unique_ensembl_keys':len(enskeys),'python_exact_unique_key_matches':len(refkeys&enskeys),'python_recovered_associations':len(per_id_match),'global_and_per_rsid_agree':True,'unrecovered_reasons':dict(Counter(r['reason'] for r in missing)),'external_comparator_status':'not_run'}
    return report,refkeys&enskeys


def main():
    p=argparse.ArgumentParser(); p.add_argument('archive'); p.add_argument('--out',default='cpm08_comparison'); p.add_argument('--prepare-only',action='store_true'); args=p.parse_args(); out=Path(args.out); out.mkdir(exist_ok=True,parents=True)
    report,expected=prepare(args.archive,out)
    if not args.prepare_only:
        if not shutil.which('bcftools'): raise SystemExit('Install bcftools, or use --prepare-only for local input checks.')
        def run(*cmd): return subprocess.run(cmd,check=True,capture_output=True,text=True).stdout
        report['bcftools_version']=run('bcftools','--version').splitlines()[0]
        for name in ('clinvar','ensembl'):
            run('bcftools','view','-Oz','-o',str(out/f'{name}.vcf.gz'),str(out/f'{name}.vcf'))
            run('bcftools','index','-f',str(out/f'{name}.vcf.gz'))
        result=out/'exact_intersection.vcf'
        run('bcftools','isec','-c','none','-n=2','-w1','-Ov','-o',str(result),str(out/'clinvar.vcf.gz'),str(out/'ensembl.vcf.gz'))
        observed=set()
        for line in result.read_text().splitlines():
            if line.startswith('#'): continue
            c,p,_,r,a,*_=line.split('\t'); observed.add((c,int(p),r,a))
        report.update(bcftools_exact_unique_key_matches=len(observed),python_only=len(expected-observed),bcftools_only=len(observed-expected),external_comparator_status='PASS' if observed==expected else 'FAIL')
    (out/'comparison_summary.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
    if report['external_comparator_status']=='FAIL': raise SystemExit(1)

if __name__=='__main__': main()
