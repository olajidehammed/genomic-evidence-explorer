"""CPM pilot repair and ClinVar discovery. Research use only."""
import argparse, json, math, time, zipfile
from pathlib import Path
import xml.etree.ElementTree as ET
import pandas as pd
import requests
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PANEL = dict(YRI=216, ESN=198, GWD=226, LWK=198, MSL=170,
             CEU=198, CHB=206, JPT=208)
BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
GENES = dict(rs334="HBB", rs1801133="MTHFR", rs6025="F5")

def archives(raw):
    root = ET.fromstring(raw)
    for node in root.iter():
        node.tag = node.tag.split("}")[-1]
    return list(root.iter("VariationArchive"))

def locations(archive):
    result = set()
    for loc in archive.findall("./ClassifiedRecord/SimpleAllele/Location/SequenceLocation"):
        ref, alt = loc.get("referenceAlleleVCF",""), loc.get("alternateAlleleVCF","")
        chrom, pos = loc.get("Chr"), loc.get("positionVCF","")
        if (loc.get("Assembly") == "GRCh38" and chrom and pos.isdigit()
                and ref in ("A","C","G","T") and alt in ("A","C","G","T") and ref != alt):
            result.add(("GRCh38", chrom, int(pos), ref, alt))
    return result

def ensembl_keys(data):
    out = set()
    for m in data.get("mappings", []):
        alleles = m.get("allele_string","").split("/")
        if (m.get("assembly_name") != "GRCh38" or m.get("strand") != 1
            or m.get("start") != m.get("end") or m.get("coord_system") != "chromosome"
            or not isinstance(m.get("start"),int) or not m.get("seq_region_name")
            or not all(a in ("A","C","G","T") for a in alleles)):
            continue
        for alt in alleles[1:]:
            if alt != alleles[0]:
                out.add(("GRCh38",str(m["seq_region_name"]),m["start"],alleles[0],alt))
    return out

def condition_rows(rsid, archive, key):
    rows = []
    for rcv in archive.findall("./ClassifiedRecord/RCVList/RCVAccession"):
        for c in rcv.findall("./RCVClassifications/GermlineClassification"):
            d = c.find("Description")
            desc = (d.text or "").strip() if d is not None else ""
            review = c.findtext("ReviewStatus", "")
            names = [n.text for n in rcv.findall("./ClassifiedConditionList/ClassifiedCondition") if n.text]
            rows.append(dict(rsid=rsid, assembly=key[0], chromosome=key[1],
                position=key[2], ref=key[3], alt=key[4],
                variation_id=archive.get("VariationID"),
                vcv=archive.get("Accession"), vcv_version=archive.get("Version"),
                rcv=rcv.get("Accession"), rcv_version=rcv.get("Version"),
                condition=" | ".join(names) or rcv.get("Title",""),
                rcv_title=rcv.get("Title"), classification=desc, review_status=review,
                conflict_reported=("conflicting" in (desc+" "+review).lower()),
                submission_count=d.get("SubmissionCount") if d is not None else None,
                last_evaluated=d.get("DateLastEvaluated") if d is not None else None,
                source=f'https://www.ncbi.nlm.nih.gov/clinvar/{rcv.get("Accession")}/'))
    return rows

def frequency(data, rsid, key, code):
    expected = PANEL[code]
    allowed = {k[4] for k in ensembl_keys(data)
               if k[:4] == key[:4]} | {key[3]}
    rows = [r for r in data.get("populations",[])
            if r.get("population") == "1000GENOMES:phase_3:"+code]
    result = dict(rsid=rsid, gene=GENES.get(rsid), assembly=key[0],
                  chromosome=key[1], position=key[2], ref=key[3], alt=key[4],
                  population=code, expected_alleles=expected, allele_count=None,
                  denominator=None, frequency=None, status="unresolved")
    # Refuse ambiguous genomic mappings and incomplete/malformed counts.
    if len({k[:4] for k in ensembl_keys(data)}) != 1 or not rows:
        return result
    counts = {}
    for row in rows:
        a, n, f = row.get("allele"),row.get("allele_count"),row.get("frequency")
        if (a not in allowed or a in counts or type(n) is not int or n < 0
            or not isinstance(f,(float,int)) or not 0 <= f <= 1):
            return result
        counts[a] = n
    total = sum(counts.values())
    if total <= 0 or total > expected:
        return result
    if not all(math.isclose(r["frequency"],r["allele_count"]/total,abs_tol=1e-6) for r in rows):
        return result
    result["denominator"] = total
    if key[4] in counts:
        result.update(allele_count=counts[key[4]],frequency=counts[key[4]]/total,
                      status="explicit")
    elif total == expected:
        result.update(allele_count=0,frequency=0.0,status="zero_complete_panel")
    return result

def download(url, params, session):
    # No API key; pace each request. Retry transient server failures.
    for attempt in range(3):
        time.sleep(0.5*(2**attempt))
        try:
            response = session.get(url,params=params,timeout=90)
            response.raise_for_status()
            return response
        except requests.RequestException as err:
            if attempt == 2:
                raise
            if err.response is not None and err.response.status_code not in (429,500,502,503,504):
                raise

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("pilot_zip")
    parser.add_argument("--live",action="store_true",help="Discover ClinVar IDs via ESearch")
    parser.add_argument("--out",default="cpm_milestone05")
    args=parser.parse_args()
    out=Path(args.out); out.mkdir(exist_ok=True,parents=True)
    if any(out.iterdir()):
        raise SystemExit("Output folder is not empty; choose a new --out folder.")
    with zipfile.ZipFile(args.pilot_zip) as z:
        pop=json.loads(z.read("population_raw_records.json"))
        refs=json.loads(z.read("clinvar_records.json"))
        raw={rs:z.read(f'clinvar_{r["variation_id"]}.xml') for rs,r in refs.items()}
    condition=[]; frequencies=[]; audit=[]; candidates=[]
    def check(name, ok):
        audit.append(dict(check=name,status="PASS" if ok else "FAIL"))
    for rs,data in pop.items():
        a=archives(raw[rs])[0]
        keys=locations(a) & ensembl_keys(data)
        check(rs+" exact curated allele match",len(keys)==1)
        for key in sorted(keys):
            rr=condition_rows(rs,a,key); condition.extend(rr)
            check(rs+" condition records available",bool(rr))
            for code in PANEL:
                frequencies.append(frequency(data,rs,key,code))
    cdf=pd.DataFrame(condition)
    fdf=pd.DataFrame(frequencies)
    check("24 pilot population comparisons",len(fdf)==24)
    check("14 explicit pilot frequencies",sum(fdf.status=="explicit")==14)
    check("10 complete-panel inferred zeros",sum(fdf.status=="zero_complete_panel")==10)
    check("41 pilot condition records",len(cdf)==41)
    check("3 explicit condition-level conflict flags",sum(cdf.conflict_reported)==3)
    check("HBB distinct alleles never inherit HbS VCV",
          {k[4] for k in locations(archives(raw["rs334"])[0])}=={"A"}
          and {"C","G"}.issubset({k[4] for k in ensembl_keys(pop["rs334"])}))
    # Negative controls: missing population and incomplete absent-alt count.
    key=next(iter(locations(archives(raw["rs6025"])[0])))
    check("missing population stays unresolved",frequency({"mappings":pop["rs6025"]["mappings"]},"rs6025",key,"YRI")["frequency"] is None)
    incomplete=dict(pop["rs6025"], populations=[dict(population="1000GENOMES:phase_3:YRI",allele="C",allele_count=100,frequency=1.0)])
    check("incomplete absent-alt panel stays unresolved",frequency(incomplete,"rs6025",key,"YRI")["frequency"] is None)
    cdf.to_csv(out/"condition_evidence.csv",index=False)
    fdf.to_csv(out/"corrected_population_frequencies.csv",index=False)
    for rs, sub in fdf.groupby("rsid"):
        fig, ax=plt.subplots(figsize=(9,4))
        values=sub.set_index("population").reindex(PANEL.keys())["frequency"]*100
        ax.bar(values.index,values)
        for i,v in enumerate(values):
            ax.text(i,0 if pd.isna(v) else v, "NA" if pd.isna(v) else f"{v:.2f}",ha="center",va="bottom",fontsize=8)
        ax.set(title=f"{rs}: 1000 Genomes phase 3 sample allele frequency",ylabel="Allele frequency (%)")
        ax.set_ylim(0,max(1,values.max()*1.18))
        fig.tight_layout(); fig.savefig(out/f"{rs}_corrected.png",dpi=180); plt.close(fig)
    print("Pilot condition records:",len(cdf),"| Conflicts flagged:",int(cdf.conflict_reported.sum()))
    print(fdf.status.value_counts().to_string())
    if args.live:
        live_rows=[]
        session=requests.Session()
        for rs,data in pop.items():
            try:
                search=download(BASE+"esearch.fcgi",dict(db="clinvar",term=rs,retmode="json",retmax=100),session)
                (out/f"{rs}_esearch.json").write_bytes(search.content)
                sr=search.json()["esearchresult"]; ids=sr["idlist"]
                complete=int(sr["count"])==len(ids)
                check(rs+" search not truncated",complete)
                matched_ids=set()
                for vid in ids:
                    try:
                        response=download(BASE+"efetch.fcgi",dict(db="clinvar",rettype="vcv",is_variationid="true",id=vid),session)
                        (out/f"vcv_{vid}.xml").write_bytes(response.content)
                        aa=[a for a in archives(response.content) if a.get("VariationID")==vid]
                        if len(aa)!=1:
                            raise ValueError("Expected one matching VCV")
                        common=locations(aa[0]) & ensembl_keys(data)
                        candidates.append(dict(rsid=rs,variation_id=vid,status="matched" if common else "no_exact_supported_snv_match",matched_alleles=len(common)))
                        if common: matched_ids.add(vid)
                        for k in sorted(common): live_rows.extend(condition_rows(rs,aa[0],k))
                    except Exception as e:
                        candidates.append(dict(rsid=rs,variation_id=vid,status="fetch_or_parse_error",error=str(e)))
                check(rs+" curated VCV rediscovered",str(refs[rs]["variation_id"]) in matched_ids)
                check(rs+" candidate retrieval complete",not any(x["rsid"]==rs and x["status"]=="fetch_or_parse_error" for x in candidates))
            except Exception as e:
                check(rs+" live discovery",False)
                candidates.append(dict(rsid=rs,status="search_error",error=str(e)))
        pd.DataFrame(candidates).to_csv(out/"discovery_candidates.csv",index=False)
        pd.DataFrame(live_rows,columns=cdf.columns).to_csv(out/"discovered_condition_evidence.csv",index=False)
        print("Live candidate statuses:",pd.DataFrame(candidates).status.value_counts().to_dict() if candidates else {})
    adf=pd.DataFrame(audit); adf.to_csv(out/"audit.csv",index=False)
    print(adf.to_string(index=False))
    print("Passed:",sum(adf.status=="PASS"),"/",len(adf))
    print("Mode:", "live discovery + pilot" if args.live else "offline pilot")
    print("Outputs:",out)

if __name__=="__main__":
    main()
