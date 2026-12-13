from pathlib import Path
import tempfile, zipfile, json
from cpm_compare_bcftools import prepare

base = Path(__file__).resolve().parent
with zipfile.ZipFile(base / 'CPM_Final_Comparison.zip') as archive:
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp)
        report, expected = prepare(base / 'cpm_milestone06.zip', out)
        for name in ['clinvar.vcf', 'ensembl.vcf', 'unrecovered_reference_audit.csv']:
            assert (out / name).read_bytes() == archive.read(name), name
            print('PASS | exact reconstruction:', name)
        observed = set()
        for line in archive.read('exact_intersection.vcf').decode().splitlines():
            if not line.startswith('#'):
                c, p, _, r, a, *_ = line.split('\t')
                observed.add((c, int(p), r, a))
        assert observed == expected
        assert len(observed) == 1027
        print('PASS | archived BCFtools intersection equals reconstructed Python keys')
        assert report['unrecovered_reasons'] == {'different_alternative_allele': 75}
        print('PASS | all 75 discrepancy reasons reproduced')
        result = json.loads(archive.read('comparison_summary.json'))
        assert result['external_comparator_status'] == 'PASS'
        assert result['python_only'] == result['bcftools_only'] == 0
        print('PASS | comparator summary agrees')
