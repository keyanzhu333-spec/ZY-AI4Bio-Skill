"""End-to-end checks on synthetic records only. No database credentials or internet required."""
import sys, tempfile, subprocess, shutil
from common import *

def check():
    if not __debug__:raise RuntimeError('Tests require assertions enabled')
    source=Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory(prefix='netpharm-') as temp:
        base=Path(temp)
        shutil.copytree(source.parent/'assets'/'demo',base/'inputs')
        cfg=base/'inputs/project.json'
        orig=json.loads(cfg.read_text(encoding='utf8'))
        for c in orig['compounds']:c.pop('smiles',None)
        orig['plots']=False
        def run(label,bad=None,**changes):
            save(cfg,dict(orig,**changes))
            path=base/label
            proc=subprocess.run([sys.executable,'-B',str(source/'run.py'),str(cfg),'--out',str(path)],
                capture_output=True,cwd=base,encoding='utf8',errors='replace')
            if bad:
                assert proc.returncode and bad in proc.stderr,(bad,proc.stderr)
            else:
                assert proc.returncode==0,proc.stderr
                assert json.loads((path/'00_logs/status.json').read_text(encoding='utf8'))['status']=='COMPLETE'
            return path
        out=run('baseline')
        data=lambda name:list(read(out/name))
        assert json.loads((out/'05_intersection/counts.json').read_text())==dict(drug=4,disease=4,common=3)
        assert len(data('05_intersection/common_traceability.csv'))==6
        assert data('03_standardized/ambiguous.csv')[0]['accession']=='U03'
        assert {r['accession'] for r in data('03_standardized/unmapped.csv')}=={'U04','U06'}
        assert {r['symbol'] for r in data('04_disease/retained.csv')}=={'SIM1','SIM2','SIM3','SIM7'}
        assert (out/'06_network/isolated_genes.txt').read_text().strip()=='SIM3'
        assert [r['score'] for r in data('06_network/PPI_edges.csv')]==['0.6']
        assert len(data('07_enrichment/enrichment_summary.csv'))==2
        pairs={(x['Source'],x['Target']) for x in data('06_network/Cytoscape_edges.csv') if x['Interaction']=='predicted_target'}
        assert pairs=={('Compound:A','Gene:SIM1'),('Compound:A','Gene:SIM2'),('Compound:B','Gene:SIM3')}
        assert not (out/'02_drug_targets/ChEMBL_single.csv').exists()
        sha=digest(out/'05_intersection/common.txt')
        run('baseline','FileExistsError')
        assert sha==digest(out/'05_intersection/common.txt')
        empty=run('empty',disease_gt=500)
        assert not (empty/'05_intersection/common.txt').read_bytes() and not (empty/'06_network/PPI_topology.csv').exists()
        run('wrong-set','ValueError',disease_gt=13)
        run('inconsistent-score','source_score',source_score=.4)
        run('missing-cache','RuntimeError',string='online')
        run('wrong-species','ValueError',species=10090)
        run('duplicate-id','ValueError',compounds=orig['compounds']*2)
        run('bad-number','ValueError',stp_gt='nan')
    print('PASS: synthetic multi-compound, ambiguity, provenance, isolate, thresholds, empty set, offline and output guards')
if __name__=='__main__':check()
