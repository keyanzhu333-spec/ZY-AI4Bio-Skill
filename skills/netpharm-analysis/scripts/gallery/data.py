"""Normalize the validated run outputs without consulting any other study."""
import json,csv,math
from collections import Counter
from pathlib import Path

def rows(p):
    if not p.is_file():return []
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def load(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))
def require(ok,why):
    if not ok:raise ValueError(why)

class Gallery:
    def __init__(self,run,dest,modules=None,highlight=None):
        r=self.run=Path(run)
        self.dest=Path(dest)
        self.remarks={}
        config=r/'00_logs/parameters.json'
        legacy=not config.exists()
        if legacy:config=r/'netpharm.case.json'
        self.cfg=cfg=load(config)
        cfg.setdefault('highlight_gt',.1)
        self.highlight=highlight if highlight is not None else cfg.get('highlight_pathway','')
        self.title=cfg['title']
        self.disease=cfg['disease']
        self.top=int(cfg['top_n'])
        self.fdr=float(cfg['fdr'])
        study=[c for c in cfg['compounds'] if c.get('role','study')=='study']
        self.short=study[0]['id'] if len(study)==1 else f'{len(study)} compounds'
        self.drug=study[0]['name'] if len(study)==1 else f'{len(study)} compounds'
        self.brand=self.short+'  ·  '+self.disease
        if str(cfg.get('notes','')).startswith('SIMULATED'):self.brand='SIMULATED DATA  ·  '+self.disease
        self.compounds=rows(r/'01_compounds/compounds.csv')
        if legacy:
            adme={x['compound']:x for x in rows(r/'01_compounds/ADME_summary.csv')}
            bycid={str(c.get('cid')):c for c in cfg['compounds']}
            for x in self.compounds:
                c=bycid[x['CID']]
                a=adme.get(x['compound'],{})
                x.update(a)
                x.update(compound=c['id'],name=c['name'],role=c.get('role','study'),cid=x['CID'],
                    parent_smiles=x['desalted_SMILES'],inchikey=x['InChIKey'],
                    stereo_difference=int(x['stereo_note']!='match'),adme_status='matched' if a.get('MW') else 'not provided')
        if self.compounds:
            require({x['compound'] for x in self.compounds}=={c['id'] for c in cfg['compounds']},'Compounds do not match this batch')
        i=r/'05_intersection';n=r/'06_network';e=r/'07_enrichment'
        self.genes=sorted(set((i/'common.txt').read_text(encoding='utf-8-sig').split()))
        common=set(self.genes)
        self.counts=load(i/'counts.json')
        require(len(common)==self.counts['common']<=min(self.counts['drug'],self.counts['disease']),'Inconsistent overlap')
        self.traces=rows(i/'common_traceability.csv')
        if legacy and len(study)==1:
            for x in self.traces:x.setdefault('compound',self.short)
        require({x['symbol'] for x in self.traces}==common,'Intersection and provenance disagree')
        require(all(x['compound'] in {c['id'] for c in study} and 0<=float(x['probability'])<=1 for x in self.traces),'Unknown compound or probability')
        self.nodes=rows(n/'PPI_topology.csv')
        edges=rows(n/'Cytoscape_edges.csv')
        self.ppi=rows(n/'PPI_edges.csv')
        if legacy:
            self.ppi=[dict(source=x['Source'][5:],target=x['Target'][5:],score=x['STRING_score']) for x in edges if x['Interaction']=='STRING']
        require({('Compound:'+x['compound'],'Gene:'+x['symbol']) for x in self.traces}==
                {(x['Source'],x['Target']) for x in edges if x['Interaction']=='predicted_target'},'Compound–gene edges do not match provenance')
        pairs={tuple(sorted((x['source'],x['target']))) for x in self.ppi}
        require(len(pairs)==len(self.ppi) and all(a!=b and {a,b}<=common for a,b in pairs),'Misassigned network edges')
        require(all(cfg['score']<=float(x['score'])<=1 for x in self.ppi),'Invalid score')
        degree=Counter(g for ab in pairs for g in ab)
        self.has_network=(n/'PPI_topology.csv').is_file()
        if self.has_network:
            require({x['symbol'] for x in self.nodes}==common and len(self.nodes)==len(common),'Missing network node(s)')
            require(all(int(x['degree'])==degree[x['symbol']] and 0<=float(x['betweenness'])<=1 for x in self.nodes),'Invalid degree or betweenness')
        elif self.ppi:raise ValueError('Missing topology data')
        self.modules=rows(Path(modules) if modules else n/'MCODE_modules.csv')
        if modules:require(bool(self.modules),'No MCODE records in requested file')
        for m in self.modules:
            group=set(m['members'].split('|'))
            require(self.has_network and group<=common and len(group)==int(m['nodes']) and sum(set(edge)<=group for edge in pairs)==int(m['edges']),'MCODE membership/edge mismatch')
        file=e/'enrichment_summary.csv'
        self.has_enrichment=file.is_file()
        self.terms=rows(file)
        for x in self.terms:
            hits=set(x['genes'].split(','))
            require(hits<=common and 0<len(hits)==int(x['count'])<=int(x['background']),'Invalid term membership')
            require(0<=float(x['FDR'])<self.fdr and math.isclose(float(x['rich_factor']),len(hits)/int(x['background'])),'Invalid FDR or rich factor')
        self.kegg=[x for x in self.terms if x['category']=='KEGG']
        require({('Gene:'+g,'Pathway:'+x['ID']) for x in self.kegg for g in x['genes'].split(',')}==
                {(x['Source'],x['Target']) for x in edges if x['Interaction']=='KEGG_member'},'Pathway network does not match membership')
        self.highlight_missing=bool(self.highlight and self.highlight not in {x['ID'] for x in self.kegg})
        if self.highlight_missing:self.highlight=''
    def empty(self,code,stem,title,reason):
        from .theme import frame,finish,INK,TEAL,GRID
        import textwrap
        code=str(code).zfill(2)
        self.remarks[code]=reason
        f=frame(code,title,'Data availability',12,6)
        f.text(.06,.59,'No plot for this batch',fontsize=19,color=TEAL,weight='bold')
        f.text(.06,.48,textwrap.fill(reason,82),va='top',color=INK,fontsize=14,linespacing=1.6)
        finish(f,stem,'No values have been imputed.')
