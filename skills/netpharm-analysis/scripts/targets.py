from common import *

class Symbols:
    def __init__(self,path):
        self.index={k:defaultdict(set) for k in ['symbol','prev_symbol','uniprot_ids','alias_symbol']}
        for r in read(path,['symbol','hgnc_id','status']):
            if r['status']!='Approved':continue
            for key,index in self.index.items():
                for token in r.get(key,'').split('|'):
                    if token.strip():index[token.strip()].add((r['symbol'],r['hgnc_id']))
        if not self.index['symbol']:raise ValueError('未找到 HGNC Approved 行')
    def match(self,symbol,ac):
        acc=set()
        for token in re.split(r'[\s,;|]+',ac):
            acc.update(self.index['uniprot_ids'].get(token,()))
        for key,index in self.index.items():
            hits=acc if key=='uniprot_ids' else index.get(symbol,set())
            if not hits:continue
            if len(hits)!=1 or (acc and hits!=acc):
                return '','','ambiguous','|'.join(sorted(s for s,h in hits|acc))
            g,h=next(iter(hits))
            return g,h,'confirmed',key
        return '','','unmapped','no HGNC match'

def lookup(ctx,accessions,hgnc):
    conf=ctx.cfg
    found=defaultdict(set)
    if conf.get('uniprot'):
        files=[ctx.local(f) for f in conf['uniprot']]
    else:
        files=[]
        ids=sorted(accessions)
        for i in range(0,len(ids),35):
            query='('+' OR '.join('accession:'+a for a in ids[i:i+35])+') AND (organism_id:9606) AND (reviewed:true)'
            files.append(ctx.get(f'uniprot_{i}.tsv','https://rest.uniprot.org/uniprotkb/search',
                query=query,fields='accession,id,reviewed,organism_id,gene_primary,protein_name',format='tsv',size=500))
    for p in files:
        for r in read(p,['Entry','Organism (ID)','Reviewed','Gene Names (primary)']):
            if r['Organism (ID)']=='9606' and r['Reviewed'].lower()=='reviewed':
                found[r['Entry']].add(r['Gene Names (primary)'])
    rows=[];ok={}
    for ac in sorted(accessions):
        s=found[ac];sym='|'.join(sorted(s))
        if not s:g,h,tag,note='','','unmapped','no reviewed human match'
        elif len(s)>1:g,h,tag,note='','','ambiguous','multiple UniProt symbols'
        else:g,h,tag,note=hgnc.match(sym,ac)
        if tag=='confirmed':ok[ac]=g
        rows.append(dict(accession=ac,uniprot_symbol=sym,symbol=g,hgnc_id=h,status=tag,detail=note))
    for tag in ['confirmed','unmapped','ambiguous']:
        group=[r for r in rows if r['status']==tag]
        table(ctx.dirs[3]/(tag+'.csv'),group,'accession uniprot_symbol symbol hgnc_id status detail'.split())
        ctx.count('UniProt_HGNC_'+tag,len(group),'accessions')
    return ok

def analyze(ctx,activities):
    cfg=ctx.cfg;_,_,t,u,d,i,*_=ctx.dirs
    hgnc=Symbols(ctx.local(cfg['hgnc']))
    source=[];exp=[]
    for c in cfg['compounds']:
        if c['role']!='study':continue
        for x in read(ctx.local(c['stp']),['Uniprot ID','Probability*']):
            probability=num(x['Probability*'],0,1)
            ids=[k.strip() for k in x['Uniprot ID'].split('&') if k.strip()]
            r=dict(compound=c['id'],line=x['_line'],probability=probability,target=x.get('Target',''),raw_ids=x['Uniprot ID'],complex=int(len(ids)>1))
            source.append(r)
            if any(not re.fullmatch('[A-Z0-9]+(?:-[0-9]+)?',k) for k in ids):
                raise ValueError(f"非标准登录号 {r}")
            for a in ids:exp.append(dict(r,accession=a))
    cols='compound line probability target raw_ids complex'.split()
    table(t/'STP_rows.csv',source,cols)
    table(t/'STP_expanded.csv',exp,cols+['accession'])
    ctx.count('STP_raw',len(source),'rows')
    ctx.count('STP_missing_ID',sum(not x['raw_ids'].strip('& ') for x in source),'rows')
    ctx.count('STP_complex',sum(x['complex'] for x in source),'rows')
    ctx.count('STP_expanded',len(exp),'records')
    ctx.count('STP_distinct',len({x['accession'] for x in exp}),'accessions')
    acs={x['accession'] for x in exp+activities if x['accession']}
    mapping=lookup(ctx,acs,hgnc)
    mapped=[dict(x,symbol=mapping[x['accession']]) for x in exp if x['accession'] in mapping]
    stp=[r for r in mapped if r['probability']>cfg['stp_gt']]
    predicted={r['symbol'] for r in stp}
    measured=[dict(r,symbol=mapping[r['accession']]) for r in activities if r['eligible'] and r['accession'] in mapping]
    meas={r['symbol'] for r in measured}
    names(u/'predicted.txt',predicted)
    if cfg['chembl']:
        table(u/'measured.csv',measured,['compound','symbol','accession','activity_id','standard_type','standard_value','standard_units'])
        names(u/'measured.txt',meas)
        ctx.count('ChEMBL_human_single',len(activities),'records')
        ctx.count('ChEMBL_eligible',sum(r['eligible'] for r in activities),'records')
        ctx.count('ChEMBL_mapped',len(meas))
    pairs=defaultdict(list)
    for r in stp:pairs[r['compound'],r['symbol']].append(r)
    table(u/'compound_gene.csv',[dict(compound=c,symbol=g,accessions='|'.join(sorted({x['accession'] for x in rs})),lines='|'.join(map(str,sorted({x['line'] for x in rs}))),max_probability=max(x['probability'] for x in rs)) for (c,g),rs in sorted(pairs.items())],['compound','symbol','accessions','lines','max_probability'])
    ctx.count('STP_retained',len(stp),'mapped subunit records')
    ctx.count('STP_pairs',len(pairs),'compound-gene pairs')
    ctx.count('STP_genes',len(predicted))
    rows=[]
    for x in read(ctx.local(cfg['genecards']),['Symbol','Type','Relevance Score'],True):
        g,h,tag,note=hgnc.match(x['Symbol'],x.get('UniProt ID',''))
        rows.append(dict(line=x['_line'],raw_symbol=x['Symbol'],type=x['Type'],score=num(x['Relevance Score']),symbol=g,hgnc_id=h,status=tag,detail=note))
    coding=[r for r in rows if r['type'].casefold()=='protein coding']
    main=[r for r in coding if r['score']>cfg['disease_gt']]
    fields='line raw_symbol type score symbol hgnc_id status detail'.split()
    table(d/'retained.csv',[r for r in main if r['symbol']],fields)
    table(d/'review.csv',[r for r in coding if not r['symbol']],fields)
    ctx.count('AD_main_unmapped',sum(r['status']=='unmapped' for r in main),'rows')
    ctx.count('AD_main_ambiguous',sum(r['status']=='ambiguous' for r in main),'rows')
    by=defaultdict(list)
    for r in main:
        if r['symbol']:by[r['symbol']].append(r)
    ad=set(by);common=predicted&ad
    names(d/'disease.txt',ad);names(i/'common.txt',common)
    for key,rs in [('GeneCards_all',rows),('protein_coding',coding),('score_retained',main)]:ctx.count(key,len(rs),'rows')
    ctx.count('disease_genes',len(ad));ctx.count('common_genes',len(common))
    if cfg['chembl']:
        names(i/'measured_common.txt',meas&ad)
        names(i/'expanded_common.txt',(predicted|meas)&ad)
    counts=dict(drug=len(predicted),disease=len(ad),common=len(common))
    save(i/'counts.json',counts)
    tr=[dict(compound=a['compound'],symbol=a['symbol'],HGNC_ID=b['hgnc_id'],accession=a['accession'],STP_line=a['line'],complex=a['complex'],probability=a['probability'],GeneCards_line=b['line'],raw_symbol=b['raw_symbol'],score=b['score']) for a in stp for b in by.get(a['symbol'],[])]
    table(i/'common_traceability.csv',tr,'compound symbol HGNC_ID accession STP_line complex probability GeneCards_line raw_symbol score'.split())
    if {r['symbol'] for r in tr}!=common:raise ValueError('交集与溯源表不一致')
    checks=[]
    for side,thresholds in [('GeneCards',[None]+sorted(set(cfg['disease_sensitivity']+[cfg['disease_gt']]))),('STP',sorted(set(cfg['stp_sensitivity']+[cfg['stp_gt']])))]:
        for v in thresholds:
            drug,dis=predicted,ad
            if side=='GeneCards':dis={r['symbol'] for r in coding if r['symbol'] and (v is None or r['score']>v)}
            else:drug={r['symbol'] for r in mapped if r['probability']>v}
            checks.append(dict(side=side,strict_gt=v if v!=None else 'no score filter',drug=len(drug),disease=len(dis),common=len(drug&dis),genes='|'.join(sorted(drug&dis))))
    table(i/'sensitivity.csv',checks,['side','strict_gt','drug','disease','common','genes'])
    return common,pairs,counts
