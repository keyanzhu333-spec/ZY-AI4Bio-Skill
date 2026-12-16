"""Read existing cytoHubba scores after verifying the PPI network and degrees."""
from common import *
import argparse,io,zipfile
from xml.etree import ElementTree as ET

def symbol(x):
    return x.strip().removeprefix('Gene:')

def check(z,genes,edges):
    for path in z.namelist():
        if '/networks/' not in path or not path.endswith('.xgmml'):continue
        xml=ET.fromstring(z.read(path))
        nodes={n.get('id'):symbol(n.get('label','')) for n in xml.findall('.//{*}node') if n.get('id')}
        if set(nodes.values())!=genes or len(nodes)!=len(genes):continue
        rows=xml.findall('.//{*}edge')
        got={tuple(sorted((nodes.get(x.get('source'),''),nodes.get(x.get('target'),'')))) for x in rows}
        if got==edges and len(rows)==len(edges):return path
    raise ValueError('工程中的 PPI 节点或边与本批次不一致，不能合并结果')

def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('run',type=Path);a.add_argument('session',type=Path);a.add_argument('--top',type=int,default=10)
    args=a.parse_args()
    if args.top<1:raise ValueError('top 必须为正数')
    folder=args.run/'06_network'
    degree={r['symbol']:int(r['degree']) for r in read(folder/'PPI_topology.csv')}
    edges={tuple(sorted([r['source'],r['target']])) for r in read(folder/'PPI_edges.csv')}
    with zipfile.ZipFile(args.session) as z:
        network=check(z,set(degree),edges)
        candidates=[]
        for p in z.namelist():
            if not p.endswith('HubbaTable.cytable'):continue
            rows=list(csv.reader(io.StringIO(z.read(p).decode('utf-8-sig'))))
            cols=rows[1][1:]
            if 'Degree' not in cols or len(set(cols))!=len(cols):continue
            raw=[r for r in rows[5:] if r]
            if any(len(r)!=len(cols)+1 for r in raw):continue
            if {symbol(r[0]) for r in raw}!=set(degree) or len(raw)!=len(degree):continue
            scores={symbol(r[0]):dict(zip(cols,map(num,r[1:]))) for r in raw}
            if all(v['Degree']==degree[g] for g,v in scores.items()):candidates.append((p,cols,scores))
        if len(candidates)!=1:raise ValueError('须有一张与本次基因、Degree 一致的 HubbaTable，检查插件和工程版本')
        path,cols,scores=candidates[0]
    standard=[k for k in cols if k!='ClusteringCoefficient']
    summary=[]
    for g,row in scores.items():
        ranks={k:1+sum(r[k]>row[k] for r in scores.values()) for k in cols}
        summary.append(dict(symbol=g,hits=sum(ranks[k]<=args.top for k in standard),methods=len(standard),
                            hits_all=sum(r<=args.top for r in ranks.values()),mean_rank=sum(ranks[k] for k in standard)/len(standard),**ranks))
    out=folder/'cytoHubba'
    out.mkdir(exist_ok=False)
    table(out/'scores.csv',[dict(symbol=g,**scores[g]) for g in sorted(scores)],['symbol']+cols)
    table(out/'ranks.csv',sorted(summary,key=lambda r:(-r['hits'],r['mean_rank'],r['symbol'])),['symbol','hits','methods','hits_all','mean_rank']+cols)
    save(out/'source.json',dict(sha256=digest(args.session),session=args.session.name,network=network,table=path,top=args.top,methods=standard))
    print(len(summary),'genes,',len(cols),'plugin score columns')
if __name__=='__main__':main()
