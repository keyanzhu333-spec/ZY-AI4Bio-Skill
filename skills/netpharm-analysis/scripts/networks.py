from common import *

HEAD=['#term ID','term description','observed gene count','background gene count','strength','signal','false discovery rate','matching proteins in your network (IDs)','matching proteins in your network (labels)']
CATS=['Process','Function','Component','KEGG']
def string_files(ctx,common):
    cfg=ctx.cfg
    if cfg['string']=='files':
        supplied={x.strip() for x in ctx.local(cfg['string_genes']).read_text(encoding='utf-8-sig').splitlines() if x.strip()}
        if supplied!=common:raise ValueError("STRING 输入基因与当前交集不同，禁止复用旧富集")
        if num(cfg['source_score'],0,1)>cfg['score']:raise ValueError("导出网络的原始阈值比请求阈值更高")
        return ctx.local(cfg['network']),ctx.local(cfg['enrichment'])
    api='https://string-db.org/api/'
    version=json.loads(ctx.get('string_version.json',api+'json/version').read_text())[0]
    save(ctx.dirs[6]/'STRING_version.json',version)
    opts=dict(species=9606,caller_identity='netpharm_analysis')
    def get(k,ids,**kwargs):
        return ctx.get(k+'.tsv',api+'tsv/'+k,identifiers='\r'.join(sorted(ids)),**opts,**kwargs)
    # GET requests are partitioned only for ID mapping; whole-set network and enrichment must stay intact.
    ids=set();genes=sorted(common)
    for j in range(0,len(genes),100):
        group=genes[j:j+100]
        p=ctx.get(f'map_{j}.tsv',api+'tsv/get_string_ids',identifiers='\r'.join(group),limit=1,echo_query=1,**opts)
        rows=list(read(p,['queryItem','preferredName','stringId','ncbiTaxonId']))
        if set(group)!={r['queryItem'] for r in rows} or any(r['queryItem']!=r['preferredName'] or r['ncbiTaxonId']!='9606' for r in rows):
            raise ValueError('STRING 名称或物种不一致，须先核对 mapping 表')
        ids.update(r['stringId'] for r in rows)
    if len(ids)!=len(genes):raise ValueError('STRING 多对一映射待核')
    if len(ids)>250:raise ValueError('请从 STRING 整批导出 network 和 enrichment 后切换 files 模式，不能分批富集')
    return get('network',ids,required_score=int(round(cfg['score']*1000)),add_nodes=0,network_type='functional'),get('enrichment',ids)

def analyze(ctx,common,pairs):
    cfg=ctx.cfg
    n,e=ctx.dirs[6:8]
    nodes={};edges=set();pathways=[];top=[];ppi={}
    enabled=cfg['string']!='off' and bool(common)
    if enabled:
        import networkx as nx
        network,enrichment=string_files(ctx,common)
        for x in read(network,['preferredName_A','preferredName_B','ncbiTaxonId','score']):
            a,b=sorted((x['preferredName_A'],x['preferredName_B']))
            if x['ncbiTaxonId']!='9606' or not {a,b}<=common:raise ValueError('STRING 包含其他物种或外加节点')
            score=num(x['score'],0,1)
            if cfg['string']=='files' and score<float(cfg['source_score']):
                raise ValueError('检测到低于声明来源阈值的边，请核实 source_score')
            if score>=cfg['score'] and a!=b:ppi[a,b]=max(ppi.get((a,b),0),score)
        graph=nx.Graph()
        graph.add_nodes_from(sorted(common));graph.add_edges_from(ppi)
        bt=nx.betweenness_centrality(graph);cl=nx.closeness_centrality(graph);cc=nx.clustering(graph)
        top=[dict(symbol=g,degree=graph.degree[g],betweenness=bt[g],closeness=cl[g],clustering=cc[g]) for g in sorted(common,key=lambda g:(-graph.degree[g],-bt[g],g))]
        table(n/'PPI_topology.csv',top,'symbol degree betweenness closeness clustering'.split())
        table(n/'PPI_edges.csv',[dict(source=a,target=b,score=v) for (a,b),v in sorted(ppi.items())],['source','target','score'])
        names(n/'isolated_genes.txt',nx.isolates(graph))
        ctx.count('PPI_nodes',len(graph),'nodes');ctx.count('PPI_edges',len(ppi),'edges');ctx.count('PPI_isolates',nx.number_of_isolates(graph))
        for (a,b),v in ppi.items():edges.add(('Gene:'+a,'Gene:'+b,'STRING',v,''))
        seen=set()
        for r in read(enrichment,'category term description ncbiTaxonId preferredNames number_of_genes number_of_genes_in_background fdr p_value'.split()):
            cat=r['category']
            if cat not in CATS:continue
            q=num(r['fdr'],0,1)
            if q>=cfg['fdr']:continue
            g={s.strip() for s in r['preferredNames'].split(',') if s.strip()}
            count=int(r['number_of_genes']);bg=int(r['number_of_genes_in_background'])
            if not (r['ncbiTaxonId']=='9606' and g<=common and 0<len(g)==count<=bg):raise ValueError('富集命中数、基因、物种或背景有误')
            if (cat,r['term']) in seen:raise ValueError("重复富集条目 "+r['term'])
            seen.add((cat,r['term']))
            pathways.append(dict(category=cat,ID=r['term'],description=r['description'],count=count,background=bg,rich_factor=count/bg,p_value=num(r['p_value'],0,1),FDR=q,genes=','.join(sorted(g)),ids=r.get('inputGenes',''),raw_genes=r['preferredNames']))
        pathways.sort(key=lambda x:(CATS.index(x['category']),x['FDR'],-x['count'],x['ID']))
        cols='category ID description count background rich_factor p_value FDR genes'.split()
        table(e/'enrichment_summary.csv',pathways,cols)
        for cat in CATS:
            sub=[r for r in pathways if r['category']==cat]
            ctx.count(cat,len(sub),'significant terms')
            table(e/f'enrichment.{cat}.tsv',[dict(zip(HEAD,[r['ID'],r['description'],r['count'],r['background'],'','',r['FDR'],r['ids'],r['raw_genes']])) for r in sub],HEAD)
            if cat=='KEGG':
                table(e/'KEGG_top.csv',sub[:cfg['top_n']],cols)
                for r in sub:
                    node='Pathway:'+r['ID'];nodes[node]=r['description']
                    for g in r['genes'].split(','):edges.add(('Gene:'+g,node,'KEGG_member','',r['FDR']))
    for g in common:nodes['Gene:'+g]=g
    for c in cfg['compounds']:
        if c['role']=='control':continue
        cid='Compound:'+c['id']
        for (key,g),hits in pairs.items():
            if key==c['id'] and g in common:
                nodes[cid]=c['name']
                edges.add((cid,'Gene:'+g,'predicted_target','',''))
                for herb in c.get('herbs',[]):
                    nodes['Herb:'+herb]=herb
                    edges.add(('Herb:'+herb,cid,'contains','',''))
    degrees={x['symbol']:x['degree'] for x in top}
    if not all(a in nodes and b in nodes for a,b,*_ in edges):raise ValueError('节点缺失')
    table(n/'Cytoscape_nodes.csv',[dict(ID=k,Label=v,Type=k.split(':')[0],PPI_degree=degrees.get(v,'') if k.startswith('Gene:') else '') for k,v in sorted(nodes.items())],['ID','Label','Type','PPI_degree'])
    cols=['Source','Target','Interaction','STRING_score','FDR']
    table(n/'Cytoscape_edges.csv',[dict(zip(cols,x)) for x in sorted(edges)],cols)
    return top,pathways
