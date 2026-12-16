"""Run a project from a JSON file, always into a new output directory."""
import argparse,sys,os
from common import *
import targets,networks,chemistry

DEFAULTS=dict(stp_gt=0.0,disease_gt=10.0,score=0.4,fdr=0.05,top_n=10,
              stp_sensitivity=[0,0.05,0.1,0.2,0.3],disease_sensitivity=[1,5,10,15,20],
              chembl=False,plots=True,string='off',species=9606,highlight_gt=0.1,highlight_pathway='')

def configure(ctx):
    cfg=ctx.cfg
    extras=set(cfg)-set(DEFAULTS)-set('title disease compounds hgnc genecards uniprot string_genes source_score network enrichment swissadme notes'.split())
    if extras:raise ValueError('未知参数 '+str(extras))
    for k,v in DEFAULTS.items():cfg.setdefault(k,v)
    if cfg['species']!=9606 or cfg['string'] not in ['off','files','online']:raise ValueError('仅支持人源；string 为 off/files/online')
    if not all(type(cfg[k])==bool for k in ('chembl','plots')):raise ValueError('chembl/plots 要求 true 或 false')
    if type(cfg['top_n'])!=int or cfg['top_n']<1:raise ValueError('top_n 必须为正整数')
    for k in ['stp_gt','score','fdr','highlight_gt']:cfg[k]=num(cfg[k],0,1)
    if not isinstance(cfg['highlight_pathway'],str):raise ValueError("highlight_pathway 应为 KEGG ID 字符串")
    if cfg['fdr']<=0 or round(cfg['score'],3)!=cfg['score']:raise ValueError('FDR 须大于 0，STRING 评分最多三位小数')
    cfg['disease_gt']=num(cfg['disease_gt'],0)
    for k in ['stp_sensitivity','disease_sensitivity']:
        cfg[k]=[num(x,0,1 if k.startswith('stp') else None) for x in cfg[k]]
    if not cfg['title'].strip() or not cfg['disease'].strip():raise ValueError('需要课题标题与疾病名称')
    if 'uniprot' in cfg and (not isinstance(cfg['uniprot'],list) or not cfg['uniprot']):raise ValueError('uniprot 需要非空 TSV 路径列表，使用 API 时删除此项')
    seen=set();cids=set();study=0
    for c in cfg['compounds']:
        c.setdefault('role','study')
        if set(c)-set('id role cid smiles name stp herbs'.split()):raise ValueError('未知化合物设置 '+str(c))
        if 'smiles' in c and ('cid' in c or not isinstance(c['smiles'],str) or not c['smiles'].strip()):
            raise ValueError('每个成分只指定 cid 或本地非空 smiles，避免结构歧义')
        if not c['name'].strip() or not re.fullmatch(r'[\w.-]+',c['id']) or c['id'] in seen:raise ValueError('无效或重复成分ID')
        seen.add(c['id'])
        if 'cid' in c:
            if type(c['cid'])!=int or c['cid']<1 or c['cid'] in cids:raise ValueError('CID 应为唯一正整数，合并同一分子的药材来源')
            cids.add(c['cid'])
        if not isinstance(c.get('herbs',[]),list) or any(not h.strip() for h in c.get('herbs',[])):raise ValueError('herbs 要求非空名称组成的数组')
        if c['role']=='study':
            study+=1
            if not c.get('stp'):raise ValueError('缺少研究成分 STP 文件')
            if cfg['chembl'] and not c.get('cid'):raise ValueError('ChEMBL 需要每个研究成分提供 CID')
        elif c['role']!='control' or c.get('stp'):raise ValueError('control 不应带 STP 数据，检查 role')
    if not study:raise ValueError('至少需要一个研究成分')
    if cfg.get('swissadme') and not cids and not any(c.get('smiles') for c in cfg['compounds']):raise ValueError('SwissADME 身份核对需要 CID 或 SMILES')
    save(ctx.log/'parameters.json',cfg)
    table(ctx.log/'00_parameters.csv',[dict(parameter=k,value=json.dumps(v,ensure_ascii=False)) for k,v in cfg.items()],['parameter','value'])
    if cfg.get('swissadme'):cfg['swissadme']=str(ctx.local(cfg['swissadme']))
    from importlib.metadata import version,PackageNotFoundError
    versions={'python':sys.version.split()[0]}
    for name in ('requests','rdkit','networkx','numpy','matplotlib','fonttools','pymupdf','pillow'):
        try:versions[name]=version(name)
        except PackageNotFoundError:pass
    save(ctx.log/'software.json',versions)

def report(ctx,res,top,terms):
    c=ctx.cfg;d=ctx.dirs
    notes=['# '+c['title'],'## 方法',
        f"研究对象为 {', '.join(x['name'] for x in c['compounds'] if x['role']=='study')}，疾病为 {c['disease']}。采用人源 SwissTargetPrediction 导出表，按复合物拆分亚基，保留原始概率 > {c['stp_gt']:g} 的记录。以人源 Reviewed UniProt 和 HGNC Approved 标准化。GeneCards 限定蛋白编码、Relevance Score > {c['disease_gt']:g}。各研究成分预测基因取并集后与疾病基因求交。对照药排除在主集合之外。"]
    if top:
        notes.append(f"采用 STRING 人源功能关联数据，保留综合评分 ≥ {c['score']:.3f} 的无向边，合并重复边，保留孤立节点。使用 NetworkX 计算无权图拓扑。按全部交集基因对应的 STRING 富集表筛选 FDR < {c['fdr']:g} 的条目，Rich factor 为命中数除以条目背景数。")
    if c['chembl']:notes.append('独立筛选 ChEMBL 人源单蛋白 B/F 类实验，纳入精确等号且单位为 nM 的 Ki、Kd、IC50 或 EC50，范围为 (0, 10000]。剔除潜在重复、异常、无活性或结论不清记录。该筛选仅作探索。')
    values={x['stage']:x['count'] for x in ctx.counts}
    notes+=['## 结果',f"得到 {res['drug']} 个预测基因和 {res['disease']} 个疾病基因，其中共同候选基因 {res['common']} 个。药物侧 UniProt/HGNC 待核登录号中，歧义 {values['UniProt_HGNC_ambiguous']} 个，未映射 {values['UniProt_HGNC_unmapped']} 个。"]
    if c['chembl']:notes.append(f"ChEMBL 共检出 {values['ChEMBL_human_single']} 条人源单蛋白记录，定量筛选通过 {values['ChEMBL_eligible']} 条，共映射 {values['ChEMBL_mapped']} 个基因。未达到筛选条件不能解释为无活性。")
    if top:
        notes.append(f"网络含 {len(top)} 个节点和 {values['PPI_edges']} 条边，孤立节点 {values['PPI_isolates']} 个。")
        if values['PPI_edges']:notes.append('按度值降序、介数降序及基因名排列，前列为 '+'、'.join(f"{x['symbol']}（度 {x['degree']}）" for x in top[:5] if x['degree'])+'。')
        notes.append('显著条目数为 '+ '，'.join(f"{k} {values[k]}" for k in networks.CATS)+'。')
        for cat in networks.CATS:
            first=next((r for r in terms if r['category']==cat),None)
            if first:notes.append(f"{cat} 排名第一的条目为 {first['description']}（{first['ID']}，命中 {first['count']} 个基因，FDR = {first['FDR']:.3g}）。")
    else:notes.append('本批次未运行网络拓扑与富集。'+('原因是交集为空。' if not res['common'] else '配置未启用 STRING。'))
    notes+=['## 解读与核查','复合物概率来自整体预测。拓扑和富集用于提出假说，不能据此判断直接结合、通路方向或治疗效果。请结合[阈值敏感性](../05_intersection/sensitivity.csv)、[双向溯源](../05_intersection/common_traceability.csv)及[计数表](../00_logs/00_count_log.csv)核对。']
    for s in sorted(d[1].glob('*_error.txt')):notes.append('三维结构未取得，详见 '+s.name)
    if (d[9]/'figures.json').exists():
        info=json.loads((d[9]/'figures.json').read_text(encoding='utf8'))
        notes+=['## 课题图集','[矢量图集](../09_figures/Figures.pdf) · [单图包](../09_figures/Images.zip) · [图件检查记录](../09_figures/figures.json)']
        for item in info['figures']:
            notes.append(f"![{item['stem']}](../09_figures/{item['stem']}.png)")
            if item['reason']:notes.append('本页说明：'+item['reason'])
    put(d[8]/'report.md','\n\n'.join(notes)+'\n')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('config',type=Path);p.add_argument('--out',required=True,type=Path)
    p.add_argument('--online',action='store_true',help='Allow public API calls for missing data')
    p.add_argument('--figures',action='store_true',help='Render the eight-figure gallery even when plots is disabled')
    p.add_argument('--cache',type=Path,help='Previous 00_logs/api snapshot (read only)')
    args=p.parse_args()
    ctx=Run(args.config,args.out,args.online,args.cache)
    try:
        if args.figures:ctx.cfg['plots']=True
        configure(ctx)
        cfg=ctx.cfg
        if cfg['chembl']:
            ctx.get('chembl_version.json','https://www.ebi.ac.uk/chembl/api/data/status.json')
        activities=chemistry.collect(cfg,ctx.out,ctx.get,put,table)
        common,pairs,counts=targets.analyze(ctx,activities)
        top,terms=networks.analyze(ctx,common,pairs)
        if cfg['plots']:
            os.environ.setdefault('MPLCONFIGDIR',str(ctx.log/'mpl'))
            from plots import render
            render(ctx.out,cfg['title'],cfg['fdr'],cfg['top_n'])
        report(ctx,counts,top,terms)
        ctx.status('COMPLETE')
        print(json.dumps(counts),ctx.out)
    except Exception as e:
        ctx.status('FAILED',str(e));raise
if __name__=='__main__':main()
