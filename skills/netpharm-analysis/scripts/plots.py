"""Render from a completed analysis. No API clients and no changes to input tables."""
import argparse,json,os,zipfile
from pathlib import Path
from xml.etree import ElementTree as ET
from gallery.data import Gallery,require,load

STEMS=['Fig01_Structures','Fig02_Venn','Fig03_PPI','Fig04_Hubs','Fig05_GO','Fig06_KEGG','Fig07_CompoundTargets','Fig08_Pathways']
LABELS=['化合物结构与预测性质','药物与疾病靶点交集','蛋白关联网络','度和介数中心性','GO 功能富集','KEGG 通路富集','成分与预测靶点','成分、靶点与通路']

def package(ctx):
    import fitz
    from PIL import Image
    out=ctx.dest
    book=fitz.open();info=[];toc=[]
    archive=out/'Images.zip'
    with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
        for i,(stem,label) in enumerate(zip(STEMS,LABELS),1):
            code=f'{i:02d}';reason=ctx.remarks.get(code,'')
            path=out/stem
            with Image.open(path.with_suffix('.png')) as im,fitz.open(path.with_suffix('.pdf')) as doc:
                require(len(doc)==1 and not doc[0].get_images() and doc[0].get_drawings(),stem+' rasterized PDF')
                require(all(abs(x-300)<.1 for x in im.info['dpi']),stem+' DPI')
                require(all(abs(a-b*300/72)<2 for a,b in zip(im.size,(doc[0].rect.width,doc[0].rect.height))),stem+' page mismatch')
                require(not ET.parse(path.with_suffix('.svg')).findall('.//{*}image'),stem+' rasterized SVG')
                info.append(dict(stem=stem,label=label,reason=reason,pixels=im.size,dpi=300,vector=True))
                book.insert_pdf(doc);toc.append([1,code+'  '+label,i])
            for ext in ('png','pdf','svg'):
                f=path.with_suffix('.'+ext)
                z.write(f,ext.upper()+'/'+f.name)
    book.set_toc(toc)
    book.set_metadata({'title':ctx.title,'subject':ctx.drug+' / '+ctx.disease})
    book.save(out/'Figures.pdf',garbage=4,deflate=True)
    book.close()
    with fitz.open(out/'Figures.pdf') as doc,zipfile.ZipFile(archive) as z:
        require(len(doc)==8 and len(z.namelist())==24 and z.testzip() is None,'Export failed')
    meta=dict(project=ctx.title,disease=ctx.disease,compounds=[x['id'] for x in ctx.cfg['compounds']],
              counts=ctx.counts,ppi_edges=len(ctx.ppi),mcode_modules=len(ctx.modules),
              enrichment_terms=len(ctx.terms),kegg_terms=len(ctx.kegg),highlight=ctx.highlight,
              highlight_missing=ctx.highlight_missing,top_n=ctx.top,fdr_lt=ctx.fdr,figures=info)
    (out/'figures.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf8')
    print('Verified 8 pages, 24 individual files. Notes:',ctx.remarks,flush=True)

def render(out,title=None,fdr=None,top_n=None,*,dest=None,modules=None,highlight=None):
    run=Path(out).resolve()
    if dest is None:
        dest=run/'09_figures'
        dest.mkdir(exist_ok=True)
        require(not any(dest.iterdir()),'The figure directory is not empty')
    else:
        dest=Path(dest).resolve()
        if dest.exists():raise FileExistsError(dest)
    ctx=Gallery(run,dest,modules,highlight)
    dest.mkdir(exist_ok=True,parents=True)
    os.environ.setdefault('MPLCONFIGDIR',str(dest/'.mpl'))
    from gallery import theme,networks,targets,enrichment
    token=theme.active.set(ctx)
    try:
        with theme.mpl.rc_context(theme.style):
            if any(x.get('parent_smiles') for x in ctx.compounds):
                from gallery.structures import structures
                structures(ctx)
            else:ctx.empty('01',STEMS[0],'Compound structures','No structure input. Supply a PubChem CID or a parent SMILES string.')
            if ctx.counts['drug']+ctx.counts['disease']:targets.venn(ctx)
            else:ctx.empty('02',STEMS[1],'Target intersection','Both sets are empty after filtering.')
            if ctx.nodes:
                networks.draw_ppi(ctx)
                targets.hubs(ctx)
            else:
                msg='No shared genes after filtering.' if not ctx.genes else 'STRING network analysis was not performed.'
                ctx.empty('03',STEMS[2],'Protein association network',msg)
                ctx.empty('04',STEMS[3],'Network centrality',msg)
            none='Enrichment was not performed.' if not ctx.has_enrichment else f'No terms met FDR < {ctx.fdr:g}.'
            if any(x['category']!='KEGG' for x in ctx.terms):enrichment.draw_go(ctx)
            else:ctx.empty('05',STEMS[4],'Gene Ontology enrichment',none)
            if ctx.kegg:enrichment.draw_kegg(ctx)
            else:ctx.empty('06',STEMS[5],'KEGG pathway enrichment',none)
            if ctx.genes:targets.compound_targets(ctx)
            else:ctx.empty('07',STEMS[6],'Compound–target network','No shared genes after filtering.')
            if ctx.kegg:networks.draw_pathways(ctx)
            else:ctx.empty('08',STEMS[7],'Compound–target–pathway network',none)
            package(ctx)
    finally:theme.active.reset(token)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run',type=Path,help='Completed run directory with metadata and analysis tables')
    parser.add_argument('--out',type=Path,required=True,help='New gallery directory')
    parser.add_argument('--mcode',type=Path,help='Verified MCODE module table from this network')
    parser.add_argument('--highlight',help='KEGG pathway ID to emphasize if present')
    args=parser.parse_args()
    status=args.run/'00_logs/status.json'
    if status.is_file() and load(status)['status']!='COMPLETE':parser.error('Analysis has not completed')
    render(args.run,dest=args.out,modules=args.mcode,highlight=args.highlight)
