from .theme import *
from fontTools.pens.basePen import BasePen
from fontTools.svgLib.path import parse_path
from matplotlib.patches import PathPatch
from matplotlib.path import Path as MPath
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Chem import rdDepictor
from xml.etree import ElementTree as ET
class Pen(BasePen):
 def __init__(self):
  super().__init__(None); self.v=[]; self.c=[]
 def put(self,c,*p): self.v.extend(p); self.c.extend([c]*len(p))
 def _moveTo(self,x):self.start=x; self.put(1,x)
 def _lineTo(self,x):self.put(2,x)
 def _curveToOne(self,*x):self.put(4,*x)
 def _qCurveToOne(self,*x):self.put(3,*x)
 def _closePath(self):self.put(79,self.start)

def draw(ax,row,width):
 m=Chem.MolFromSmiles(row['parent_smiles'])
 if m is None or (row.get('inchikey') and Chem.MolToInchiKey(m)!=row['inchikey']): raise ValueError('Structure identity check failed: '+row['compound'])
 rdDepictor.Compute2DCoords(m)
 d=rdMolDraw2D.MolDraw2DSVG(width,300)
 opts=d.drawOptions();opts.padding=.09;opts.clearBackground=False;opts.bondLineWidth=2.7
 opts.updateAtomPalette({6:(.10,.17,.25),7:(.18,.32,.78),8:(.79,.15,.19)})
 d.DrawMolecule(m);d.FinishDrawing()
 for tag in ET.fromstring(d.GetDrawingText()):
  if 'd' not in tag.attrib:continue
  attrs=dict(tag.attrib)
  attrs.update(dict(t.split(':',1) for t in tag.get('style','').split(';') if ':' in t))
  pen=Pen();parse_path(attrs['d'],pen)
  ax.add_patch(PathPatch(MPath(pen.v,pen.c),fc=attrs.get('fill','black'),ec=attrs.get('stroke','none'),lw=2.05))
 ax.set(xlim=(0,width),ylim=(300,0),aspect='equal');ax.axis('off')

def structures(ctx):
 from rdkit.Chem import rdMolDescriptors,Descriptors
 rows=sorted(ctx.compounds,key=lambda x:x['role']!='study')
 if not rows or not any(r.get('parent_smiles') for r in rows):
  return ctx.empty('01','Fig01_Structures','Compound structures','No validated structure supplied. Provide a PubChem CID or a local SMILES string.')
 total=len(rows)
 if total>12:
  rows=rows[:12]
  ctx.remarks['01']=f'Showing 12 of {total} compounds in input order, study compounds first.'
 n=len(rows); cols=min(3,n) if n>2 else n
 nr=math.ceil(n/cols);w=13.5 if cols<3 else 16
 h=2.15+5.55*nr
 name=rows[0]['name'] if n==1 else (' and '.join(r['name'] for r in rows) if n==2 else 'Compound structures')
 scope=ctx.remarks.get('01',f"{n} compound{'s' if n!=1 else ''}")
 fig=frame('01',name,scope+'    ·    Parent structures and SwissADME predictions',w,h)
 for i,r in enumerate(rows):
  ix=i%cols
  x=.04+ix*.92/cols;span=.92/cols
  y=h-1.44-(i//cols)*5.55
  if ix:fig.add_artist(Line2D([x,x],[(y-4.95)/h,(y+.18)/h],transform=fig.transFigure,color=GRID,lw=1))
  if not ix and i:fig.add_artist(Line2D([.04,.96],[(y+.37)/h]*2,transform=fig.transFigure,color=GRID,lw=1))
  cx=x+span/2
  def text(ypos,msg,sz,co=INK,weight='normal'):
   fig.text(cx,ypos/h,msg,fontsize=labelsize(msg,sz,span*w-.35,weight=='bold'),weight=weight,color=co,va='center',ha='center',parse_math=False)
  text(y,r['name'],17,INK,'bold')
  role='Study' if r['role']=='study' else 'Reference'
  src='CID '+str(r['cid']) if r.get('cid') else ('Local SMILES' if r.get('parent_smiles') else 'No structure')
  text(y-.36,role+'    ·    '+r['compound']+'    ·    '+src,12.5,TEAL if role=='Study' else PURPLE,'bold')
  if r.get('parent_smiles'):
   mol=Chem.MolFromSmiles(r['parent_smiles'])
   if mol is None:raise ValueError('Invalid structure for '+r['compound'])
   draw(fig.add_axes([x+.01,(y-3.47)/h,span-.02,2.95/h]),r,min(830,int((span*w-.30)*96)))
   form=rdMolDescriptors.CalcMolFormula(mol).translate(str.maketrans('0123456789','₀₁₂₃₄₅₆₇₈₉'))
   text(y-3.73,f"{form}      ·      {Descriptors.MolWt(mol):.2f} g/mol",14,INK,'bold')
  else:
   text(y-2.1,'Structure unavailable',13,MUTED)
  if r.get('adme_status')=='matched':
   for j,(label,k) in enumerate([('GI absorption','GI absorption'),('BBB permeant','BBB permeant'),('Lipinski violations','Lipinski #violations'),('PAINS alerts','PAINS #alerts')]):
    xp=x+(j+.5)*span/4
    for v,line,sz,co in [(label,4.35,11,MUTED),(r.get(k) or '—',4.71,13,INK)]:
     fig.text(xp,(y-line)/h,v,color=co,ha='center',va='center',fontsize=labelsize(v,sz,w*span/4-.12))
  else:text(y-4.52,'SwissADME    ·    '+str(r.get('adme_status') or 'not supplied').replace('_',' '),11,MUTED)
 if not all(r.get('parent_smiles') for r in rows):ctx.remarks['01']=(ctx.remarks.get('01','')+' Partial structures. Some compounds have no structure input.').strip()
 note='Formula and molar mass refer to the standardized parent. SwissADME values are predictions.'
 if any(str(x.get('stereo_difference'))=='1' for x in rows):note+=' Check stereochemistry before using 3D coordinates.'
 finish(fig,'Fig01_Structures',note)
