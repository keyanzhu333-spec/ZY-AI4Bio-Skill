"""Shared white-background publication theme. Output is scoped to one run."""
import os,sys,csv,json,math
from pathlib import Path
from contextvars import ContextVar
active=ContextVar('active_gallery')
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.font_manager import FontProperties
from matplotlib.textpath import TextPath
INK='#192B40'
MUTED='#50637B'
GRID='#DCE4EB'
PURPLE='#895BA6'
CORAL='#ED946F'
TEAL='#24877F'
BLUE='#3D6094'
available={f.name for f in mpl.font_manager.fontManager.ttflist}
fonts=['DejaVu Sans']+[f for f in ('Microsoft YaHei','SimHei','Noto Sans CJK SC','PingFang SC','WenQuanYi Zen Hei') if f in available][:1]
style={'font.family':fonts,'font.size':12,'text.color':INK,
 'axes.labelcolor':INK,'axes.edgecolor':MUTED,'axes.labelsize':12,
 'axes.titlecolor':INK,'xtick.color':MUTED,'ytick.color':MUTED,
 'xtick.labelsize':11,'ytick.labelsize':11,'axes.unicode_minus':False,
 'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'netpharm-gallery',
 'figure.facecolor':'white','savefig.facecolor':'white','axes.facecolor':'white',
 'axes.spines.top':False,'axes.spines.right':False,'axes.axisbelow':True,
 'mathtext.default':'regular','mathtext.fontset':'dejavusans','legend.frameon':False}
def read(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def degree_color(d,maximum=9):
 idx=round(8*(float(d)-1)/max(1,float(maximum)-1))
 return ['#F3DE74','#BDD974','#85C798','#56B8AD','#299995','#367F99','#4B659C','#68529A','#713B8C'][max(0,min(8,idx))] if float(d)>0 else '#DFE5EC'
def labelsize(msg,maxsize,width,bold=False):
 from matplotlib.backends.backend_agg import RendererAgg
 prop=FontProperties(family=fonts,weight='bold' if bold else 'normal',size=maxsize)
 renderer=RendererAgg(4,4,72)
 l=max([renderer.get_text_width_height_descent(line,prop,False)[0] for line in str(msg).splitlines()] or [1])
 return min(maxsize,maxsize*width*71/max(1,l))
def frame(code,title,subtitle,w=14,h=9):
 fig=plt.figure(figsize=(w,h))
 def hr(y):fig.add_artist(Line2D([.04,.96],[y,y],transform=fig.transFigure,lw=.85,color=GRID))
 fig.text(.04,1-.38/h,str(code).zfill(2),fontsize=19,color=PURPLE,weight='bold',va='center')
 x=.04+.72/w
 fig.add_artist(Line2D([x-.20/w,x-.20/w],[1-.20/h,1-.56/h],transform=fig.transFigure,lw=1.3,color='#C8B8DA'))
 ctx=active.get()
 project=ctx.brand
 fig.text(x,1-.38/h,title,fontsize=labelsize(title,21,.65*w-.78,True),weight='bold',va='center')
 fig.text(.96,1-.38/h,project,fontsize=labelsize(project,11,.257*w,True),weight='bold',color=TEAL,va='center',ha='right',parse_math=False)
 fig.text(.04,1-.80/h,subtitle,fontsize=labelsize(subtitle,12.6,.908*w),color=MUTED,va='center')
 hr(1-1.06/h);hr(.54/h)
 return fig
def finish(fig,stem,footnote):
 OUT=active.get().dest
 w,h=fig.get_size_inches()
 fig.text(.04,.274/h,footnote,color=MUTED,fontsize=labelsize(footnote,12.0 if stem.startswith("Fig08") else 10.6,.90*w),va='center')
 for ax in fig.axes:
  for obj in ax.collections:obj.set_rasterized(False)
  if getattr(ax,'_colorbar',None) and ax._colorbar.solids is not None:
   ax._colorbar.solids.set_edgecolor('face')
 for ext in ('pdf','png','svg'):
  fig.savefig(OUT/(stem+'.'+ext),dpi=300)
 print(stem,flush=True)
 plt.close(fig)
