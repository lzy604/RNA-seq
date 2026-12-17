import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from io import StringIO
from collections import Counter

def plots(out,r,q,al,genes,cds,features):
    images=[]
    def save(fig,name):
        for ext in ('png','pdf','svg'): fig.savefig(out/f'{name}.{ext}',bbox_inches='tight',dpi=300)
        buf=StringIO(); fig.savefig(buf,format='svg',bbox_inches='tight'); images.append(buf.getvalue().split('<svg',1)[1].join(['<svg',''])); plt.close(fig)
    def offsets(d):
        pos=0; o={}
        for n,s in d.items(): o[n]=pos; pos+=len(s)
        return o,pos
    ro,rl=offsets(r); qo,ql=offsets(q)
    fig,ax=plt.subplots(figsize=(8,5))
    for n,_,qs,qe,st,t,_,ts,te,*rest in al:
        ax.plot([(ro[t]+ts)/1000,(ro[t]+te)/1000],[(qo[n]+(qs if st=='+' else qe))/1000,(qo[n]+(qe if st=='+' else qs))/1000],color='#287d78' if st=='+' else '#d97706',lw=2)
    for x in ro.values(): ax.axvline(x/1000,color='gray',alpha=.3)
    for y in qo.values(): ax.axhline(y/1000,color='gray',alpha=.3)
    ax.set(xlim=(0,rl/1000),ylim=(0,ql/1000),xlabel='Reference cumulative coordinate (kb)',ylabel='Query cumulative coordinate (kb)',title='Alignment blocks (teal: forward; orange: reverse)'); save(fig,'alignment_dotplot')
    fig,axes=plt.subplots(1,2,figsize=(9,4))
    for ax,rows,title in zip(axes,[genes,cds],['Gene features','CDS features']):
        counts=[sum(x[-1]==100 for x in rows),sum(0<x[-1]<100 for x in rows),sum(x[-1]==0 for x in rows)]
        if rows: ax.pie(counts,labels=[f'{n}: {v}' for n,v in zip(['Full','Partial','Uncovered'],counts)],colors=['#287d78','#eab308','#d97706'],wedgeprops={'width':.4})
        else: ax.text(.5,.5,'No features',ha='center')
        ax.set_title(title)
    save(fig,'feature_coverage')
    fig,ax=plt.subplots(figsize=(8,max(3,len(features)*.35)))
    pairs=features.most_common()[::-1]; ax.barh([x[0] for x in pairs],[x[1] for x in pairs],color='#287d78'); ax.set_xlabel('GFF3 feature rows'); save(fig,'annotation_composition')
    return images
