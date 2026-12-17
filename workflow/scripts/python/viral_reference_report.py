#!/usr/bin/env python3
"""Summarize assembly alignment spans, not base-level coverage."""
import argparse, csv, collections, html, json, hashlib
from pathlib import Path
from urllib.parse import unquote
p=argparse.ArgumentParser(description=__doc__)
for k in ('reference','query','gff','paf','outdir'): p.add_argument('--'+k,required=True,type=Path)
p.add_argument('--label',default='Viral assembly comparison')
p.add_argument('--selection',default='Candidate reference; requires experimental read validation.')
a=p.parse_args(); a.outdir.mkdir(parents=True,exist_ok=True)
def fasta(path):
 d={}; name=None
 for line in path.open():
  if line.startswith('>'):
   name=line[1:].split()[0]
   if name in d: raise ValueError('Duplicate FASTA ID: '+name)
   d[name]=''
  elif line.strip():
   if name is None: raise ValueError('Missing FASTA header')
   d[name]+=line.strip().upper()
 if not d or any(not s for s in d.values()): raise ValueError('Empty FASTA')
 return d
r,q=fasta(a.reference),fasta(a.query)
def write(name,header,rows):
 with (a.outdir/name).open('w') as f:
  w=csv.writer(f,delimiter='\t'); w.writerow(header); w.writerows(rows)
def merge(xs):
 out=[]
 for s,e in sorted(xs):
  if out and s<=out[-1][1]: out[-1][1]=max(e,out[-1][1])
  else: out.append([s,e])
 return out
def span(xs): return sum(e-s for s,e in merge(xs))
ri=collections.defaultdict(list); qi=collections.defaultdict(list); al=[]
for line in a.paf.open():
 f=line.rstrip().split('\t');
 if len(f)<12: raise ValueError('Invalid PAF')
 if 'tp:A:S' in f[12:]: continue
 n,ql,qs,qe,st,t,tl,ts,te,m,b,mq=f[:12]; ql,qs,qe,tl,ts,te,m,b,mq=map(int,(ql,qs,qe,tl,ts,te,m,b,mq))
 if st not in ('+','-') or ql!=len(q[n]) or tl!=len(r[t]) or not(0<=qs<qe<=ql and 0<=ts<te<=tl and 0<=m<=b and b>0): raise ValueError('PAF inconsistent with FASTA')
 ri[t].append((ts,te)); qi[n].append((qs,qe)); al.append((n,ql,qs,qe,st,t,tl,ts,te,m,b,mq,100*m/b))
write('alignment_summary.tsv',['query','query_length','query_start','query_end','strand','reference','reference_length','reference_start','reference_end','matches','block_length','mapq','identity_pct'],al)
stats=[]; gaps=[]
for role,d,iv in [('reference',r,ri),('query',q,qi)]:
 for n,s in d.items():
  covered=span(iv[n]); stats.append((role,n,len(s),s.count('N'),covered,100*covered/len(s)))
  if role=='reference':
   pos=0
   for x,y in merge(iv[n])+[[len(s),len(s)]]:
    if x>pos:gaps.append((n,pos,x))
    pos=y
write('genome_stats.tsv',['role','contig','length','N','aligned_span','coverage_pct'],stats)
with (a.outdir/'uncovered_regions.bed').open('w') as f:
 for row in gaps:f.write('\t'.join(map(str,row))+'\n')
features=collections.Counter(); genes=[]; cds=[]
for line in a.gff.open():
 if line.startswith('##FASTA'):break
 if line.startswith('#') or not line.strip():continue
 n,src,typ,s,e,score,strand,phase,attrs=line.rstrip().split('\t'); s,e=int(s)-1,int(e)
 if n not in r or not 0<=s<e<=len(r[n]):raise ValueError('GFF coordinate mismatch: '+line)
 features[typ]+=1
 if typ not in ('gene','CDS'):continue
 at={k:unquote(v) for x in attrs.split(';') if '=' in x for k,v in [x.split('=',1)]}; cov=sum(max(0,min(e,y)-max(s,x)) for x,y in merge(ri[n])); row=(n,s,e,strand,at.get('ID',''),at.get('gene',at.get('Name','')),at.get('locus_tag',''),cov,e-s,100*cov/(e-s)); (genes if typ=='gene' else cds).append(row)
header=['contig','start0','end','strand','id','gene','locus_tag','covered_span','length','coverage_pct']
write('gene_coverage.tsv',header,genes); write('cds_coverage.tsv',header,cds); write('annotation_summary.tsv',['feature','count'],features.most_common())
counts=collections.Counter(x[5] for x in genes if x[5]); write('duplicated_genes.tsv',header,[x for x in genes if counts[x[5]]>1])
def table(h,rows):return '<table><thead><tr>'+''.join('<th>'+html.escape(str(x))+'</th>' for x in h)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+html.escape(f'{x:.2f}' if isinstance(x,float) else str(x))+'</td>' for x in row)+'</tr>' for row in rows)+'</tbody></table>'
def bars(items):
 return ''.join(f'<div class="bar"><span>{html.escape(str(n))}</span><i style="width:{max(0,min(100,v))*.55}%"></i><b>{v:.2f}%</b></div>' for n,v in items)
full=sum(x[-1]==100 for x in genes); zero=sum(x[-1]==0 for x in genes); partial=len(genes)-full-zero
# Per-contig span schematic, normalized to the longest assembly contig.
maxlen=max(map(len,list(r.values())+list(q.values()))); svg=[]
for i,(role,n,length,nn,cov,pct) in enumerate(stats):
 y=25+i*55; svg.append(f'<text x="10" y="{y}" font-size="13">{html.escape(role+": "+n)} ({length:,} bp)</text><rect x="10" y="{y+8}" width="{780*length/maxlen}" height="18" fill="#e5a34b"/>')
 for s,e in merge((ri if role=='reference' else qi)[n]):svg.append(f'<rect x="{10+780*s/maxlen}" y="{y+8}" width="{780*(e-s)/maxlen}" height="18" fill="#287d78"/>')
figure=f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 800 {len(stats)*55+10}">'+''.join(svg)+'</svg>'; (a.outdir/'genome_alignment.svg').write_text(figure)
manifest={'inputs':{k:{'path':str(v),'sha256':hashlib.sha256(v.read_bytes()).hexdigest()} for k,v in [('reference',a.reference),('query',a.query),('gff',a.gff),('paf',a.paf)]},'selection':a.selection,'coverage_definition':'Union of non-secondary PAF alignment spans; includes internal gaps; not biological deletion evidence.'}; (a.outdir/'reference_manifest.json').write_text(json.dumps(manifest,indent=2))
body='<h1>Viral reference validation</h1><p>Assembly comparison and annotation QC</p><h2>Genome comparison</h2>'+figure+'<p>Teal: aligned span; orange: uncovered span. Coordinates follow each input FASTA orientation.</p>'+table(['Role','Contig','Length','N','Aligned span','Coverage %'],stats)+'<h2>Alignment blocks</h2>'+table(['Query','Length','Start','End','Strand','Reference','Length','Start','End','Matches','Block length','MAPQ','Identity %'],al)+'<h2>Gene coverage</h2>'+f'<p>{full} fully covered · {partial} partial · {zero} uncovered loci</p>'+bars([(x[5]+' '+x[6],x[-1]) for x in genes if x[-1]<100])+'<h2>Annotation statistics</h2>'+table(['Feature','Count'],features.most_common())+'<h2>CDS coverage</h2>'+table(header,[x for x in cds if x[-1]<100])+'<h2>Reference selection</h2><p>'+html.escape(a.selection)+'</p><p>Coverage is based on alignment spans, not exact aligned bases. Uncovered loci do not establish biological deletions. Repeated loci and RNA mapping bias require further validation.</p>'
from viral_reference_plots import plots
figures=plots(a.outdir,r,q,al,genes,cds,features)
summary=[]
for role in ('reference','query'):
 subset=[x for x in stats if x[0]==role]; total=sum(x[2] for x in subset); covered=sum(x[4] for x in subset); summary.append(f'{role.capitalize()}: {len(subset)} contigs, {total:,} bp, {100*covered/total:.2f}% alignment-span coverage.')
results=' '.join(summary)+f' {len(al)} non-secondary alignment blocks were retained. {full} gene features were fully covered, {partial} partially covered and {zero} uncovered.'
body='<header><h1>'+html.escape(a.label)+'</h1><p>Reference validation v0.2</p></header><h2>Results</h2><p>'+html.escape(results)+'</p>'+body+ '<h2>Scientific figures</h2>'+''.join(figures)+'<h2>Repeated gene names</h2>'+table(header,[x for x in genes if counts[x[5]]>1])+'<h2>Provenance</h2><pre>'+html.escape(json.dumps(manifest,indent=2))+'</pre>'
(a.outdir/'reference_report.html').write_text('<!doctype html><html lang="en"><meta charset="utf-8"><title>Viral reference QC</title><style>header{background:#e7f2ef;padding:24px;border-radius:12px}pre{white-space:pre-wrap;overflow-wrap:anywhere;font-size:12px}body{font:16px system-ui;max-width:1100px;margin:40px auto;padding:0 20px;color:#233443}h2{border-bottom:1px solid #ddd;padding-top:20px}table{border-collapse:collapse;font-size:12px;display:block;overflow:auto}td,th{padding:8px;border-bottom:1px solid #ddd;text-align:left}svg{width:100%}.bar{display:flex;align-items:center;gap:10px;margin:8px 0}.bar span{width:180px}.bar i{background:#287d78;height:15px}.bar b{font-size:12px}</style>'+body+'</html>')
