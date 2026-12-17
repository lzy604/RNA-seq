#!/usr/bin/env python3
"""Build combined FASTA and separate host GTF / per-virus GFF3. JSON registry."""
import argparse,json,re,hashlib,shutil,tempfile
from pathlib import Path

def digest(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()

def build(reg,out):
    sources=[('human',reg['human'])]+list(reg.get('viruses',{}).items()); seen=set(); manifest={}; mapping=[]
    with (out/'combined.fa').open('w') as dest:
        for key,entry in sources:
            if not re.fullmatch(r'[A-Za-z0-9_-]+',key) or key=='human' and entry is not reg['human']: raise ValueError('Invalid source key')
            ids={}; lengths={}; old=None; fasta=Path(entry['fasta']); ann=Path(entry['gtf' if key=='human' else 'gff'])
            with fasta.open() as f:
                for line in f:
                    if line.startswith('>'):
                        old=line[1:].split()[0]; new=old if key=='human' else key+'__'+old
                        if old in ids or new in seen: raise ValueError('Duplicate contig '+new)
                        ids[old]=new; seen.add(new); lengths[old]=0; dest.write('>'+new+'\n')
                    elif line.strip():
                        seq=line.strip().upper()
                        if old is None or not re.fullmatch('[ACGTRYSWKMBDHVN]+',seq): raise ValueError('Invalid FASTA sequence')
                        lengths[old]+=len(seq); dest.write(seq+'\n')
            if not lengths or min(lengths.values())==0: raise ValueError('Empty FASTA contig')
            target=out/('human.gtf' if key=='human' else key+'.gff3'); count=0
            with ann.open() as f,target.open('w') as g:
                if key!='human': g.write('##gff-version 3\n')
                for line in f:
                    if line.startswith('##FASTA'): break
                    if line.startswith('#') or not line.strip(): continue
                    cols=line.rstrip('\n').split('\t')
                    if len(cols)!=9: raise ValueError('Invalid annotation row')
                    n=cols[0]; start,end=map(int,cols[3:5])
                    if n not in ids or not 1<=start<=end<=lengths[n]: raise ValueError('Annotation coordinate mismatch: '+line)
                    cols[0]=ids[n]; g.write('\t'.join(cols)+'\n'); count+=1
            if not count: raise ValueError('Empty annotation '+key)
            mapping.extend((key,n,ids[n],lengths[n]) for n in ids)
            manifest[key]={'fasta':str(fasta),'fasta_sha256':digest(fasta),'annotation':str(ann),'annotation_sha256':digest(ann),'features':count,'metadata':entry}
    (out/'contig_map.tsv').write_text('source\toriginal_id\tcombined_id\tlength\n'+''.join('\t'.join(map(str,x))+'\n' for x in mapping))
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2))

def main():
    p=argparse.ArgumentParser(); p.add_argument('--registry',required=True,type=Path); p.add_argument('--outdir',required=True,type=Path); a=p.parse_args(); out=a.outdir.resolve(); out.parent.mkdir(parents=True,exist_ok=True)
    if out.exists(): raise FileExistsError(out)
    tmp=Path(tempfile.mkdtemp(prefix='.reference-',dir=out.parent))
    try: build(json.loads(a.registry.read_text()),tmp); tmp.rename(out)
    finally:
        if tmp.exists(): shutil.rmtree(tmp)
if __name__=='__main__': main()
