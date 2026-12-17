import unittest,tempfile,subprocess,sys,json
from pathlib import Path
S=Path(__file__).resolve().parents[1]/'workflow/scripts/python'
class Tests(unittest.TestCase):
 def test_modules(self):
  with tempfile.TemporaryDirectory() as d:
   p=Path(d)
   def put(n,s): (p/n).write_text(s); return str(p/n)
   r=put('r.fa','>a\nACGTACGT\n>b\nACGT\n'); q=put('q.fa','>x\nACGT\n>y\nACGT\n'); g=put('r.gff','a\tx\tgene\t1\t4\t.\t+\t.\tID=g;Name=G\n'); paf=put('a.paf','x\t4\t0\t4\t-\ta\t8\t0\t4\t4\t4\t60\ny\t4\t0\t4\t+\tb\t4\t0\t4\t4\t4\t60\n')
   subprocess.run([sys.executable,str(S/'viral_reference_report.py'),'--reference',r,'--query',q,'--gff',g,'--paf',paf,'--outdir',str(p/'report')],check=True)
   self.assertTrue((p/'report/alignment_dotplot.pdf').exists()); self.assertIn('1 gene features were fully covered',(p/'report/reference_report.html').read_text())
   h=put('h.fa','>a\nACGT\n'); gt=put('h.gtf','a\tx\texon\t1\t4\t.\t+\t.\tgene_id "h";\n'); reg=put('reg.json',json.dumps({'human':{'fasta':h,'gtf':gt},'viruses':{'V':{'fasta':r,'gff':g}}}))
   subprocess.run([sys.executable,str(S/'prepare_combined_reference.py'),'--registry',reg,'--outdir',str(p/'combined')],check=True)
   self.assertIn('>V__b',(p/'combined/combined.fa').read_text()); self.assertTrue((p/'combined/V.gff3').read_text().startswith('##gff-version 3\nV__a'))
if __name__=='__main__': unittest.main()
