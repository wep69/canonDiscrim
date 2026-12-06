"""Negative controls for the static validator, executed in temporary copies."""
import json, shutil, subprocess, sys, tempfile, unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]

class StaticValidatorTests(unittest.TestCase):
    def run_case(self, mutate=None, expected=None):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td)/'canonDiscrim'; shutil.copytree(ROOT,root)
            if mutate: mutate(root)
            output=Path(td)/'result.json'
            run=subprocess.run([sys.executable,str(root/'tools/static_validate.py'),'--output',str(output)],capture_output=True,text=True)
            self.assertTrue(output.exists(),run.stderr)
            result=json.loads(output.read_text())
            if expected is None:
                self.assertEqual(run.returncode,0,run.stdout+run.stderr)
                self.assertEqual(result['passed'],result['total'])
            else:
                self.assertEqual(run.returncode,1,run.stdout+run.stderr)
                self.assertIn(expected,result['failed'])
    def test_baseline(self): self.run_case()
    def test_missing_vignette(self):
        self.run_case(lambda r:(r/'vignettes/v15-static-graphics.Rmd').unlink(),'static plot circle integration')
    def test_undefined_export(self):
        def mutate(r):
            with (r/'NAMESPACE').open('a') as f: f.write('\nexport(fake_01c_export)\n')
        self.run_case(mutate,'export defined: fake_01c_export')
    def test_bad_delimiter(self):
        def mutate(r):
            with (r/'tests/testthat/test-01c-mathematical.R').open('a') as f: f.write('\n{\n')
        self.run_case(mutate,'balanced delimiters: tests/testthat/test-01c-mathematical.R')
    def test_missing_alias(self):
        def mutate(r):
            for p in (r/'man').glob('*.Rd'):
                s=p.read_text(); p.write_text(s.replace('\\alias{cda}',''))
        self.run_case(mutate,'export documented: cda')
if __name__=='__main__': unittest.main(verbosity=2)
