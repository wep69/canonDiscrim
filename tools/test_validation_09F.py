"""Test the orchestrator, not R or statistical routines."""
import unittest, tempfile, os, sys, pathlib, importlib.util
from run_validation_09F import stages, execute
class Runner(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(); self.out=pathlib.Path(self.tmp.name)
    def tearDown(self): self.tmp.cleanup()
    def step(self,code,marker=None,depends=(),timeout=2):
        return dict(id='test',cmd=[sys.executable,'-c',code],cwd=str(self.out),depends=list(depends),timeout=timeout,marker=marker)
    def runstep(self,s,status=None): return execute(s,os.environ.copy(),self.out,status or {})[0]
    def test_completed(self): self.assertEqual(self.runstep(self.step('print("OK")','OK')),'completed')
    def test_nonzero(self): self.assertEqual(self.runstep(self.step('raise SystemExit(2)')),'failed')
    def test_missing_marker(self): self.assertEqual(self.runstep(self.step('print("not OK")','OK')),'failed')
    def test_blocked(self): self.assertEqual(self.runstep(self.step('raise SystemExit(0)',depends=['previous']),{'previous':'failed'}),'blocked')
    def test_timeout(self): self.assertEqual(self.runstep(self.step('import time; time.sleep(2)',timeout=.05)),'timeout')
    def test_missing_executable(self):
        s=self.step('pass');s['cmd']=[str(self.out/'no_such_executable')];self.assertEqual(self.runstep(s),'unavailable')
    def test_profiles(self):
        args=('R','Rscript',self.out/'source',self.out,self.out/'library',100)
        for profile,expected in [('static',5),('smoke',13),('full',21)]:
            plan=stages(profile,*args);self.assertEqual(len(plan),expected)
            seen=set()
            for s in plan:
                self.assertTrue(set(s['depends'])<=seen);self.assertNotIn(s['id'],seen);seen.add(s['id'])
        full=stages('full',*args);ids=[s['id'] for s in full];self.assertLess(ids.index('build'),ids.index('vignettes'));self.assertLess(ids.index('build'),ids.index('check'))
if __name__=='__main__': unittest.main()
