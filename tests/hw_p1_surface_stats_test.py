"""Run with the Release quantum_exact_sim executable and generated d5 matrices."""
import csv
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"tools"))
from run_hw_p1 import digest
from summarize_hw_p1 import EXACT, archive, ci, export_raw, paired, read, restore, summarize


class Statistics(unittest.TestCase):
    def point(self, directory, p, n):
        info = dict(code="surface_d5",phase="test",p=p,Tmax=8,path="point",frames=n,
                    limits=[1,16,128],legacy=False)
        folder = directory/info["path"]
        folder.mkdir()
        cmd = [binary, matrices/"hx.txt", matrices/"hz.txt", str(p), str(n), "8", "2026", "0","1","16","128"]
        trace = folder/"test.csv"
        with trace.open("x") as output:
            subprocess.run(cmd, stdout=output, check=True)
        observations = read(trace)
        archive(folder/"test.npz",observations)
        decoded = restore(folder/"test.npz")
        export_raw(decoded, folder/"restored.csv", digest(trace))
        self.assertEqual(trace.read_bytes(), (folder/"restored.csv").read_bytes())
        for field in observations.dtype.names:
            np.testing.assert_array_equal(decoded[field],observations[field])
        hist,obs = [],{}
        summary = summarize(info,directory,decoded,hist,obs)
        return summary,hist,paired(obs)[0],trace

    def test_no_bp_failures_and_zero_errors(self):
        with tempfile.TemporaryDirectory() as tmp:
            summary,hist,pairs,_ = self.point(Path(tmp),1e-8,24)
            self.assertEqual(hist,[])
            self.assertTrue(all(r["both_ok"]==24 for r in pairs))
            for r in summary:
                self.assertEqual(r["LER"],0)
                self.assertEqual(r["hi95"],1-.05**(1/24))
                self.assertEqual(r["p99"],"NA")
                self.assertEqual(r["conditional_mean"],"NA")
                self.assertEqual(r["hit_rate"],"NA")
                if r["method"] in EXACT:
                    self.assertEqual(r["oracle_LER"],0)
                    self.assertGreater(r["oracle_hi95"],0)

    def test_oracle_and_paired_counts(self):
        with tempfile.TemporaryDirectory() as tmp:
            summary,hist,pairs,path = self.point(Path(tmp),.12,2000)
            self.assertTrue(hist)
            with path.open() as f:
                records=list(csv.DictReader(f))
            direct=sum(int(r["wrong"]) for r in records if r["method"]=="QNMS" and r["matched"]=="1")
            self.assertGreater(direct,0)
            for r in summary:
                if r["method"] not in EXACT:
                    continue
                selected=[a for a in records if a["method"]==r["method"] and int(a["L"])==r["L"]]
                misses=sum(int(a["first"])==0 for a in selected)
                hit_wrong=sum(a["wrong"]=="1" and int(a["first"])>0 for a in selected)
                self.assertEqual(r["oracle_errors"],direct+misses)
                self.assertEqual(r["oracle_LER"],(direct+misses)/2000)
                self.assertEqual(r["errors"],direct+misses+hit_wrong)
                self.assertEqual(r["oracle_hi95"],ci(direct+misses,2000)[1])
                self.assertEqual(r["p99"],sorted(int(a["eval"]) for a in selected)[(99*len(selected)-1)//100])
            strict=[r for r in pairs if r["A"]=="SWT-OFF" and r["B"]=="SWT-TRIVIAL"]
            self.assertEqual(len(strict),3)
            self.assertTrue(all(r["A_ok_B_fail"]+r["A_fail_B_ok"]==0 for r in strict))


if __name__=="__main__":
    binary,matrices=map(Path,sys.argv[1:3])
    unittest.main(argv=[sys.argv[0]], verbosity=2)
