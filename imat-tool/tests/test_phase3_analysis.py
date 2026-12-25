import tempfile
import unittest
from pathlib import Path
import numpy as np
from phase3_analysis import load_run,activity,pca,heatmap,volcano,pathway,compare,subsystem_activity
from phase3_fixture import fixture,write

class AnalysisTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup)
        self.entry=fixture(self.temp.name)
        self.r=load_run(self.entry)
    def test_actual_recorded_counts(self):
        self.assertEqual([v["active"] for v in activity(self.r)],[2,1,2,2])
        self.assertEqual(self.r.matrix.shape,(3,4))
    def test_pca_matches_svd(self):
        x=self.r.matrix.to_numpy(dtype=float).T;x-=x.mean(0)
        _,s,_=np.linalg.svd(x,full_matrices=False)
        result=pca(self.r)
        np.testing.assert_allclose(result["variance"],s[:2]**2/(s**2).sum()*100)
        self.assertEqual(len(result["points"]),4)
    def test_constant_pca(self):
        self.r.matrix[:]=1
        self.assertEqual(pca(self.r)["points"],[])
    def test_heatmap_and_subsystem(self):
        d=heatmap(self.r,2,"raw","Pathway X")
        self.assertEqual(d["reactions"],["R1","R2"])
        self.assertEqual(d["values"],[[1,1,0,0],[0,0,1,1]])
        self.assertEqual(len(subsystem_activity(self.r,"Pathway X")),4)
    def test_p_values_preserved(self):
        self.assertEqual(sum(p["significant"] for p in volcano(self.r,"raw")["points"]),2)
        self.assertEqual(sum(p["significant"] for p in volcano(self.r,"bh")["points"]),0)
        d=pathway(self.r)
        self.assertEqual((d["defined"],d["undefined"]),(1,1))
        self.assertEqual(d["rows"][0]["p"],.02)
    def test_compare(self):
        b=load_run(fixture(self.temp.name,"run_002",variant=True))
        d=compare(self.r,b)
        self.assertEqual(d["shared_reactions"],3)
        self.assertEqual(d["rows"][2]["gained"],1)
        self.assertEqual(d["rows"][3]["lost"],1)
        b.case="wrong"
        with self.assertRaisesRegex(ValueError,"matching"):compare(self.r,b)
    def test_incomplete_and_invalid_matrix(self):
        with self.assertRaisesRegex(ValueError,"completed"):load_run(dict(self.entry,complete=False))
        write(self.entry["path"],"reaction_activity_matrix.tsv","reaction_id\tC1\tC2\nR1\t0\t2\n")
        with self.assertRaisesRegex(ValueError,"binary"):load_run(self.entry)
    def test_reject_mismatched_fisher(self):
        f=self.entry["path"]/"statistics/fisher_all_reactions.tsv"
        f.write_text(f.read_text().replace("-1\n","0\n"))
        with self.assertRaisesRegex(ValueError,"disagree"):load_run(self.entry)
    def test_no_source_mutation(self):
        paths=list(self.entry["path"].rglob("*.tsv"))
        old={p:p.read_bytes() for p in paths}
        pca(self.r);heatmap(self.r);pathway(self.r);volcano(self.r)
        self.assertEqual(old,{p:p.read_bytes() for p in paths})
