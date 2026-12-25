import json,tempfile,unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import numpy as np
import pandas as pd
from scipy import sparse
from phase6_omics import *
from phase7_workflows import expand,execute,export_plan
from phase3_fixture import fixture
from test_phase5_simulation import toy

class Biology(unittest.TestCase):
    def test_gpr_operators(self):
        tree=("or",(("and",(("gene","g1"),("gene","g2"))),("gene","g3")))
        values={"g1":2,"g2":5,"g3":4}
        self.assertEqual(evaluate(tree,values)[0],4)
        self.assertEqual(evaluate(tree,values,or_rule="sum")[0],6)
        self.assertTrue(np.isnan(evaluate(tree,{"g1":2,"g3":4})[0]))
        self.assertEqual(evaluate(tree,{"g1":2,"g3":4},missing="available")[0],4)
        self.assertEqual(len(evaluate(tree,values)[1]),5)
    def test_explanation_mapping(self):
        m=toy();f=pd.DataFrame({"gene_id":["g1","g2","unknown"],"value":[2,5,1]})
        d,tree,mapping=explain(m,f,["forward","sink"])
        self.assertEqual(d.min_and_max_or.iloc[0],2)
        self.assertTrue(np.isnan(d.min_and_max_or.iloc[1]))
        self.assertEqual(mapping.model_gene.isna().sum(),1)
    def test_fusion_rank(self):
        m=toy()
        f=pd.DataFrame([["s","g1","transcriptomics",10],["s","g2","transcriptomics",2],["s","g1","proteomics",1],["s","g2","proteomics",20]],columns=["sample_id","gene_id","layer","value"])
        d,raw,unmatched=fuse(m,f,{"transcriptomics":1,"proteomics":1})
        np.testing.assert_allclose(d.rank_fusion,[.75,.75])
        np.testing.assert_allclose(d.rank_disagreement,[.5,.5])
        self.assertAlmostEqual(fused_reaction_scores(m,d,"s")[1],.75)
        with self.assertRaises(ValueError):fuse(m,pd.concat([f,f]),{"transcriptomics":1,"proteomics":1})
    def test_missing_layer_not_zero(self):
        m=toy();f=pd.DataFrame([["s","g1","transcriptomics",10],["s","g2","transcriptomics",2],["s","g1","proteomics",1]],columns=["sample_id","gene_id","layer","value"])
        d,_,_=fuse(m,f,{"transcriptomics":1,"proteomics":1})
        self.assertTrue(d.rank_fusion.isna().all())
    def test_metabolite_concentrations(self):
        d=metabolite_evidence(toy(),pd.DataFrame({"sample_id":["s","s"],"metabolite_id":["A","unknown"],"value":[1,2],"unit":["mM","mM"]}))
        self.assertEqual(list(d.in_model),[True,False])
    def test_flux_metrics(self):
        f=pd.DataFrame({"reaction_id":["source","sink"],"measured":[1,3],"predicted":[2,3],"absolute_tolerance":[.5,.5],"unit":["u","u"]})
        _,d=flux_agreement(toy(),f);self.assertAlmostEqual(d["mae"],.5);self.assertEqual(d["within_tolerance"],1)
    def test_annotations(self):
        f=pd.DataFrame({"model_id":["g1","forward"],"source":["UniProt","Reactome"],"accession":["P1","R1"],"version":["v1","v2"]})
        d=annotations(toy(),f);self.assertEqual(list(d.entity_type),["gene","reaction"])
    def test_equal_donor_weights(self):
        r=SimpleNamespace(matrix=pd.DataFrame({"a":[1],"b":[1],"c":[0]},index=["R"]))
        f=pd.DataFrame({"sample_id":["a","b","c"],"donor_id":["d1","d1","d2"],"tissue":["x","x","x"]})
        d,s=tissue_profiles(r,f,.6);self.assertAlmostEqual(d.donor_mean_activity.iloc[0],.5);self.assertFalse(d.frequency_core.iloc[0]);self.assertEqual(s.donors.iloc[0],2)
    def test_pseudobulk_dense_sparse(self):
        x=np.array([[1,2],[3,4],[5,6]]);obs=pd.DataFrame({"d":["a","a","b"],"c":["T","T","T"]})
        a,b=pseudobulk_array(x,obs,["g1","g2"],"d","c")
        c,d=pseudobulk_array(sparse.csr_matrix(x),obs,["g1","g2"],"d","c")
        pd.testing.assert_frame_equal(a,c);pd.testing.assert_frame_equal(b,d)
        np.testing.assert_array_equal(a.iloc[:,1:].to_numpy(),[[4,5],[6,6]])
        with self.assertRaises(ValueError):pseudobulk_array(x*.1,obs,["g1","g2"],"d","c")
    def test_h5ad_optional(self):
        try:import anndata
        except ImportError:self.skipTest("Optional AnnData not installed.")
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)/"x.h5ad";a=anndata.AnnData(np.array([[1.,2.],[3.,4.]]),obs=pd.DataFrame({"d":["a","a"],"c":["T","T"]},index=["x","y"]),var=pd.DataFrame(index=["g1","g2"]))
            a.write_h5ad(p);d,m=pseudobulk(p,"d","c");np.testing.assert_array_equal(d.iloc[:,1],[4,6])
    def test_gui_import(self):
        try:import nicegui
        except ImportError:self.skipTest("NiceGUI absent in development.")
        from gui.phase67 import CONFIG
        self.assertIn("fusion_imat",CONFIG)

class Workflow(unittest.TestCase):
    def test_expansion(self):
        p={"jobs":[{"name":"test","engine":"phase5","request":{"mode":"pfba"},"grid":{"fraction":[.8,1],"sample":["a","b"]}}]}
        a=expand(p);self.assertEqual(len(a),4);self.assertEqual(a[0]["request"]["fraction"],.8)
        with self.assertRaises(ValueError):expand({"jobs":[{"name":"../escape","engine":"phase5","request":{"mode":"fba"}}]})
    def test_path_guard(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t);run=p/"run";run.mkdir()
            with self.assertRaises(ValueError):execute({},run,p/"m",run/"new")
            self.assertFalse((run/"new").exists())
    def test_native_worker_resume_and_hashes(self):
        # Synthetic recorded run, but real verified Human-GEM and real subprocess.
        with tempfile.TemporaryDirectory() as t:
            p=Path(t);r=fixture(p)["path"]
            m=Path(__file__).resolve().parents[1]/"model"/"Human-GEM-1.12.0.xml"
            evidence=p/"annotation.tsv";evidence.write_text("model_id\tsource\taccession\tversion\nMAR09034\tReactome\tExample\tfixture\n")
            plan={"jobs":[{"name":"annotations","engine":"phase6","request":{"mode":"annotations","input_path":str(evidence),"reference":True},"wall_seconds":60}]}
            out=p/"output"
            rows=execute(plan,r,m,out);self.assertEqual(rows[0]["worker_status"],"completed",(out/"annotations"/"worker.log").read_text())
            self.assertTrue((out/"annotations/database_annotations.tsv").is_file())
            self.assertEqual(execute(plan,r,m,out,resume=True),rows)
            z=export_plan(plan,r,m,p/"portable.zip");self.assertTrue(z.is_file())
            (out/"annotations/database_annotations.tsv").write_text("changed")
            with self.assertRaisesRegex(ValueError,"output changed"):execute(plan,r,m,out,resume=True)
    def test_grid_bounds(self):
        with self.assertRaises(ValueError):expand({"jobs":[{"name":"test","engine":"phase5","request":{"mode":"pfba"},"grid":{"fraction":list(range(12)),"sample":list(range(12))}}]})

    def test_process_profile(self):
        import os
        from phase7_profile import sample
        rss,cpu=sample(os.getpid())
        if rss is None or cpu is None:self.skipTest("Process counters unavailable on this platform.")
        self.assertGreater(rss,0);self.assertGreaterEqual(cpu,0)
