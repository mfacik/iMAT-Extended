import json,tempfile,unittest
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from native_milp import Problem
from phase8_validation import *
from phase8_benchmark import write_problem,read_problem,benchmark
from phase9_release import inventory,verify_archive,check_release,hash_file
from phase3_fixture import fixture
from test_phase5_simulation import toy
from test_science_model import toy as simple_toy

class Scientific(unittest.TestCase):
    def test_gimme_weighted_penalty(self):
        m=toy();c=np.array([0.,0,0,1,0]);s=np.array([5.,0,5,5,5])
        d,meta=gimme_like(m,m.lb,m.ub,s,2,c,.8)
        self.assertEqual(meta["status"],"optimal");self.assertAlmostEqual(meta["achieved_objective"],8)
        self.assertAlmostEqual(meta["weighted_penalty"],0);self.assertAlmostEqual(d.loc[d.reaction_id=="forward","flux"].iloc[0],0,places=6)
        self.assertTrue(verify_flux(m,m.lb,m.ub,d.flux.to_numpy()))
        self.assertEqual(meta["penalty_lock"],"exact")
        self.assertEqual(float(d.loc[d.reaction_id=="forward","flux"].iloc[0]),0.)
        self.assertFalse(bool(d.loc[d.reaction_id=="forward","active"].iloc[0]))
    def test_gimme_positive_minimum_preserved(self):
        m=toy();c=np.array([0.,0,0,1,0]);s=np.array([5.,0,5,5,5])
        hi=m.ub.copy();hi[4]=0.
        d,meta=gimme_like(m,m.lb,hi,s,2,c,.8)
        self.assertEqual(meta["status"],"optimal")
        self.assertAlmostEqual(meta["weighted_penalty"],16.)
        self.assertAlmostEqual(meta["minimum_penalty"],16.)
        self.assertAlmostEqual(meta["achieved_objective"],8.)
        self.assertTrue(verify_flux(m,m.lb,hi,d.flux.to_numpy()))
        self.assertEqual(meta["zero_penalty_fixed_reactions"],0)
    def test_external_mask_comparison(self):
        m=toy();a=np.array([1,1,0,1,0]);f=pd.DataFrame({"method":"FASTCORE","version":"fixture","sample_id":"S1","model_sha256":m.sha,"reaction_id":m.reactions,"active":[1,0,0,1,1]})
        d,v=compare_masks(m,a,f,sample="S1",objective=np.array([0.,0,0,1,0]))
        self.assertEqual(list(d.fba_status),["optimal","optimal"]);self.assertAlmostEqual(d.objective_value.iloc[1],10)
        self.assertAlmostEqual(d.jaccard_to_iMAT.iloc[1],.5)
        with self.assertRaises(ValueError):compare_masks(m,a,f.iloc[:-1],sample="S1",objective=np.ones(5))
    def test_binary_metrics_unknown(self):
        d=binary_metrics([1,0,1,0],[1,0,-1,1])
        self.assertEqual(d["evaluable"],3);self.assertEqual(d["unknown"],1);self.assertAlmostEqual(d["coverage"],.75)
        self.assertAlmostEqual(d["balanced_accuracy"],.75)
    def test_gene_essentiality(self):
        m=simple_toy();f=pd.DataFrame({"gene_id":["g1","unknown"],"expected_essential":[1,0],"source":["fixture","fixture"],"version":["1","1"]})
        d,s=essentiality(m,m.lb,m.ub,f,"out",.1)
        self.assertEqual(list(d.predicted_essential),[1,-1]);self.assertEqual(s["tp"],1);self.assertEqual(s["unknown"],1)
    def test_task_validation(self):
        m=simple_toy();suite={"source":"synthetic","version":"1","tasks":[{"id":"good","required_fluxes":[{"reaction":"out","direction":"forward","minimum":1}]},{"id":"bad","required_fluxes":[{"reaction":"blocked","direction":"forward","minimum":1}]}],"expected":{"good":1,"bad":0}}
        d,s=validate_tasks(m,m.lb,m.ub,suite)
        self.assertEqual(list(d.predicted),[1,0]);self.assertEqual(s["accuracy"],1.)
    def test_serialized_problem(self):
        p=Problem(sparse.csr_matrix([[1,1]]),np.zeros(2),np.ones(2),np.array([1.]),np.array([1.]),("binary","binary"),("a","b"),np.ones(2))
        with tempfile.TemporaryDirectory() as t:
            f=Path(t)/"p.npz";write_problem(p,f);q=read_problem(f)
            self.assertEqual((q.A!=p.A).nnz,0);self.assertEqual(q.names,p.names);q.validate(np.array([1.,0.]),1.)
    def test_real_toy_solver_benchmark(self):
        try:
            import optlang.glpk_interface
            from troppo.methods.reconstruction.imat import IMAT
        except ImportError:self.skipTest("Pinned native GLPK/TROPPO not available in development.")
        with tempfile.TemporaryDirectory() as t:
            p=Path(t);d=benchmark({"scope":"toy","solvers":["GLPK"],"repeats":1,"seconds":60},p)
            self.assertEqual(d[0]["status"],"optimal",str(d));self.assertTrue(d[0]["original_rows_verified"])
    def test_actual_model_qc_worker(self):
        from phase8_worker import execute
        with tempfile.TemporaryDirectory() as t:
            p=Path(t);r=fixture(p)["path"];model=Path(__file__).resolve().parents[1]/"model"/"Human-GEM-1.12.0.xml"
            out=p/"output"
            execute({"mode":"model_qc","run_path":str(r),"model_path":str(model),"reference":True,"sample":"","seconds":30},out)
            d=json.loads((out/"result.json").read_text());self.assertEqual(d["model_sha256"],"53a74c4495ca4af1334ce67b74cc09fc1ab30c7648eef561f478cac2363f13ab")
            self.assertEqual(d["result"]["reactions"],13070)

class Release(unittest.TestCase):
    def test_dependency_inventory(self):
        d=inventory();self.assertTrue(d["model_verified"]);self.assertEqual(len(d["solvers"]),6)
        self.assertTrue(all(s["readiness"]=="not_tested" for s in d["solvers"]))
    def test_release_metadata_only(self):
        self.assertTrue(check_release(fetch=lambda:{"tag_name":"v0.9.0"})["update_available"])
        self.assertFalse(check_release(fetch=lambda:{"tag_name":"v0.8.0"})["update_available"])
        with self.assertRaises(ValueError):check_release(fetch=lambda:{"tag_name":"not-version"})
    def test_archive_verification(self):
        with tempfile.TemporaryDirectory() as t:
            f=Path(t)/"a.zip";f.write_bytes(b"fixture");h=hash_file(f)
            self.assertTrue(verify_archive(f,h)["matches"]);self.assertFalse(verify_archive(f,"0"*64)["matches"])
    def test_source_release_filter(self):
        from release_support.build_source_release import allowed
        self.assertTrue(allowed("imat-tool/gui/app.py"));self.assertTrue(allowed("imat-tool/model/Human-GEM-1.12.0.xml"))
        for p in ["imat-tool/results/out.tsv","imat-tool/.venv/python.py","imat-tool/gurobi.lic","imat-tool/model/other.xml","other/project.py"]:
            self.assertFalse(allowed(p))
    def test_build_committed_source_release(self):
        import shutil,subprocess,zipfile
        from release_support.build_source_release import build
        if not shutil.which("git"):self.skipTest("Git CLI not installed.")
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);repo=root/"repo";repo.mkdir()
            def git(*a):subprocess.run(["git","-C",str(repo),*a],check=True,capture_output=True)
            git("init");git("config","user.name","Fixture");git("config","user.email","test@example.invalid")
            app=repo/"imat-tool";(app/"model").mkdir(parents=True);(app/"third_party_licenses").mkdir()
            model=Path(__file__).resolve().parents[1]/"model"/"Human-GEM-1.12.0.xml"
            shutil.copyfile(model,app/"model"/model.name)
            (repo/"LICENSE").write_text("Synthetic fixture license record")
            (app/"third_party_licenses"/"NOTICE.md").write_text("Synthetic fixture notice")
            (app/"README.md").write_text("Fixture")
            (app/"gurobi.lic").write_text("SYNTHETIC TEST ONLY")
            git("add",".");git("commit","-m","fixture")
            archive=root/"source.zip";report=build(repo,archive)
            with zipfile.ZipFile(archive) as z:
                self.assertIn("SOURCE_MANIFEST.json",z.namelist())
                self.assertNotIn("imat-tool/gurobi.lic",z.namelist())
            self.assertEqual(report["sha256"],hash_file(archive))
    def test_gui_import(self):
        try:import nicegui
        except ImportError:self.skipTest("NiceGUI absent in development.")
        from gui.phase89 import MODES
        self.assertIn("solver_benchmark",MODES)
