import unittest
import numpy as np
from scipy import sparse
from pathlib import Path
from science_model import Model,read_model,DEFAULT_SHA
from phase5_environment import template,exchange_catalog,objective,apply_profile,close_knockouts,uptake_edit,profile_sha
from phase5_flux import pfba,weighted_fva,linear_moma,compare_fluxes,verify_flux
from phase5_milp import loopless,room,candidate_list,gapfill
from phase5_sampling import sparse_sampling,achr_sampling,compare_distributions

def toy():
    # Source -> A -> B -> sink, reverse-cycle reaction and optional alternative route.
    return Model(Path("toy.xml"),"sha",["A","B"],["source","forward","reverse","sink","alternative"],{},
        {"A":{"name":"glucose","compartment":"e","formula":"C","charge":"0"},"B":{"name":"B","compartment":"c","formula":"C","charge":"0"}},
        sparse.csr_matrix([[1,-1,1,0,-1],[0,1,-1,-1,1]],dtype=float),
        np.zeros(5),np.array([10.,10.,10.,10.,10.]),{"forward":("and",(("gene","g1"),("gene","g2")))},
        {"g1":"g1","g2":"g2"},np.array([True,False,False,True,False]))
def test_solver():
    # Prefer native GLPK whenever installed, regardless of SciPy version.
    try:
        import optlang.glpk_interface
        return "GLPK"
    except ImportError:
        try:from scipy.optimize import milp
        except ImportError:raise unittest.SkipTest("No MILP engine available for toy test.")
        return "SCIPY_TEST"

class SolverSelection(unittest.TestCase):
    def test_cobra_configuration_restored_including_nested_scope(self):
        from types import SimpleNamespace
        from unittest.mock import patch
        from phase5_sampling import cobra_solver
        import sys
        configuration=SimpleNamespace(solver="gurobi")
        fake=SimpleNamespace(Configuration=lambda:configuration)
        with patch.dict(sys.modules,{"cobra":fake}):
            with cobra_solver("GLPK"):
                self.assertEqual(configuration.solver,"glpk")
                with cobra_solver("GLPK"):
                    self.assertEqual(configuration.solver,"glpk")
                self.assertEqual(configuration.solver,"glpk")
            self.assertEqual(configuration.solver,"gurobi")
            with self.assertRaisesRegex(RuntimeError,"test error"):
                with cobra_solver("GLPK"):
                    raise RuntimeError("test error")
            self.assertEqual(configuration.solver,"gurobi")

    def test_cobra_model_constructs_with_requested_solver(self):
        from types import SimpleNamespace
        from unittest.mock import patch
        from phase5_sampling import cobra_model
        import sys
        configuration=SimpleNamespace(solver="gurobi")
        def construct(name):
            self.assertEqual(configuration.solver,"glpk")
            return SimpleNamespace(add_reactions=lambda reactions:None)
        fake=SimpleNamespace(Configuration=lambda:configuration,Model=construct)
        with patch.dict(sys.modules,{"cobra":fake}):
            m=toy();zero=np.zeros_like(m.lb)
            _,idx=cobra_model(m,zero,zero,"GLPK",only_active=True)
            self.assertEqual(len(idx),0)
        self.assertEqual(configuration.solver,"gurobi")

class Environment(unittest.TestCase):
    def test_external_catalog_sign_and_compartment(self):
        m=toy();df=exchange_catalog(m)
        self.assertEqual(df.set_index("reaction_id").loc["source","uptake_direction"],"positive")
        self.assertTrue(df.set_index("reaction_id").loc["source","is_external_exchange"])
        self.assertFalse(df.set_index("reaction_id").loc["sink","is_external_exchange"])
    def test_profile_tightening_no_mutation(self):
        m=toy();p=template();p["exchange_bounds"]={"source":[None,4.]};p["reaction_bounds"]={"forward":[0,3]}
        a,b,rows,cfg=apply_profile(m,m.lb,m.ub,p)
        self.assertEqual(b[0],4);self.assertEqual(b[1],3);self.assertEqual(m.ub[0],10)
        self.assertEqual(len(rows),2);self.assertEqual(profile_sha(cfg),profile_sha(cfg.copy()))
    def test_unlisted_uptake(self):
        m=toy();p=template();p["close_unlisted_uptake"]=True
        _,u,_,_=apply_profile(m,m.lb,m.ub,p)
        self.assertEqual(u[0],0);self.assertEqual(u[3],10)
    def test_mandatory_override_and_widen(self):
        m=toy();m.lb[0]=.01
        p=template();p["exchange_bounds"]={"source":[0,0]}
        with self.assertRaises(ValueError):apply_profile(m,m.lb,m.ub,p)
        p["allow_exchange_widening"]=True;p["allow_mandatory_override"]=True
        a,b,rows,_=apply_profile(m,m.lb,m.ub,p);self.assertEqual(a[0],0);self.assertEqual(b[0],0);self.assertTrue(rows.mandatory_override.iloc[0])
    def test_cannot_reopen_closed_or_widen_internal(self):
        m=toy();m.ub[0]=0;p=template();p["allow_exchange_widening"]=True;p["exchange_bounds"]={"source":[0,5]}
        with self.assertRaises(ValueError):apply_profile(m,m.lb,m.ub,p)
        p=template();p["reaction_bounds"]={"forward":[0,20]}
        with self.assertRaises(ValueError):apply_profile(m,m.lb,m.ub,p)
    def test_ko_gpr_and_objectives(self):
        m=toy();l,u,ids,g=close_knockouts(m,m.lb,m.ub,["g2"],[])
        self.assertEqual(ids,["forward"]);self.assertEqual(u[1],0)
        np.testing.assert_array_equal(objective(m,{"sink":2,"source":-1},"max"),[-1,0,0,2,0])
        with self.assertRaises(ValueError):objective(m,{},"max")
    def test_uptake_convenience(self):
        m=toy();cfg=uptake_edit(m,template(),"source",3,m.lb,m.ub)
        self.assertEqual(cfg["exchange_bounds"]["source"],[0,3])
class Flux(unittest.TestCase):
    def test_pfba_optimal_and_absolute(self):
        m=toy();c=objective(m,{"sink":1},"max")
        x,meta=pfba(m,m.lb,m.ub,c,"max")
        self.assertAlmostEqual(meta["achieved_objective"],10);self.assertAlmostEqual(meta["total_absolute_flux"],30)
        self.assertAlmostEqual(x[2],0);self.assertTrue(verify_flux(m,m.lb,m.ub,x))
    def test_signed_minimum_retention(self):
        m=toy();c=objective(m,{"sink":-1},"min")
        x,meta=pfba(m,m.lb,m.ub,c,"min",.5)
        self.assertAlmostEqual(c@x,-5)
    def test_weighted_fva(self):
        m=toy();c=objective(m,{"sink":1},"max")
        d,meta=weighted_fva(m,m.lb,m.ub,c,"max",["sink"],.6)
        self.assertAlmostEqual(d.minimum.iloc[0],6);self.assertAlmostEqual(d.maximum.iloc[0],10)
    def test_linear_moma(self):
        m=toy();c=objective(m,{"sink":1},"max")
        ref=np.array([10.,10.,0,10.,0]);l,u,_,_=close_knockouts(m,m.lb,m.ub,reactions=["forward"])
        x,meta=linear_moma(m,l,u,ref,c)
        self.assertAlmostEqual(meta["absolute_adjustment"],20);self.assertEqual(x[1],0)
        self.assertTrue(verify_flux(m,l,u,x))
    def test_comparison(self):
        m=toy();c=objective(m,{"sink":1},"max")
        a=np.array([1.,1,0,1,0]);b=np.array([2.,0,0,2,2])
        d,meta=compare_fluxes(m,a,b,c)
        self.assertEqual(meta["scenario_objective"],2);self.assertEqual(meta["changed_fluxes"],4)
    def test_sparse_sampling_reproducible_and_feasible(self):
        m=toy();c=objective(m,{"sink":1},"max")
        args=dict(count=10,warmup=12,burn=10,thin=2,seed=77,seconds=5)
        a,meta=sparse_sampling(m,m.lb,m.ub,c,"max",.5,**args)
        b,_=sparse_sampling(m,m.lb,m.ub,c,"max",.5,**args)
        np.testing.assert_allclose(a,b);self.assertEqual(a.shape,(10,5));self.assertTrue(np.all(a[:,3]>=5-1e-6))
        self.assertGreater(meta["accepted_moves"],0)
    def test_compare_distributions(self):
        m=toy();a=np.zeros((3,5));b=np.ones((3,5))
        d,meta=compare_distributions(m,a,b)
        self.assertTrue(np.allclose(d.mean_difference,1));self.assertEqual(meta["reference_draws"],3)
    def test_optional_cobra_achr(self):
        try:import cobra
        except ImportError:self.skipTest("COBRApy unavailable in development environment.")
        m=toy();c=objective(m,{"sink":1},"max")
        config=cobra.Configuration();previous=config.solver
        try:
            if "gurobi" in cobra.util.solver.solvers:config.solver="gurobi"
            initial=config.solver
            draws,meta=achr_sampling(m,m.lb,m.ub,c,"max",.5,count=10,burn=2,thin=2,seed=11,seconds=10,solver="GLPK")
            self.assertIs(config.solver,initial)
        finally:config.solver=previous
        self.assertEqual(draws.shape,(10,5));self.assertTrue(np.all(draws[:,3]>=5-1e-6))
    def test_loopless_cycle_certificate(self):
        m=toy();c=objective(m,{"reverse":1},"max")
        x,cert,meta=loopless(m,m.lb,m.ub,c,"max",test_solver())
        self.assertEqual(meta["status"],"optimal");self.assertAlmostEqual(x[2],0)
        self.assertTrue(meta["certificate_verified"]);self.assertEqual(len(cert),2)
    def test_loopless_forward_objective(self):
        m=toy();c=objective(m,{"sink":1},"max")
        x,cert,meta=loopless(m,m.lb,m.ub,c,"max",test_solver())
        self.assertAlmostEqual(x[3],10);self.assertAlmostEqual(x[2],0)
    def test_room_ko(self):
        m=toy();ref=np.array([10.,10.,0,10.,0]);c=objective(m,{"sink":1},"max")
        l,u,_,_=close_knockouts(m,m.lb,m.ub,reactions=["forward"])
        x,detail,meta=room(m,l,u,ref,c,test_solver(),delta=0,epsilon=.001)
        self.assertEqual(meta["status"],"optimal");self.assertEqual(x[1],0);self.assertTrue(verify_flux(m,l,u,x))
        self.assertEqual(meta["changed_reactions"],int(detail.room_changed.sum()))
    def test_gapfill_and_exclusions(self):
        m=toy();c=objective(m,{"sink":1},"max")
        dl=m.lb.copy();du=m.ub.copy();du[4]=0;lo,hi,ko,_=close_knockouts(m,dl,du,reactions=["forward"])
        d=candidate_list(m,dl,du,lo,hi,c,ko)
        self.assertEqual(list(d.reaction_id),["alternative"])
        x,table,meta=gapfill(m,lo,hi,dl,du,c,"max",5,["alternative"],ko,test_solver())
        self.assertEqual(meta["selected_reactions"],["alternative"]);self.assertGreaterEqual(x[3],5-1e-6)
        self.assertEqual(hi[4],0)
        with self.assertRaises(ValueError):gapfill(m,lo,hi,dl,du,c,"max",5,["forward"],ko,test_solver())
    def test_actual_model_exchange_ids(self):
        path=Path(__file__).resolve().parents[1]/"model"/"Human-GEM-1.12.0.xml"
        m=read_model(path,DEFAULT_SHA);d=exchange_catalog(m).set_index("reaction_id")
        for rid in ("MAR09034","MAR09048"):
            self.assertTrue(d.loc[rid,"is_external_exchange"]);self.assertEqual(d.loc[rid,"uptake_direction"],"negative")
        self.assertEqual(len(m.reactions),13070)
    def test_gui_import(self):
        try:import nicegui
        except ImportError:self.skipTest("NiceGUI not installed in development environment.")
        from gui.phase5 import MODES
        self.assertEqual(len(MODES),11)
