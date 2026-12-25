import unittest
from types import SimpleNamespace
import numpy as np
import pandas as pd
from science_statistics import (bh,consensus,independent,paired,permutation,pathway_overrepresentation,
                                reporter_metabolites,covariate_logistic)

def fixture():
    columns=["c1","c2","c3","c4","a1","a2","a3","a4"]
    groups=pd.Series(["c"]*4+["a"]*4,index=columns)
    frame=pd.DataFrame([[0]*4+[1]*4,[1]*4+[0]*4,[1]*8,[0]*8,[1,0,1,0,1,0,1,0]],index=list("abcde"),columns=columns)
    return SimpleNamespace(matrix=frame,groups=groups,control="c",case="a",control_mask=groups.eq("c").to_numpy(),case_mask=groups.eq("a").to_numpy(),model_identity="sha")
class Statistics(unittest.TestCase):
    def test_bh(self):
        np.testing.assert_allclose(bh([.01,.04,.03,.002]),[.02,.04,.04,.008])
    def test_consensus(self):
        d=consensus(fixture()).set_index("reaction_id")
        self.assertEqual(d.loc["a","category"],"case_associated")
        self.assertEqual(d.loc["c","category"],"shared_core")
    def test_independent(self):
        d=independent(fixture()).set_index("reaction_id")
        self.assertAlmostEqual(d.loc["a","p_value"],2/70)
        self.assertEqual(d.loc["a","difference"],1)
        self.assertGreater(d.loc["a","difference_ci95_low"],0)
        self.assertEqual(d.loc["c","p_value"],1)
    def test_paired(self):
        a=fixture();b=fixture();b.matrix.loc["a"]=1
        d=paired(a,b).set_index("reaction_id")
        self.assertEqual(d.loc["a","gained"],4);self.assertAlmostEqual(d.loc["a","p_value"],.125)
        b.model_identity="different"
        with self.assertRaises(ValueError):paired(a,b)
    def test_exact_permutation(self):
        d,meta=permutation(fixture(),{"p":{"a","d"},"null":{"c","d"}})
        self.assertEqual(meta["draws"],70)
        self.assertAlmostEqual(d.set_index("feature").loc["p","p_value"],2/70)
    def test_monte_carlo_seed(self):
        a=fixture()
        d,_=permutation(a,{"p":{"a","d"}},exact_limit=1,permutations=100,seed=42)
        e,_=permutation(a,{"p":{"a","d"}},exact_limit=1,permutations=100,seed=42)
        pd.testing.assert_frame_equal(d,e);self.assertGreater(d.p_value.iloc[0],0)
    def test_overrepresentation(self):
        d,meta=pathway_overrepresentation(fixture(),{"p":{"a","d"}},alpha=.1,min_effect=.5)
        self.assertEqual(len(d),2);self.assertEqual(meta["selected_case"],1)
        self.assertEqual(d.loc[d.direction.eq("case"),"overlap"].iloc[0],1)
    def test_reporter(self):
        model=SimpleNamespace(reference_only=False,neighbours={"m":{"a","d"}},species={"m":{"name":"M","compartment":"c"}})
        d,meta=reporter_metabolites(fixture(),model)
        self.assertEqual(d.metabolite_name.iloc[0],"M");self.assertAlmostEqual(d.p_value.iloc[0],2/70)
        model.reference_only=True
        with self.assertRaises(ValueError):reporter_metabolites(fixture(),model)
    def test_adjusted_refuses_small(self):
        a=fixture()
        cov=pd.DataFrame({"sample_id":a.matrix.columns,"age":list(range(8))})
        with self.assertRaises(ValueError):covariate_logistic(a,cov,["a"])
    def test_adjusted_fit(self):
        rng=np.random.default_rng(42);n=200;ids=[f"s{i}" for i in range(n)]
        case=np.arange(n)>=n//2;z=rng.normal(size=n)
        prob=1/(1+np.exp(-(.2+1.1*case+.5*z)))
        y=rng.binomial(1,prob)
        r=SimpleNamespace(matrix=pd.DataFrame([y,np.ones(n)],index=["r","constant"],columns=ids),case_mask=case)
        d,meta=covariate_logistic(r,pd.DataFrame({"sample_id":ids,"age":z}),["r","constant"])
        self.assertEqual(d.status.iloc[0],"ok");self.assertGreater(d.adjusted_odds_ratio.iloc[0],1)
        self.assertEqual(d.status.iloc[1],"insufficient_events");self.assertTrue(np.isnan(d.p_bh.iloc[1]))
