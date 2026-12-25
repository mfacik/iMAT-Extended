import hashlib
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pandas as pd
from scipy import sparse
from science_model import (Model,read_model,lp,fba,fva,structural_qc,metabolic_tasks,
                           knockout,draft_bounds,export_sbml,DEFAULT_SHA)

def toy():
    return Model(Path("toy.xml"),"sha",["a","b"],["in","step","out","blocked"],{},
        {"a":{"name":"A","compartment":"c","formula":"C","charge":"0"},"b":{"name":"B","compartment":"c","formula":"C","charge":"0"}},
        sparse.csr_matrix([[1,-1,0,0],[0,1,-1,0]],dtype=float),np.zeros(4),np.array([10.,10.,10.,0.]),
        {"step":("gene","g1")},{"g1":"gene1"},np.array([True,False,True,True]))
class ModelTests(unittest.TestCase):
    def test_lp_fba(self):
        m=toy();d,s=fba(m,m.lb,m.ub,"out");self.assertEqual(s["status"],"optimal");self.assertAlmostEqual(s["value"],10)
        self.assertLess(np.max(abs(m.S@d.flux.to_numpy())),1e-8)
    def test_fva(self):
        m=toy();d,s=fva(m,m.lb,m.ub,["step","blocked"],objective="out",fraction=.8)
        self.assertAlmostEqual(d.minimum.iloc[0],8);self.assertAlmostEqual(d.maximum.iloc[0],10);self.assertTrue(d.blocked_under_constraints.iloc[1])
    def test_tasks(self):
        m=toy();d,s=metabolic_tasks(m,m.lb,m.ub,[{"id":"feasible","required_fluxes":[{"reaction":"out","direction":"forward","minimum":1}]},
             {"id":"impossible","required_fluxes":[{"reaction":"blocked","direction":"forward","minimum":1}]},
             {"id":"demand","demands":[{"metabolite":"b","minimum":1}]}])
        self.assertEqual(list(d.status),["PASS","FAIL","PASS"])
    def test_ko(self):
        m=toy();d,s=knockout(m,m.lb,m.ub,"out",genes=["gene1"])
        self.assertEqual(list(d.reaction_id),["step"]);self.assertAlmostEqual(s["knockout_value"],0)
    def test_mandatory_conflict(self):
        m=toy();m.lb[2]=1
        r=SimpleNamespace(matrix=pd.DataFrame({"s":[1,1,0,0]},index=m.reactions))
        with self.assertRaises(ValueError):draft_bounds(m,r,"s")
        _,s=knockout(m,m.lb,m.ub,"out",reactions=["out"])
        self.assertEqual(s["knockout_status"],"infeasible_mandatory_bounds")
    def test_qc(self):
        m=toy();d,s=structural_qc(m,m.lb,m.ub)
        self.assertEqual(s["feasibility"],"optimal");self.assertEqual(s["mass_imbalanced"],0)
        self.assertEqual(d["reaction_balance"].set_index("reaction_id").loc["step","mass_status"],"balanced")
    def test_reference_guard(self):
        m=toy();m.reference_only=True
        with self.assertRaises(ValueError):draft_bounds(m,None,"s")
    def test_sbml_roundtrip(self):
        xml=b'''<sbml xmlns="http://www.sbml.org/sbml/level3/version1/core" xmlns:fbc="http://www.sbml.org/sbml/level3/version1/fbc/version2" level="3" version="1" fbc:required="false"><model id="t"><listOfCompartments><compartment id="c" constant="true"/></listOfCompartments><listOfSpecies><species id="a" compartment="c" boundaryCondition="false" fbc:chemicalFormula="C" fbc:charge="0"/></listOfSpecies><listOfParameters><parameter id="z" value="0" constant="true"/><parameter id="u" value="10" constant="true"/></listOfParameters><listOfReactions><reaction id="in" fbc:lowerFluxBound="z" fbc:upperFluxBound="u"><listOfProducts><speciesReference species="a" stoichiometry="1" constant="true"/></listOfProducts></reaction><reaction id="out" fbc:lowerFluxBound="z" fbc:upperFluxBound="u"><listOfReactants><speciesReference species="a" stoichiometry="1" constant="true"/></listOfReactants></reaction></listOfReactions></model></sbml>'''
        with tempfile.TemporaryDirectory() as temp:
            p=Path(temp)/"a.xml";p.write_bytes(xml);sha=hashlib.sha256(xml).hexdigest()
            with self.assertRaises(ValueError):read_model(p,"bad",apply_original_bounds=False)
            m=read_model(p,sha,apply_original_bounds=False);ub=m.ub.copy();ub[1]=0
            result=export_sbml(m,m.lb,ub,Path(temp)/"out.xml",scope="toy")
            self.assertEqual(result["inactive_bounds_0"],1);self.assertEqual(p.read_bytes(),xml)
    def test_verified_human_gem_structure(self):
        path=Path(__file__).resolve().parents[1]/"model"/"Human-GEM-1.12.0.xml"
        m=read_model(path,DEFAULT_SHA)
        self.assertEqual(len(m.reactions),13070);self.assertEqual(len(m.species),8369)
        self.assertEqual(m.ub[m.rxindex["MAR09034"]],-.01)
        self.assertEqual(m.lb[m.rxindex["MAR13082"]],.0001)
