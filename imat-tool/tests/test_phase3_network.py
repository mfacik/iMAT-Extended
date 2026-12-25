import hashlib
import tempfile
import unittest
from pathlib import Path
from phase3_analysis import load_run
from phase3_network import load_model,network
from phase3_fixture import fixture,MODEL

class NetworkTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.path=Path(self.tmp.name)/"model.xml";self.path.write_text(MODEL)
        sha=hashlib.sha256(self.path.read_bytes()).hexdigest()
        self.run=load_run(fixture(self.tmp.name,sha=sha))
    def test_verified_edges_and_activity(self):
        m=load_model(self.path,self.run)
        g=network(m,self.run,"R1",1)
        self.assertEqual(g["shown_neighbours"],1)
        self.assertEqual(g["nodes"][0]["effect"],-1)
        self.assertTrue(any(x["source"]=="m:M1" and x["target"]=="r:R1" and x["coefficient"]=="2" for x in g["links"]))
        self.assertTrue(any(x["source"]=="r:R1" and x["target"]=="m:M2" for x in g["links"]))
        self.assertTrue(any(x["compartment"]=="m" for x in g["details"]))
    def test_hash_mismatch(self):
        self.path.write_text(MODEL+" ")
        with self.assertRaisesRegex(ValueError,"SHA-256"):load_model(self.path,self.run)
    def test_unverified_custom_reference_blocked(self):
        self.run.model_identity=None
        with self.assertRaisesRegex(ValueError,"no model hash"):load_model(self.path,self.run,allow_reference=True)
    def test_entity_declaration_blocked(self):
        self.path.write_text('<!DOCTYPE sbml [<!ENTITY x "hello">]>'+MODEL)
        self.run.model_identity=hashlib.sha256(self.path.read_bytes()).hexdigest()
        with self.assertRaisesRegex(ValueError,"DTD/entity"):load_model(self.path,self.run)
