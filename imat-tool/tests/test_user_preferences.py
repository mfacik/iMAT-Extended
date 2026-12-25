import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
import zipfile
import user_preferences as p

class PreferencesTests(unittest.TestCase):
    def test_settings_and_profiles(self):
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/"prefs.json"
            p.set_pref("dark",True,path);p.set_pref("language","tr",path)
            p.save_profile("Fast","CPLEX","raw",2,path)
            self.assertTrue(p.load(path)["dark"])
            self.assertEqual(p.load(path)["language"],"tr")
            self.assertEqual(p.get_profile("Fast",path),{"solver":"CPLEX","reaction_filter":"raw","workers":2})
            p.delete_profile("Fast",path)
            self.assertEqual(p.load(path)["profiles"],{})
            with self.assertRaises(ValueError):p.save_profile("x","CPLEX","raw",True,path)
    def test_error_bundle_never_contains_raw_secrets(self):
        with tempfile.TemporaryDirectory() as d:
            job=SimpleNamespace(id=1,kind="baseline",status="failed",stage="imat",done=1,total=8,elapsed=42,error_kind="internal",error="RuntimeError: PRIVATE_TOKEN",lines=["PRIVATE_TOKEN"])
            f=p.support_bundle(job,d)
            with zipfile.ZipFile(f) as z:
                self.assertEqual(set(z.namelist()),{"README.txt","diagnostics.json"})
                self.assertNotIn(b"PRIVATE_TOKEN",z.read("diagnostics.json"))
                self.assertIn(b"RuntimeError",z.read("diagnostics.json"))
