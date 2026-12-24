"""Standalone backend tests: no CPLEX license, install, or real solver needed."""
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import cplex_setup as setup


class Tests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.studio = self.root / "Studio"
        lib = self.studio / "cplex" / "bin" / "x64_win64" / "cplex2212.dll"
        lib.parent.mkdir(parents=True)
        lib.touch()
        self.package = self.root / "site" / "cplex"
        self.package.mkdir(parents=True)
        (self.package / "__init__.py").write_text("old")
        self.dist = SimpleNamespace(version="22.1.2.0",
                                    locate_file=lambda name: self.package.parent / name)

    def test_validate_matching_and_mismatch(self):
        self.assertEqual(setup.validate_studio(str(self.studio), "22.1.2.0"), self.studio)
        with self.assertRaisesRegex(ValueError, "do not match"):
            setup.validate_studio(str(self.studio), "22.1.1.0")
        with self.assertRaisesRegex(ValueError, "Studio root"):
            setup.validate_studio(str(self.studio / "cplex"), "22.1.2.0")

    def _configure(self, results, command_fails=False):
        statuses = iter(results)
        fake_support = SimpleNamespace(solver_status=lambda key: next(statuses))
        def run(args, timeout):
            (self.package / "__init__.py").write_text("new")
            if command_fails:
                raise RuntimeError("simulated upgrade failure")
        with patch.dict(sys.modules, {"solver_support": fake_support}), \
             patch.object(setup.metadata, "distribution", return_value=self.dist), \
             patch.object(setup, "_run", side_effect=run), \
             patch.dict(setup.os.environ, {"IMAT_FROZEN": "0"}):
            return setup.configure_cplex(str(self.studio))

    def test_verified_upgrade_requires_restart(self):
        result = self._configure([{"ready": False}, {"ready": True}])
        self.assertFalse(result["ready"])
        self.assertTrue(result["restart_required"])
        self.assertEqual((self.package / "__init__.py").read_text(), "new")
        self.assertEqual(len(list(self.package.parent.glob("imat_cplex_backup_*/cplex"))), 1)

    def test_failed_upgrade_restores_package(self):
        result = self._configure([{"ready": False}], command_fails=True)
        self.assertFalse(result["ready"])
        self.assertIn("restored", result["message"])
        self.assertEqual((self.package / "__init__.py").read_text(), "old")

    def test_failed_verification_restores_package(self):
        result = self._configure([{"ready": False}, {"ready": False, "message": "license denied"}])
        self.assertFalse(result["ready"])
        self.assertIn("license denied", result["message"])
        self.assertEqual((self.package / "__init__.py").read_text(), "old")

    def test_already_ready_no_changes(self):
        result = self._configure([{"ready": True}])
        self.assertTrue(result["ready"])
        self.assertEqual((self.package / "__init__.py").read_text(), "old")


if __name__ == "__main__":
    unittest.main()
