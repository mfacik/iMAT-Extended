"""Regression tests for the navigation; no scientific jobs or live solvers are started."""
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from nicegui import ui, events
from gui import research_catalog as catalog
from gui import research_workspace as workspace
from gui import science, phase5, phase67, phase89
from gui.science_widgets import JsonOptions
from phase3_analysis import load_run
from phase3_fixture import fixture


class ResearchWorkspaceTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.r = load_run(fixture(Path(self.tmp.name)))

    def test_complete_catalog(self):
        self.assertEqual(len(catalog.MODULES), len(catalog.BY_KEY))
        expected = {"phase3": {"dashboard"}, "phase4": set(science.MODES),
                    "phase5": set(phase5.MODES), "phase6": set(phase67.LABELS),
                    "phase7": {"workflow"}, "phase8": set(phase89.MODES)}
        self.assertEqual({e: {m.mode for m in catalog.MODULES if m.engine==e} for e in expected}, expected)
        expert = {m.key for c in catalog.CATEGORIES for m in catalog.choices(c, True)}
        guided = {m.key for c in catalog.CATEGORIES for m in catalog.choices(c)}
        self.assertEqual(expert, set(catalog.BY_KEY))
        self.assertTrue(guided < expert)
        self.assertEqual({m.key for c in catalog.CATEGORIES for m in catalog.choices(c, True, True)},
                         {"phase3:dashboard"})
        for m in catalog.MODULES:
            self.assertIn(m.category,catalog.CATEGORIES)
            self.assertIn(m.needs,catalog.NEEDS)
            self.assertTrue(m.description and m.description_tr and m.name and m.tr)

    def test_every_fixed_form_builds_with_correct_mode(self):
        for item in catalog.MODULES:
            with self.subTest(module=item.key):
                with ui.column() as root:
                    try:
                        workspace.open_module(self.r,item)
                        if item.engine in {"phase4","phase5","phase6","phase8"}:
                            # The immutable selector is hidden because navigation displays its name.
                            modes=[e for e in root.descendants() if isinstance(e,ui.select)
                                   and not e.visible and e.value==item.mode]
                            self.assertEqual(len(modes),1,item.key)
                        if item.engine=="phase6":
                            raw=[e for e in root.descendants() if isinstance(e,ui.textarea)
                                 and e._props.get("aria-label")=="Advanced options JSON"]
                            self.assertEqual(json.loads(raw[0].value),phase67.CONFIG[item.mode])
                        if item.engine=="phase8":
                            raw=[e for e in root.descendants() if isinstance(e,ui.textarea)
                                 and e._props.get("aria-label")=="Advanced options JSON"]
                            self.assertEqual(json.loads(raw[0].value),phase89.OPTIONS[item.mode])
                    finally:
                        root.delete()

    def test_advanced_options_roundtrip(self):
        data={"scope":"toy","solvers":["CPLEX","HIGHS"],"genes":["gene with spaces","gene2"],
              "profile":{"name":"Original bounds"},"unknown":{"data":[1,2]}}
        with ui.column() as root:
            try:
                options=JsonOptions("Options",json.dumps(data))
                options.sync()
                self.assertEqual(json.loads(options.value),data)
                options.fields["solvers"][0].value=["GLPK"]
                options.fields["genes"][0].value="g1\ngene with spaces"
                expected={**data,"solvers":["GLPK"],"genes":["g1","gene with spaces"]}
                self.assertEqual(json.loads(options.value),expected)
            finally:
                root.delete()

    def test_navigation_dispatch_cache_and_expert_mode(self):
        # Mock only scientific form dispatch; use the real NiceGUI controls and callbacks.
        calls=[]
        def create(r,item):
            calls.append(item.key)
            ui.input(value=item.key)
        with patch.object(workspace,"open_module",side_effect=create), patch("science_runtime.busy",return_value=False) as is_busy:
            with ui.column() as root:
                try:
                    workspace.dashboard(self.r)
                    selectors=[e for e in root.descendants() if isinstance(e,ui.select)]
                    goal,method=selectors
                    toggle=next(e for e in root.descendants() if isinstance(e,ui.switch))
                    launch=next(e for e in root.descendants() if isinstance(e,ui.button))
                    handler=next(e.handler for e in launch._event_listeners.values() if e.type=="click")
                    def click():
                        events.handle_event(handler,events.GenericEventArguments(sender=launch,client=launch.client,args=[]))
                    self.assertEqual(calls,[])
                    goal.value="validation"
                    self.assertIn("phase4:qc",method.options)
                    self.assertNotIn("phase4:alternatives",method.options)
                    click()
                    self.assertEqual(calls,["phase4:qc"])
                    toggle.value=True
                    self.assertIn("phase4:alternatives",method.options)
                    method.value="phase4:alternatives"
                    click()
                    self.assertEqual(calls,["phase4:qc","phase4:alternatives"])
                    method.value="phase4:qc"
                    click()
                    self.assertEqual(calls,["phase4:qc","phase4:alternatives"]) # cached
                    is_busy.return_value=True
                    method.value="phase4:sensitivity";click()
                    self.assertEqual(len(calls),2)
                finally:
                    root.delete()

    def test_incomplete_runs_not_opened(self):
        with ui.column() as root:
            try:
                workspace.panel({"complete":False})
                self.assertEqual(len(list(root.descendants())),0)
            finally:
                root.delete()


if __name__=="__main__":
    unittest.main()
