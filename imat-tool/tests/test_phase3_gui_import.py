import unittest
import importlib.util

class GuiImportTests(unittest.TestCase):
    def test_gui_import(self):
        if importlib.util.find_spec("nicegui") is None:self.skipTest("NiceGUI not available in this test environment")
        from gui.phase3 import panel,network_chart
        self.assertTrue(callable(panel))
        self.assertTrue(callable(network_chart))
