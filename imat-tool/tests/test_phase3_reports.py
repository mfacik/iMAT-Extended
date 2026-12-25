import tempfile
import unittest
import zipfile
from pathlib import Path
from phase3_analysis import load_run
from phase3_reports import export,automatic_report
from phase3_fixture import fixture

class ReportsTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup)
        self.root=Path(self.temp.name);self.entry=fixture(self.root);self.run=load_run(self.entry)
    def test_html_and_pdf(self):
        before={p:p.read_bytes() for p in self.entry["path"].rglob("*.tsv")}
        html=export(self.run,self.root/"report.html")
        text=html.read_text()
        self.assertIn("data:image/png;base64,",text)
        self.assertIn("Recorded source SHA-256",text)
        self.assertNotIn("<script",text)
        pdf=export(self.run,self.root/"report.pdf","pdf")
        self.assertTrue(pdf.read_bytes().startswith(b"%PDF-"))
        self.assertEqual(before,{p:p.read_bytes() for p in before})
    def test_excel_and_formula_strings(self):
        try:import openpyxl
        except ImportError:self.skipTest("Optional Excel module not installed")
        # Excel strings always written as text; no formulas interpreted.
        self.run.solver="=1+2"
        dest=export(self.run,self.root/"report.xlsx","xlsx")
        book=openpyxl.load_workbook(dest,read_only=True)
        try:
            self.assertIn("Fisher recorded",book.sheetnames)
            row=next(r for r in book["Summary"].iter_rows() if r[0].value=="Solver")
            self.assertEqual(row[1].data_type,"s")
            self.assertEqual(row[1].value,"=1+2")
        finally:book.close()
    def test_figures_zip(self):
        out=export(self.run,self.root/"figures.zip","figures")
        with zipfile.ZipFile(out) as z:
            self.assertIsNone(z.testzip())
            self.assertTrue(z.read("pca.png").startswith(b"\x89PNG"))
            self.assertIn(b"<svg",z.read("heatmap.svg"))
    def test_auto_report_idempotent(self):
        out=automatic_report(self.entry)
        self.assertTrue(out.is_file())
        original=out.read_bytes()
        self.assertEqual(automatic_report(self.entry),out)
        self.assertEqual(out.read_bytes(),original)
