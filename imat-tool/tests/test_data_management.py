import tempfile
import unittest
from pathlib import Path
import json
import pandas as pd
from data_management import prepare_expression, prepare_metadata, prepare_targets, read_table, filter_runs

class DataTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)
    def file(self,name,data):
        p=self.root/name;p.write_text(data,encoding="utf-8");return p
    def test_csv_aliases_versions_duplicates_and_distribution(self):
        p=self.file("expression.csv","Ensembl ID,Gene Symbol,Gene Biotype,01,S2,annotation\nENSG0001.2,A,protein_coding,1,2,note\nENSG0001.3,A,protein_coding,3,4,note\nENSG0002,B,protein_coding,5,6,note\n")
        raw=p.read_bytes()
        out,report,rp=prepare_expression(p,self.root,excluded_columns=("annotation",),model_genes=["ENSG0001","ENSG0003"])
        table=pd.read_csv(out,sep="\t",dtype=str)
        self.assertEqual(table.columns.tolist(),["gene_id","gene_name","biotype","01","S2"])
        self.assertEqual(table.gene_id.tolist(),["ENSG0001","ENSG0001","ENSG0002"])
        self.assertEqual(report["duplicate_gene_rows"],1)
        self.assertEqual(report["normalized_ids"],2)
        self.assertEqual(report["model_gene_coverage"]["missing_model_genes"],1)
        self.assertEqual(sum(report["distribution"]["histogram"]["counts"]),6)
        self.assertEqual(json.loads(rp.read_text()),report)
        self.assertEqual(p.read_bytes(),raw)
    def test_symbol_mapping_and_biotype(self):
        p=self.file("x.tsv","Symbol\ts1\ts2\nA\t1\t2\n")
        mapping=self.file("map.tsv","Ensembl ID\tGene Symbol\tGene Type\nENSG10.1\tA\tprotein_coding\n")
        out,_,_=prepare_expression(p,self.root,mapping)
        self.assertEqual(pd.read_csv(out,sep="\t").gene_id.iloc[0],"ENSG10")
        mapping.write_text(mapping.read_text()+"ENSG11\tA\tprotein_coding\n")
        with self.assertRaisesRegex(ValueError,"ambiguous"):prepare_expression(p,self.root,mapping)
        with self.assertRaises(ValueError):prepare_expression(p,self.root)
    def test_missing_and_invalid_block_and_report(self):
        p=self.file("x.csv","gene_id,biotype,s1,s2\nENSG1,protein_coding,,bad\n")
        with self.assertRaises(ValueError) as cm:prepare_expression(p,self.root)
        r=json.loads(cm.exception.quality_path.read_text())
        self.assertEqual((r["missing_cells"],r["invalid_cells"]),(1,1))
        self.assertFalse(list(self.root.glob("expression_normalized*")))
    def test_bad_rows_and_headers(self):
        for data in ("a,b\n1,2,3\n","a,b\n1\n","a,a\n1,2\n"):
            with self.assertRaises(ValueError):read_table(self.file("bad.csv",data))
    def test_no_biotype_inference_or_excluded_typo(self):
        with self.assertRaisesRegex(ValueError,"biotype"):
            prepare_expression(self.file("x.csv","gene_id,s1\nENSG1,1\n"),self.root)
        p=self.file("y.csv","gene_id,biotype,s1\nENSG1,protein_coding,1\n")
        with self.assertRaisesRegex(ValueError,"Excluded"):prepare_expression(p,self.root,excluded_columns=("typo",))
    def test_metadata_and_target(self):
        p=self.file("m.csv","Sample,Condition\n001,control\n002,case\n")
        out=prepare_metadata(p,self.root)
        self.assertIn("001\tcontrol",out.read_text())
        t=self.file("t.csv","Sample,Ensembl ID,reason\n002,ENSG1.2,example\n")
        self.assertIn("002\tENSG1\texample",prepare_targets(t,self.root).read_text())
    def test_xlsx(self):
        try:import openpyxl
        except ImportError:self.skipTest("Optional openpyxl not installed")
        p=self.root/"x.xlsx";book=openpyxl.Workbook();ws=book.active
        ws.append(["Gene ID","Biotype","s1"]);ws.append(["ENSG1","protein_coding",1.25]);book.save(p)
        out,report,_=prepare_expression(p,self.root)
        self.assertEqual(report["format"],"XLSX")
        self.assertIn("1.25",out.read_text())
        ws["C2"]="=1+2";book.save(p);book.close()
        with self.assertRaisesRegex(ValueError,"formulas"):prepare_expression(p,self.root)
    def test_history(self):
        runs=[{"path":"run_01","solver":"SCIP","status":"complete","kind":"expression_only"},{"path":"run_02","solver":"CBC","status":"failed","kind":"target_zeroed"}]
        self.assertEqual(filter_runs(runs,"01",solver="SCIP"),runs[:1])
        self.assertEqual(filter_runs(runs,status="failed",kind="target_zeroed"),runs[1:])
