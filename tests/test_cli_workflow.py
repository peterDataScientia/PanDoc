import tempfile
import unittest
from pathlib import Path
from pandoc import campaign, cli_workflow


class WorkflowTests(unittest.TestCase):
    def test_pairs_and_single_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            r = root / "a.pdbqt"
            l = root / "b.pdbqt"
            r.write_text("receptor")
            l.write_text("ligand")
            grid = root / "grid.csv"
            grid.write_text(" receptor,center_x,center_y,center_z,size_x,size_y,size_z  \na,0,0,0,10,10,10\nother,0,0,0,10,10,10\n")
            pairs = root / "pairs.csv"
            pairs.write_text("receptor,ligand\na.pdbqt,b.pdbqt\n")
            job = campaign.create(root,r,l,grid,[42],8,9,1,1,pairs)
            manifest = campaign.read_json(job / "manifest.json")
            self.assertEqual(len(list(campaign.tasks(manifest))),1)
            self.assertEqual(manifest["total"],1)
            cli_workflow.export_all(root,root/"all.csv")
            self.assertIn("campaign_id",(root/"all.csv").read_text())

    def test_missing_reference(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError):
                cli_workflow.references(Path(tmp),"1M17")
