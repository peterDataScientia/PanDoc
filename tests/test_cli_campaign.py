"""Dependency-light tests of campaign planning and export."""
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from pandoc import campaign


class TestCampaign(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.proteins = self.root / "proteins"
        self.ligands = self.root / "ligands"
        self.proteins.mkdir()
        self.ligands.mkdir()
        for folder, names in [(self.proteins, ["a.pdbqt", "b.pdbqt"]),
                              (self.ligands, ["x.pdbqt", "y.pdbqt"])]:
            for name in names:
                (folder / name).write_text(name)
        self.grid = self.root / "grids.csv"
        self.grid.write_text("receptor,center_x,center_y,center_z,size_x,size_y,size_z\n"
                             "a.pdbqt,0,0,0,10,10,10\nb.pdbqt,1,2,3,12,12,12\n")

    def create(self, seeds=None, workers=2):
        with patch.object(campaign, "cpus", return_value=4):
            return campaign.create(self.root, self.proteins, self.ligands,
                                   self.grid, seeds or [2026, 2027], 8, 9, workers, 1)

    def test_matrix_snapshot_and_status(self):
        root = self.create()
        manifest = campaign.read_json(root / "manifest.json")
        self.assertEqual(manifest["total"], 8)
        self.assertEqual(len({t[0] for t in campaign.tasks(manifest)}), 8)
        self.assertEqual(manifest["grids"]["b.pdbqt"][:3], [1, 2, 3])
        self.assertEqual(campaign.status(root)["pending"], 8)
        for item in manifest["receptors"] + manifest["ligands"]:
            self.assertEqual(campaign.sha256(root / "inputs" / item["file"]), item["sha256"])
        out, count = campaign.export(root)
        self.assertEqual(count, 0)
        self.assertIn("score_kcal_mol", out.read_text())

    def test_reject_invalid_grid_and_cpu_and_duplicate_seeds(self):
        with self.assertRaises(ValueError):
            self.create(workers=5)
        with self.assertRaises(ValueError):
            self.create(seeds=[2026, 2026])
        self.grid.write_text("receptor,center_x,center_y,center_z,size_x,size_y,size_z\n"
                             "a.pdbqt,0,0,0,10,10,10\n")
        with self.assertRaises(ValueError):
            self.create()

    def test_checksum_mismatch_stops_run(self):
        root = self.create()
        (root / "inputs" / "R00001.pdbqt").write_text("changed")
        with self.assertRaises(ValueError):
            campaign.run(root)
        self.assertEqual(campaign.status(root)["state"], "failed")


if __name__ == "__main__":
    unittest.main()
