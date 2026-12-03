"""Regression tests for explicit molecular review and receptor-specific grid generation."""
import csv
import tempfile
import unittest
from pathlib import Path

from pandoc import cli_prepare


class PreparationTests(unittest.TestCase):
    def test_neutral_histidine_requires_choice(self):
        prediction = {"rows": [{"residue": "A:1", "residue_name": "HIS",
                                "template": None, "review_required": True}]}
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "review.csv"
            path.write_text("residue,selected_state\nA:1,\n")
            with self.assertRaises(ValueError):
                cli_prepare.reviewed_templates(prediction, path)
            templates, states = cli_prepare.reviewed_templates(prediction, path, "HIE")
            self.assertEqual(templates, "A:1=HIE")
            self.assertEqual(states["A:1"], "HIE")
            path.write_text("residue,selected_state\nA:1,ALA\n")
            with self.assertRaises(ValueError):
                cli_prepare.reviewed_templates(prediction, path)

    def test_grid_follows_each_coordinate_frame(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rp = root / "proteins"
            rp.mkdir()
            for name, offset in [("a", 0), ("b", 10)]:
                lines = []
                for i, x in enumerate([offset, offset + 2], 1):
                    lines.append(f"ATOM  {i:5d} {'CA':^4s} ALA A{i:4d}    {x:8.3f}{0:8.3f}{0:8.3f}  1.00  0.00    0.000 C")
                (rp / (name + ".pdbqt")).write_text("\n".join(lines))
            mapping = root / "map.csv"
            mapping.write_text("receptor,residues\na.pdbqt,A:1 A:2\nb.pdbqt,A:1 A:2\n")
            out = root / "grids.csv"
            cli_prepare.grid_from_residues(rp, mapping, out, 5)
            with out.open() as f:
                rows = list(csv.DictReader(f))
            self.assertEqual([float(r["center_x"]) for r in rows], [1, 11])
            self.assertEqual([float(r["size_x"]) for r in rows], [12, 12])
            mapping.write_text("receptor,residues\na.pdbqt,A:9\nb.pdbqt,A:1 A:2\n")
            with self.assertRaises(ValueError):
                cli_prepare.grid_from_residues(rp, mapping, root / "missing.csv", 5)


if __name__ == "__main__":
    unittest.main()
