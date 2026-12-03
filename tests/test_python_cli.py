import csv
import json
from pathlib import Path
from types import SimpleNamespace
import pytest
from pandocklab import local

def test_dock_worker_contract(tmp_path, monkeypatch):
    receptor = tmp_path / "r.pdbqt"
    ligand = tmp_path / "l.pdbqt"
    receptor.touch()
    ligand.touch()
    def fake_run(args, **kwargs):
        folder = Path(args[-1])
        config = json.loads((folder / "config.json").read_text())
        assert config["receptor"] == str(receptor.resolve())
        assert config["seeds"] == [42]
        (folder / "status.json").write_text('{"state":"completed"}')
        (folder / "results.json").write_text('[{"score_kcal_mol":-5.0}]')
        return SimpleNamespace(returncode=0)
    monkeypatch.setattr(local.subprocess, "run", fake_run)
    rows = local.dock(receptor, ligand, center=[0,0,0], size=[20,20,20], output=tmp_path/"run")
    assert rows[0]["score_kcal_mol"] == -5.0

def test_batch_reports_failures(tmp_path, monkeypatch):
    r = tmp_path / "r.pdbqt"
    a = tmp_path / "a.pdbqt"
    b = tmp_path / "b.pdbqt"
    for p in (r,a,b):
        p.touch()
    def fake_dock(receptor, ligand, **kwargs):
        if ligand.endswith("b.pdbqt"):
            raise RuntimeError("test failure")
        return [{"score_kcal_mol": -6.0}]
    monkeypatch.setattr(local, "dock", fake_dock)
    rows = local.batch([r], [a,b], center=[0,0,0], size=[20,20,20], output=tmp_path/"batch")
    assert [x["state"] for x in rows] == ["completed","failed"]
    with (tmp_path/"batch"/"summary.csv").open() as f:
        assert len(list(csv.DictReader(f))) == 2

def test_batch_empty(tmp_path):
    with pytest.raises(ValueError):
        local.batch([], [], center=[0,0,0], size=[20,20,20], output=tmp_path/"batch")
