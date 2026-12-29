"""The report's tables come from the archive of the benchmark suite, and an incomplete archive is refused."""
import gzip
import json
import shutil

import pytest


def test_followup_tables_need_every_replicate_and_reproduce(tmp_path, monkeypatch):
    render = pytest.importorskip("report.make_suite_tables")  # report is checkout-only
    committed = render.OUT / "tables"
    archive = tmp_path / "suite"
    shutil.copytree(render.SUITE / "followups", archive / "followups")
    (tmp_path / "tables").mkdir()
    for name, value in dict(ROOT=tmp_path, SUITE=archive, OUT=tmp_path).items():
        monkeypatch.setattr(render, name, value)
    path = archive / "followups/cases.json.gz"
    full = path.read_bytes()
    cases = json.loads(gzip.decompress(full))
    del cases["fst0_rep10/mixed_quantitative_S3"]
    path.write_bytes(gzip.compress(json.dumps(cases).encode()))
    with pytest.raises(ValueError, match="replicates"):
        render.weights()
    assert not list((tmp_path / "tables").iterdir())
    path.write_bytes(full)
    for table in render.weights():
        assert table.read_bytes() == (committed / table.name).read_bytes()
