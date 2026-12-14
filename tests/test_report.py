"""Reproduce the two HRATT follow-up tables from the checkout's frozen data."""
import hashlib
import json
import shutil

import pytest


def test_followup_requires_all_mixed_replicates(tmp_path, monkeypatch):
    render = pytest.importorskip("report.make_followup_tables")  # report is checkout-only
    archive = render.ARCHIVE
    output = tmp_path / "report"
    (output / "tables").mkdir(parents=True)
    monkeypatch.setattr(render, "OUT", output)
    missing = archive / "fst0_rep10/mixed_quantitative_S3/summary.json"
    for path in [archive / "aggregate.csv", archive / "criteria.json",
                 *archive.glob("fst*_rep*/mixed_*/summary.json")]:
        target = tmp_path / path.relative_to(archive)
        target.parent.mkdir(parents=True, exist_ok=True)
        if path != missing:
            shutil.copyfile(path, target)

    with pytest.raises(ValueError, match="replicate"):
        render.main(tmp_path)
    assert not list((output / "tables").iterdir())

    restored = tmp_path / missing.relative_to(archive)
    shutil.copyfile(missing, restored)
    render.main(tmp_path)
    manifest = json.loads((output / "followup_table_manifest.json").read_text())
    assert manifest["inputs"][str(restored)] == hashlib.sha256(missing.read_bytes()).hexdigest()
    for name in ("followup_effects.tex", "followup_calibration.tex"):
        assert (output / "tables" / name).read_bytes() == (render.ROOT / "report/tables" / name).read_bytes()
