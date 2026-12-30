"""Offline smoke and unit tests for reproducible scripts, GCMD KMS index, and data files."""

from pathlib import Path
import json
import py_compile

ROOT = Path(__file__).resolve().parent.parent


def test_python_scripts_compile():
    for folder in ("scripts", "code"):
        d = ROOT / folder
        if not d.exists():
            continue
        for py_file in sorted(d.rglob("*.py")):
            py_compile.compile(str(py_file), doraise=True)


def test_gcmd_kms_index_integrity():
    index_path = ROOT / "data" / "gcmd" / "index.json"
    assert index_path.exists(), "data/gcmd/index.json missing"
    data = json.loads(index_path.read_text(encoding="utf-8"))
    assert data.get("keyword_version")
    schemes = data.get("schemes", {})
    for required in ("sciencekeywords", "platforms", "instruments", "providers"):
        assert required in schemes and len(schemes[required]) > 100
    # Verify known Himawari-8 UUID
    assert "dd2591d9-35a1-4037-9664-bbfcf4c80b71" in schemes["platforms"]
