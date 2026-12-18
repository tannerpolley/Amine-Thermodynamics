import runpy
from pathlib import Path

VALIDATOR = runpy.run_path(
    Path(__file__).resolve().parents[1] / "scripts/validate_project.py"
)
MAX_TRACKED_JSON_BYTES = VALIDATOR["MAX_TRACKED_JSON_BYTES"]
MAX_TRACKED_JSON_LINES = VALIDATOR["MAX_TRACKED_JSON_LINES"]
MAX_TRACKED_TEXT_BYTES = VALIDATOR["MAX_TRACKED_TEXT_BYTES"]
MAX_TRACKED_FILE_BYTES = VALIDATOR["MAX_TRACKED_FILE_BYTES"]
tracked_size_problem = VALIDATOR["tracked_size_problem"]
ROOT = Path(__file__).resolve().parents[1]


def test_tracked_file_size_boundaries(tmp_path):
    compact = tmp_path / "compact.json"
    compact.write_text("{}\n")
    assert tracked_size_problem(compact) is None

    oversized = tmp_path / "oversized.json"
    oversized.write_bytes(b" " * (MAX_TRACKED_JSON_BYTES + 1))
    assert "bytes" in tracked_size_problem(oversized)

    overlong = tmp_path / "overlong.json"
    overlong.write_text("{}\n" * (MAX_TRACKED_JSON_LINES + 1))
    assert "lines" in tracked_size_problem(overlong)

    large_text = tmp_path / "large.csv"
    large_text.write_bytes(b"x" * (MAX_TRACKED_TEXT_BYTES + 1))
    assert "bytes" in tracked_size_problem(large_text)

    large_binary = tmp_path / "large.bin"
    large_binary.write_bytes(b"x" * (MAX_TRACKED_FILE_BYTES + 1))
    assert "bytes" in tracked_size_problem(large_binary)

    authority = tmp_path / "analyses" / "authority.json"
    authority.parent.mkdir()
    authority.write_text("{}\n" * (MAX_TRACKED_JSON_LINES + 1))
    assert tracked_size_problem(authority, relative=Path("analyses/authority.json")) is None
    authority.write_bytes(b" " * (MAX_TRACKED_JSON_BYTES + 1))
    assert tracked_size_problem(authority, relative=Path("analyses/authority.json")) is None
    authority.write_bytes(b" " * (MAX_TRACKED_TEXT_BYTES + 1))
    assert "bytes" in tracked_size_problem(authority, relative=Path("analyses/authority.json"))


def test_analysis_layout_excludes_publication_sources():
    assert not (ROOT / "docs/scientific/notebook").exists()
    for retired in ("docs/scientific/latex", "docs/scientific/writing/STYLE.md"):
        assert not (ROOT / retired).exists()
    assert (ROOT / "analyses/amines/notebook.qmd").is_file()
