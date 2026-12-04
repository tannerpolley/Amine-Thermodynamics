import json
import os
import shutil
import subprocess
from pathlib import Path

import pytest
from matplotlib.figure import Figure
from PIL import Image

import check_manuscript_freshness as freshness
import project_paths
from analyses.amines.display_preview import compare_page, preview
from check_doc_paths import resolves
from check_latex_hygiene import prose_rules, scan


def test_freshness_compares_hashes_not_timestamps(tmp_path, monkeypatch):
    source, pdf, log, receipt = (tmp_path / name for name in ("main.tex", "main.pdf", "main.log", "receipt.json"))
    for path in (source, pdf, log):
        path.write_text(path.name)
    for name, path in {
        "ROOT": tmp_path, "PDF_PATH": pdf, "LOG_PATH": log,
        "BLG_PATH": tmp_path / "main.blg", "RECEIPT_PATH": receipt,
    }.items():
        monkeypatch.setattr(freshness, name, path)
    monkeypatch.setattr(freshness, "manuscript_inputs", lambda document: [source])
    monkeypatch.setattr("sys.argv", ["check_manuscript_freshness", "--write-receipt"])
    assert freshness.main() == 0

    os.utime(pdf, ns=(1, 1))
    monkeypatch.setattr("sys.argv", ["check_manuscript_freshness"])
    assert freshness.main() == 0
    source.write_text("edited")
    with pytest.raises(RuntimeError, match="input_sha256"):
        freshness.main()
    log.write_text("Citation demo undefined")
    with pytest.raises(RuntimeError, match="undefined citations"):
        freshness.main()


def test_latex_hygiene_reports_labels_and_locators_with_scoped_exceptions():
    path = "docs/scientific/latex/main.tex"
    context = "## Prose avoid rules\n| provisional | result | meaning | *.tex | provisional value | decision |"
    content = (
        r"\newcommand{\sample}[1]{#1}% F3"
        "\nThe provisional value and the provisional fit F2 A4 PAS′ M3, #456, "
        "a01bc34, /home/" "example/project and docs/work.md."
    )
    findings = scan(path, content, list(prose_rules(context)))
    assert [match["text"] for match in findings] == [
        "F2", "A4", "PAS′", "M3", "#456", "a01bc34", "/home/" "example/project", "docs/work.md.", "provisional",
    ]
    assert {match["line"] for match in findings} == {2}
    assert scan("another.txt", "provisional", list(prose_rules(context))) == []
    assert [item["rule"] for item in scan(path, "commit deadbeef " + "a" * 64, [])] == [
        "commit-or-hash", "commit-or-hash",
    ]


@pytest.mark.skipif(not shutil.which("pdftoppm"), reason="Poppler is required for PDF preview")
def test_pdf_preview_compares_rendered_pixels(tmp_path, capsys):
    first, second = tmp_path / "first.pdf", tmp_path / "second.pdf"
    Figure(figsize=(0.5, 0.5), facecolor="white").savefig(first)
    Figure(figsize=(0.5, 0.5), facecolor="black").savefig(second)
    preview([first, first])
    report = json.loads(capsys.readouterr().out)
    scratch = Path(report["directory"])
    try:
        assert report["pages"][0]["changed_pixels"] == 0
        preview([first, second])
        changed_report = json.loads(capsys.readouterr().out)
        diff_dir = Path(changed_report["directory"])
        try:
            page = changed_report["pages"][0]
            assert page["changed_pixels"] == page["total_pixels"] > 0
            assert (diff_dir / page["diff"]).is_file()
        finally:
            shutil.rmtree(diff_dir)
    finally:
        shutil.rmtree(scratch)


def test_compare_reports_page_size_changes(tmp_path):
    before, after, diff = (tmp_path / name for name in ("before.png", "after.png", "diff.png"))
    Image.new("RGB", (2, 1)).save(before)
    Image.new("RGB", (3, 1)).save(after)
    assert compare_page(before, after, diff) == {"before_size": (2, 1), "after_size": (3, 1)}


def test_document_paths_accept_repo_files_and_ignore_generated_local_docs(tmp_path, monkeypatch):
    doc = project_paths.ROOT / "README.md"
    assert resolves(doc, "docs/scientific/CONTEXT.md#owners", link=True)
    assert resolves(doc, "literature/README.md", link=True)
    assert not resolves(doc, "docs/scientific/CONTXET.md", link=True)

    # Fresh clone check: directory-only .gitignore rule `/literature/` with no directory on disk.
    subprocess.run(["git", "init", "-b", "main"], cwd=tmp_path, check=True, capture_output=True)
    (tmp_path / ".gitignore").write_text("/literature/\n", encoding="utf-8")
    (tmp_path / "README.md").write_text("", encoding="utf-8")
    import check_doc_paths
    monkeypatch.setattr(project_paths, "ROOT", tmp_path)
    monkeypatch.setattr(check_doc_paths, "ROOT", tmp_path)
    assert check_doc_paths.resolves(tmp_path / "README.md", "literature/", link=False)
    assert check_doc_paths.resolves(tmp_path / "README.md", "literature/README.md", link=True)
    assert not check_doc_paths.resolves(tmp_path / "README.md", "missing/", link=False)


def test_change_set_includes_branch_index_and_worktree(tmp_path, monkeypatch):
    def git(*args):
        subprocess.run(["git", *args], cwd=tmp_path, check=True, capture_output=True)

    monkeypatch.setattr(project_paths, "ROOT", tmp_path)
    monkeypatch.delenv("PROJECT_DIFF_BASE", raising=False)
    git("init", "-b", "main")
    git("config", "user.name", "Project check test")
    git("config", "user.email", "test@example.invalid")
    for filename in ("legacy", "editable", "deleted"):
        (tmp_path / filename).touch()
    git("add", ".")
    git("commit", "-m", "Baseline")
    git("checkout", "-b", "topic")
    (tmp_path / "branch").touch()
    git("add", "branch")
    git("commit", "-m", "Branch change")
    (tmp_path / "editable").write_text("updated")
    (tmp_path / "staged").touch()
    git("add", "staged")
    (tmp_path / "untracked").touch()
    (tmp_path / "deleted").unlink()
    assert project_paths.changed_files() == list(map(Path, ("branch", "editable", "staged", "untracked")))
