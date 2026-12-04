"""Render PDFs to disposable PNGs and compare corresponding pages."""

import json
import shutil
import subprocess
from pathlib import Path
from tempfile import mkdtemp

from PIL import Image, ImageChops


def render_pdf(pdf: Path, prefix: Path) -> list[Path]:
    renderer = shutil.which("pdftoppm")
    if renderer is None:
        raise RuntimeError("Install Poppler (pdftoppm) to preview PDFs.")
    subprocess.run([renderer, "-r", "120", "-png", str(pdf.resolve()), str(prefix)], check=True)
    pages = sorted(prefix.parent.glob(f"{prefix.name}-*.png"))
    if not pages:
        raise RuntimeError(f"No pages rendered from {pdf}")
    return pages


def compare_page(before: Path, after: Path, diff: Path) -> dict:
    with Image.open(before) as a, Image.open(after) as b:
        if a.size != b.size:
            return {"before_size": a.size, "after_size": b.size}
        delta = ImageChops.difference(a.convert("RGB"), b.convert("RGB"))
        red, green, blue = delta.split()
        pixel_max = ImageChops.lighter(ImageChops.lighter(red, green), blue)
        changed = a.width * a.height - pixel_max.histogram()[0]
        delta.save(diff)
        return {"changed_pixels": changed, "total_pixels": a.width * a.height, "diff": diff.name}


def preview(pdfs: list[Path]) -> None:
    scratch = Path(mkdtemp(prefix="amine-displays-"))
    renders = [render_pdf(pdf, scratch / f"render-{i}") for i, pdf in enumerate(pdfs, 1)]
    report = {"directory": str(scratch), "renders": [[p.name for p in pages] for pages in renders]}
    if len(renders) == 2:
        report["pages"] = [
            {"page": i, **compare_page(before, after, scratch / f"diff-{i}.png")}
            for i, (before, after) in enumerate(zip(*renders), 1)
        ]
        report["unpaired_pages"] = abs(len(renders[0]) - len(renders[1]))
    print(json.dumps(report, indent=2))
