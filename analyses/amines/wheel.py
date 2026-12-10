"""Identity of the installed Engine from the locked wheel."""

from functools import cache
from hashlib import sha256
from importlib.util import find_spec
from os import getpid
from pathlib import Path
from zipfile import ZipFile
import tomllib

ROOT = Path(__file__).resolve().parents[2]
# Fits retained on Engine c8867574 keep that wheel. Their replay on the locked 38fba6d4 wheel is in
# results/shared/wheel-qualification-38fba6d4/README.md. Map each qualified evaluator wheel to the
# earlier fit wheels it is verified to replay.
REPLAYED = {
    "9a87674e7e384c9320a3a021fee9c92f5593311d6382e9fbf96fa248c570def1": frozenset(
        {"48309bb7e9ccbab1f436c4e294a873e745c368bbe57e8cf14f113ad75cbb574c"}
    ),
    # Issue #482 records the direct replays at the unchanged historical endpoints.
    "9be64841c8587d7e7625a1941670afa978057e04bf1eea4c2ba33aad32afea08": frozenset(
        {
            "48309bb7e9ccbab1f436c4e294a873e745c368bbe57e8cf14f113ad75cbb574c",
            "9a87674e7e384c9320a3a021fee9c92f5593311d6382e9fbf96fa248c570def1",
        }
    ),
}


def verify():
    return _verify(getpid())


def evaluates(wheel):
    """Whether the locked wheel may evaluate an endpoint fitted on this wheel."""
    locked = verify()
    return wheel == locked or wheel in REPLAYED.get(locked, ())


def locked_archive():
    with (ROOT / "uv.lock").open("rb") as lock:
        (package,) = (p for p in tomllib.load(lock)["package"] if p["name"] == "epcsaft")
    path = ROOT / package["source"]["path"]
    (entry,) = (w for w in package["wheels"] if w.get("filename") == path.name)
    return path, entry["hash"]


def engine_commit():
    return locked_archive()[0].parent.name.removeprefix("main-")


@cache
def _verify(pid):
    path, expected = locked_archive()
    digest = sha256(path.read_bytes()).hexdigest()
    if expected != f"sha256:{digest}":
        raise RuntimeError(f"Engine archive differs from uv.lock: {path}")
    module = find_spec("epcsaft")
    if module is None or module.origin is None:
        raise RuntimeError("Install the locked Engine with uv run --locked")
    installed = Path(module.origin).parent.parent
    with ZipFile(path) as archive:
        for name in archive.namelist():
            if name.startswith(("epcsaft/", "epcsaft.libs/")) and not name.endswith("/"):
                if archive.read(name) != (installed / name).read_bytes():
                    raise RuntimeError(f"Installed Engine differs from the locked wheel: {name}")
    return digest
