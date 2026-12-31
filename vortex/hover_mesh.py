"""Fixed fitted grid for the original analytic hover benchmark only."""
import hashlib
import io
import json
from pathlib import Path
import zipfile

from .case import Case

ARCHIVE = Path(__file__).with_name("hover_mesh.zip")
DIGEST = "930920de5a6b5293d1d0a09465d41ecc04bef405a195ba399845f78596d0be48"
NAME = "hover-grad32"
LISTS = ("points", "faces", "owner", "neighbour", "boundary")


def reference():
    data = ARCHIVE.read_bytes()
    if hashlib.sha256(data).hexdigest() != DIGEST:
        raise ValueError("Hover mesh digest mismatch")
    return zipfile.ZipFile(io.BytesIO(data))


def matches(case, resolution):
    if resolution != 8:
        return False
    with reference() as z:
        return case == Case.parse(json.loads(z.read("case.json")))


def install(out, report):
    case = Case.read(out / "case.json")
    if report["mesh_sha256"] != DIGEST or not matches(case, report["background_cells_R"]):
        raise ValueError("Hover case or grid changed after preparation")
    target = out / "constant/polyMesh"
    target.mkdir()
    with reference() as z:
        for name in LISTS:
            (target / name).write_bytes(z.read(name))
