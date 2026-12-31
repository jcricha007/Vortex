"""Package just the five static mesh lists from the verified grad32 archive."""
import hashlib
import io
import json
import sys
import zipfile
from pathlib import Path

def package(bundle, dest):
    key = "OpenFOAM/08/grad32.zip"
    with zipfile.ZipFile(bundle) as archive:
        raw = archive.read(key)
        if hashlib.sha256(raw).hexdigest() != json.loads(archive.read("sha256.json"))[key]:
            raise ValueError("Unverified grad32 archive")
    with zipfile.ZipFile(io.BytesIO(raw)) as source, zipfile.ZipFile(dest, "x") as target:
        manifest = json.loads(source.read("manifest.json"))
        for name in ("case.json", "points", "faces", "owner", "neighbour", "boundary"):
            key = name if name == "case.json" else "constant/polyMesh/" + name
            data = source.read(key)
            if hashlib.sha256(data).hexdigest() != manifest[key]:
                raise ValueError(key)
            target.writestr(zipfile.ZipInfo(name), data, compress_type=zipfile.ZIP_LZMA)
    print(hashlib.sha256(Path(dest).read_bytes()).hexdigest())

if __name__ == "__main__":
    package(*sys.argv[1:])
