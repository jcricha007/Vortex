import hashlib
import io
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from zipfile import ZipFile

from vortex.handoff import checked, import_bundle


class HandoffTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def bundle(self,name="Import-checks.json",body=b"{}",sha=None):
        buf = io.BytesIO()
        with ZipFile(buf,"w") as z:
            z.writestr("example/"+name,body)
            z.writestr("example/SHA256SUMS",(sha or hashlib.sha256(body).hexdigest())+"  "+name+"\n")
        buf.seek(0)
        return buf

    def test_manifest_integrity(self):
        with ZipFile(self.bundle()) as z:
            self.assertEqual(checked(z),("example/",1))
        for buf in (self.bundle("../other"),self.bundle(sha="0"*64)):
            with ZipFile(buf) as z, self.assertRaises(ValueError):
                checked(z)
        buf = self.bundle()
        with ZipFile(buf,"a") as z:
            z.writestr("unlisted",b"other")
        with ZipFile(buf) as z,self.assertRaisesRegex(ValueError,"cover"):
            checked(z)

    def test_no_partial_or_escaping_output(self):
        path = self.root/"in.zip"
        out = self.root/"out"
        for name in ("../escape","nul","a:b","file."):
            index = dict(schema="vortex.katana/1",cases=[{"name":name}])
            path.write_bytes(self.bundle(body=json.dumps(index).encode()).getvalue())
            with self.assertRaisesRegex(ValueError,"case path"):
                import_bundle(path,out)
            self.assertFalse(out.exists())
        out.mkdir()
        with self.assertRaisesRegex(ValueError,"unused"):
            import_bundle(path,out)

    @unittest.skipUnless(os.getenv("VORTEX_KATANA_HANDOFF"),"optional native DF-01 handoff")
    def test_native_bundle(self):
        path = Path(os.environ["VORTEX_KATANA_HANDOFF"])
        out = self.root/"checked"
        report = import_bundle(path,out,native=True)
        self.assertEqual(report,json.loads((out/"handoff.json").read_bytes()))
        self.assertEqual(len(report["cases"]),4)
        self.assertEqual(sum(r["effective_profiles"] for r in report["cases"]),48)
        self.assertFalse(list(out.rglob("*.py")))
        self.assertEqual(len(list(out.rglob("source.katana"))),4)
        # Recompute the outer inventory after changing an internal normalized
        # coordinate. The independent profile index must still catch the edit.
        with ZipFile(path) as z:
            data = {n:z.read(n) for n in z.namelist()}
        dat = next(n for n in data if n.endswith(".dat"))
        data[dat] += b"\n"
        manifest = next(n for n in data if n.endswith("SHA256SUMS"))
        base = manifest[:-len("SHA256SUMS")]
        data[manifest] = "".join(hashlib.sha256(b).hexdigest()+"  "+n[len(base):]+"\n"
                                 for n,b in data.items() if n!=manifest).encode()
        with ZipFile(self.root/"edited.zip","w") as z:
            for n,b in data.items():
                z.writestr(n,b)
        with self.assertRaisesRegex(ValueError,"profile identity"):
            import_bundle(self.root/"edited.zip",self.root/"second")
        self.assertFalse((self.root/"second").exists())
