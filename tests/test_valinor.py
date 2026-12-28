import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from vortex.valinor import document, invoke, retrieve, startup, store, LIMIT


class ProjectTests(unittest.TestCase):
    def test_plain_case_and_refusals(self):
        self.assertEqual(startup(Path("examples/hover.json"),None)["rpm"],1250)
        for raw in (b"{}",b"[]",b'{"schema":"other"}',b" "* (LIMIT+1),b'{"value":NaN}'):
            with self.assertRaises(ValueError):
                document(raw)
        with patch.dict(os.environ,VORTEX_VALINOR_BRIDGE="relative.exe"):
            with self.assertRaisesRegex(ValueError,"absolute"):
                invoke("list",Path("demo.valinor"))
        with self.assertRaises(ValueError):
            startup(Path("examples/hover.json"),"wrong id")

    @unittest.skipUnless(os.environ.get("VORTEX_VALINOR_BRIDGE"),"requires local .NET project library")
    def test_native_exchange(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp)
            source,second,third,stale=[folder/(k+".valinor") for k in ("a","b","c","d")]
            case=Path("examples/hover.json")
            old=store("create",source,case)
            self.assertEqual(startup(source,None)["rpm"],1250)
            before=source.read_bytes()
            other=store("add",source,Path("examples/propeller.json"),second)
            self.assertEqual(source.read_bytes(),before)
            self.assertEqual(len(invoke("list",second)),2)
            with self.assertRaisesRegex(ValueError,"--document"):
                startup(second,None)
            revised=Path("examples/coaxial.json")
            new=store("revise",second,revised,third,old["id"],old["sequence"],old["digest"])
            self.assertEqual(new["id"],old["id"])
            self.assertEqual(new["sequence"],2)
            self.assertEqual(retrieve(second,old["id"]),case.read_bytes())
            self.assertEqual(retrieve(third,old["id"]),revised.read_bytes())
            self.assertEqual(retrieve(third,other["id"]),Path("examples/propeller.json").read_bytes())
            with self.assertRaisesRegex(ValueError,"Stale"):
                store("revise",third,case,stale,old["id"],old["sequence"],old["digest"])
            self.assertFalse(stale.exists())
            with self.assertRaises(ValueError):
                store("create",source,case)
