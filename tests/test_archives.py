import csv
import io
import json
import unittest
import zipfile

from tools.check_studies import FOLDER,LATEST,PERFORMANCE,check_shaft,recompute,validate,verify


class ArchiveTests(unittest.TestCase):
    def test_inventory_and_results(self):
        validate()

    def test_reject_mismatched_shaft_results(self):
        with zipfile.ZipFile(FOLDER/LATEST) as baseline, zipfile.ZipFile(FOLDER/PERFORMANCE) as archive:
            report=json.loads(baseline.read("02-test/APC/campaign.json"))
            def read(name):
                return list(csv.DictReader(io.StringIO(archive.read("02-shaft/"+name+".csv").decode())))
            for field,wrong in (("common","invalid"),("rpm","2200"),("error_signed_Nm","1.")):
                rows=read("points")
                rows[0][field]=wrong
                with self.assertRaisesRegex(ValueError,"shaft"):
                    check_shaft(rows,read("scores"),report)

    def test_reject_modified_scores_and_digests(self):
        with zipfile.ZipFile(FOLDER/LATEST) as archive:
            report=json.loads(archive.read("02-test/APC/campaign.json"))
        report["statistics"]["camber"]["prop_CT"]["mae"]=0.
        with self.assertRaisesRegex(ValueError,"paired"):
            recompute(report)
        path=FOLDER/LATEST
        with self.assertRaisesRegex(ValueError,"Changed"):
            verify(path,dict(bytes=path.stat().st_size,sha256="0"*64))
