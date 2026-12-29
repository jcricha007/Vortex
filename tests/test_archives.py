import json
import unittest
import zipfile

from tools.check_studies import FOLDER,LATEST,recompute,validate,verify


class ArchiveTests(unittest.TestCase):
    def test_inventory_and_results(self):
        validate()

    def test_reject_modified_scores_and_digests(self):
        with zipfile.ZipFile(FOLDER/LATEST) as archive:
            report=json.loads(archive.read("02-test/APC/campaign.json"))
        report["statistics"]["camber"]["prop_CT"]["mae"]=0.
        with self.assertRaisesRegex(ValueError,"paired"):
            recompute(report)
        path=FOLDER/LATEST
        with self.assertRaisesRegex(ValueError,"Changed"):
            verify(path,dict(bytes=path.stat().st_size,sha256="0"*64))
