from copy import deepcopy
from hashlib import sha256
import unittest
from unittest.mock import patch

from vortex import campaign
from vortex.case import Case


class CampaignTests(unittest.TestCase):
    def test_wrong_revision_or_renamed_run_rejected(self):
        self.assertEqual(len(campaign.TABLES),9)
        with patch.dict(campaign.TABLES,{"a":sha256(b"x y 10").hexdigest()}):
            self.assertIn("10",campaign.verified("a","x   y\r\n10\n"))
            for name,data in [("a","x y 11"),("b","x y 10")]:
                with self.assertRaises(ValueError):
                    campaign.verified(name,data)

    def test_keep_exclusions_and_common_denominator(self):
        base=dict(source="test",sha256="same",case=Case.read("examples/propeller.json").data(),
                  rows=[dict(sample=i,quantity="prop_CT",measured=.1,error=e,rpm=4000,J=.1*i,
                             status="compared",within_band=None,uncertainty=None)
                        for i,e in enumerate([.01,.5])])
        other=deepcopy(base)
        other["rows"][1]["status"]="review"
        out=campaign.summarize([("test",base,other)])
        self.assertEqual(len(out["rows"]),4)
        self.assertEqual(out["coverage"][1]["review"],1)
        self.assertEqual(out["statistics"]["generic"]["prop_CT"]["mae"],.01)
        other["case"]["blade_count"]+=1
        with self.assertRaises(ValueError):
            campaign.summarize([("test",base,other)])
