import csv
import io
import json
import unittest
import zipfile

from tools.check_studies import FOLDER,LATEST,PERFORMANCE,check_shaft,recompute,validate,verify
from tools.check_refinement import ARCHIVE,check_interaction,check_rotors,check_parity
from tools.check_envelope import ARCHIVE as ENVELOPE,check_stages,check_transfer,check_flags
from tools.check_loading import ARCHIVE as LOADING,check_static,check_blade
from tools.check_rotating import ARCHIVE as ROTATING,check_mesh,check_coupled
from tools.check_engineering import ARCHIVE as ENGINEERING,check_orders,check_contact,check_history


class ArchiveTests(unittest.TestCase):
    def test_inventory_and_results(self):
        validate()

    def test_changed_crossing_contact_and_transient(self):
        with zipfile.ZipFile(FOLDER/ENGINEERING) as z:
            doc = json.loads(z.read("Swept/study.json"))
        d = doc["dynamics"][1]
        d["crossings"][0]["rpm"] += 1.
        with self.assertRaises(ValueError):
            check_orders(d)
        c = doc["preload"][0]
        c["bearing_force_N"][0] += 3
        with self.assertRaises(ValueError):
            check_contact(c)
        doc["transients"][1]["status"] = "screen"
        with self.assertRaises(ValueError):
            check_history(doc["transients"])

    def test_rotating_stale_comparison_and_load(self):
        with zipfile.ZipFile(FOLDER/ROTATING) as z, zipfile.ZipFile(FOLDER/LOADING) as earlier:
            doc=json.loads(z.read("Straight/comparison.json"))
            source=json.loads(earlier.read("Straight/rotor.json"))
        fixed=doc["fixed"]["attached"]
        fixed["levels"][-1]["change"]["pitch_delta_deg"]=.1
        with self.assertRaisesRegex(ValueError,"Refinement flag"):
            check_mesh(fixed)
        row=doc["coupled"][0]
        row["structure"]["root_moment_Nm"][2]*=-1
        with self.assertRaisesRegex(ValueError,"Torque reaction"):
            check_coupled(row,source)
        row["checkpoints"][0]["position_residual_R"]=.01
        with self.assertRaisesRegex(ValueError,"Coupling residual"):
            check_coupled(row,source)

    def test_reject_missing_motion_warning_or_bad_reaction(self):
        with zipfile.ZipFile(FOLDER/LOADING) as z:
            blade=json.loads(z.read("Swept/rotor.json"))["blades"][0]
            static=json.loads(z.read("Swept/static.json"))["blades"][0]
        with self.assertRaisesRegex(ValueError,"Large-motion"):
            check_static(dict(static,review_large_motion=False),blade)
        static["reactions"][1]*=-1
        with self.assertRaisesRegex(ValueError,"Clamp reaction"):
            check_static(static,blade)

    def test_reject_wrong_root_moment_and_duplicate_force(self):
        with zipfile.ZipFile(FOLDER/LOADING) as z, zipfile.ZipFile(FOLDER/ENVELOPE) as prior:
            doc=json.loads(z.read("Straight/rotor.json"))
            ref=json.loads(prior.read("05-transfer/Straight/rotor.json"))
            root=doc["loading"]["roots"][0]
            blade=doc["blades"][0]
            read=json.loads(z.read("Straight/readback.json"))[0]
            static=json.loads(z.read("Straight/static.json"))["blades"][0]
            def table(name):
                return [r for r in csv.DictReader(io.StringIO(z.read("Straight/"+name).decode())) if r["blade"]=="1"]
            args=(root,blade,ref["blades"][0],read,static,doc["loading"]["omega_rad_s"],
                  table("root-loads.csv"),table("sections.csv"))
        root["combined"]["flap_Nm"]*=-1
        with self.assertRaisesRegex(ValueError,"Root load"):
            check_blade(*args)
        root["combined"]["flap_Nm"]*=-1
        blade["balance"]["applied_force_N"][1]+=read["centrifugal"][1]
        with self.assertRaisesRegex(ValueError,"Duplicate"):
            check_blade(*args)

    def test_reject_scoring_unmatched_stages(self):
        with zipfile.ZipFile(FOLDER/ENVELOPE) as z:
            trials=json.loads(z.read("01-coaxial/trials.json"))
        next(t["row"] for t in trials if t["row"]["variant"]=="root0.18")["upper_bias_pct"]=0.
        with self.assertRaisesRegex(ValueError,"withheld"):
            check_stages(trials)

    def test_reject_changed_assembled_torque(self):
        with zipfile.ZipFile(FOLDER/ENVELOPE) as z:
            doc=json.loads(z.read("05-transfer/Swept/rotor.json"))
            base=json.loads(z.read("04-maps/trials.json"))["Swept"][0]
            review=json.loads(z.read("04-maps/Swept/map.json"))
        doc["balance"]["expected"][-1]*=-1
        with self.assertRaisesRegex(ValueError,"Rotor balance"):
            check_transfer(doc,base,review)

    def test_reject_missed_tip_query(self):
        with zipfile.ZipFile(FOLDER/ENVELOPE) as z:
            frames=json.loads(z.read("04-maps/trials.json"))["Tail-2B"]
            req=json.loads(z.read("04-maps/Tail-2B/targets.json"))
            flags=list(csv.DictReader(io.StringIO(z.read("04-maps/Tail-2B/flags.csv").decode())))
        req["requested_Re"]=[50000]
        with self.assertRaisesRegex(ValueError,"misses"):
            check_flags(flags,req,frames)

    def test_withhold_start_sensitive_ratios(self):
        with zipfile.ZipFile(FOLDER/ARCHIVE) as z:
            report=json.loads(z.read("03-coaxial/grid10.json"))
        report["rows"][0]["thrust_ratio"]=1.
        with self.assertRaisesRegex(ValueError,"withheld"):
            check_interaction(report)

    def test_reject_inconsistent_strip_load_and_interpolation(self):
        with zipfile.ZipFile(FOLDER/ARCHIVE) as z:
            for key,reason in (("dT_N","integrated loads"),("Cd_direct","interpolation error")):
                cases=json.loads(z.read("02-reynolds/screens.json"))
                cases[0]["queries"][0][key]+=1.
                with self.assertRaisesRegex(ValueError,reason):
                    check_rotors(cases)

    def test_reject_missing_backend_comparison(self):
        with zipfile.ZipFile(FOLDER/ARCHIVE) as z:
            report=json.loads(z.read("03-coaxial/grid40.json"))
            rows=list(csv.DictReader(io.StringIO(z.read("04-performance/settled.csv").decode())))
        with self.assertRaisesRegex(ValueError,"missing solver"):
            check_parity(rows[:-1],report)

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
