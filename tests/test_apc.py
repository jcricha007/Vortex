from dataclasses import replace
import unittest

from vortex.apc import differences, parse, profiles
from vortex.propbench import geometry

PE0 = """Sample
STATION CHORD PITCH PITCH PITCH SWEEP(Y) RAKE(Z) THICKNESS TWIST
(IN) (IN) (QUOTED) (LE-TE) (PRATHER) (IN) (IN) RATIO (DEG)
0 0.4 3 0 0 0 0 0.1 0
1 0.4 3 1.108 2 0 0 0.11 10
4 0.2 4 2.199 3 0 0 0.10 5

RADIUS: 4
HUBRAD: .5
HUBTRA: 1
BLADES: 2
AIRFOIL1: 3.0, E63
AIRFOIL2: 4.0, APC12
"""


class APCTests(unittest.TestCase):
    def test_station_datum(self):
        case,info = parse(PE0)
        self.assertEqual(geometry(PE0,None,None,name="demo.PE0").sections,case.sections)
        self.assertAlmostEqual(case.radius_m,.1016)
        self.assertEqual(case.root,.25)
        self.assertEqual(case.sections[-1][-1],5)
        self.assertEqual(info["stations"][-1]["quoted_pitch_in"],4.)
        self.assertEqual(info["airfoils"][0],dict(profile="E63",r_R=.75))
        self.assertEqual(parse(PE0,root=.2)[0].root,.2)

    def test_deltas(self):
        case,_ = parse(PE0)
        rows = differences(case,replace(case,collective_deg=1.))
        self.assertEqual(len(rows),2)
        self.assertEqual(rows[0]["delta_total_pitch_deg"],-1.)
        self.assertAlmostEqual(rows[-1]["delta_chord_mm"],0.)
        with self.assertRaises(ValueError):
            differences(case,replace(case,radius_m=.25))

    def test_bad_data(self):
        for item in [PE0.replace("LE-TE","OTHER"),PE0.replace("2.199","9"),
                     PE0.replace("RADIUS: 4","RADIUS: 5"),PE0.replace(".11","nan"),
                     PE0.replace("BLADES: 2","BLADES: 2.1")]:
            with self.assertRaises(ValueError):
                parse(item)
        with self.assertRaises(ValueError):
            parse(PE0,root=.1)
        with self.assertRaises(ValueError):
            profiles(*parse(PE0.replace("APC12","unknown")),"")
