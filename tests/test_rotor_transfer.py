from dataclasses import replace
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

from vortex.anvil import quarter_chord
from vortex.case import Case
from vortex.rotor_transfer import assembly_balance,eligible,identify


class RotorTransferTests(unittest.TestCase):
    def setUp(self):
        self.c = replace(Case.read("examples/hover.json"),radius_m=1.,blade_count=3,
                         sections=((.2,.08,0.),(1.,.05,0.)),phase_deg=0.)

    def test_identify_rotated_root_by_projection(self):
        a = 2*np.pi/3
        span = np.array([-np.sin(a),np.cos(a),0.])
        chord = np.array([np.cos(a),np.sin(a),0.])
        mesh = SimpleNamespace(nodes=[span*.2,span*.2+.04*chord,span*.2+[0.,0.,.01],span],
                               face_regions=["side","root"])
        mesh.region_nodes = lambda k:[0,1,2] if k=="root" else [0,1,3]
        self.assertEqual(identify(mesh,self.c),(2,"root"))
        mesh.nodes[3]=.99*span
        with self.assertRaisesRegex(ValueError,"exactly one"):
            identify(mesh,self.c)

    def test_swept_quarter_chord_preserves_span(self):
        section = dict(leading_edge_index=0,trailing_edge_upper_index=1,trailing_edge_lower_index=2)
        pts = np.array([[[x,y,0.],[x,y-.1,.01],[x,y-.1,-.01]] for x,y in ((.2,.025),(1.,.075))])
        with patch("vortex.anvil._json",return_value=dict(sections=[section]*2)), \
                patch("vortex.surface.assembly",return_value=[pts]):
            rows = [dict(blade=1,r_m=.6)]
            # At the midpoint y = +25 mm in Vortex, hence KATANA x = -25 mm.
            np.testing.assert_allclose(quarter_chord(Path("."),self.c,rows),[[-.025,.6,0.]])
            pts[1,:,0]=.9
            with self.assertRaisesRegex(ValueError,"projected"):
                quarter_chord(Path("."),self.c,rows)

    def test_assembled_torque_sign_and_missing_blade(self):
        def audit(s):
            return dict(balance=dict(applied_force_N=[s,0.,10.],applied_moment_Nm=[s,0.,-.25]))
        pair=[audit(-1.),audit(1.)]
        self.assertEqual(assembly_balance(pair,20.,.5)["max_error"],0.)
        for cases,torque in ((pair,-.5),(pair[:1],.5)):
            with self.assertRaisesRegex(ValueError,"reactions"):
                assembly_balance(cases,20.,torque)

    def test_ineligible_source_stops_before_mapping(self):
        with TemporaryDirectory() as t:
            folder=Path(t)
            (folder/"map.json").write_text(json.dumps(dict(schema="vortex.hover-map/1",
                 rows=[dict(point="point-000",status="review")])))
            with self.assertRaisesRegex(ValueError,"review"):
                eligible(folder/"point-000",self.c)
