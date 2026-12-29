import csv
import json
import math
import unittest

import numpy as np

from vortex.spectrum import analyze, files, spectrum


class SpectrumTests(unittest.TestCase):
    def test_bin_amplitude_and_ac_rms(self):
        for n in (99, 100):
            t = np.arange(n)/n
            signal = 40 + 3*np.sin(2*np.pi*4*t) - 2*np.cos(2*np.pi*6*t)
            s = spectrum(signal, 1/n)
            self.assertAlmostEqual(s["mean"], 40)
            self.assertAlmostEqual(s["rms_ac"], math.sqrt(6.5))
            self.assertAlmostEqual(s["peak_Hz"], 4)
            self.assertAlmostEqual(s["peak_amplitude"], 3)
            self.assertAlmostEqual(s["amplitude"][5], 2)

    def test_nyquist_constant_and_invalid(self):
        self.assertAlmostEqual(spectrum([2,-2]*20,.025)["peak_amplitude"], 2)
        self.assertAlmostEqual(spectrum(np.cos(2*np.pi*20*np.arange(41)/41), 1/41)["peak_amplitude"], 1)
        self.assertIsNone(spectrum([.1]*24, .1)["peak_Hz"])
        for samples, dt in (([1,2],0), ([1,np.nan],.5), ([],.1), ([[1,2]],.01)):
            with self.assertRaises(ValueError):
                spectrum(samples, dt)

    def history(self):
        wake = dict(dt_s=.01, steps_per_rev=100, revolutions=5, stages=[])
        for i, sign in enumerate((1,-1), 1):
            rows = []
            for j in range(501):
                pulse = 999 if j <= 300 else math.sin(2*math.pi*4*j/100)
                rows.append(dict(time_s=j*.01, thrust_N=40+sign*pulse, torque_Nm=sign*2,
                                 power_W=30+pulse, blade_1_N=20+sign*pulse/2))
            wake["stages"].append(dict(stage=i, history=rows, blade_passage_Hz=2, encounter_Hz=[4.1],
                                       truncated=False, polar_limited=False, thrust_drift=0, torque_drift=0))
        return wake

    def test_common_window_and_cancellation(self):
        wake = self.history()
        report, totals = analyze(wake)
        self.assertEqual(report["first_index"], 301)
        self.assertEqual(report["samples"], 200)
        self.assertEqual(report["resolution_Hz"], .5)
        self.assertEqual(report["frequency_Hz"][-1], 50)
        self.assertTrue(any("between bins" in w for w in report["warnings"]))
        s = report["channels"]
        self.assertAlmostEqual(s["R1_blade_1_N"]["peak_amplitude"], .5)
        self.assertAlmostEqual(s["R1_thrust_N"]["peak_amplitude"], 1)
        self.assertAlmostEqual(s["total_power_W"]["peak_amplitude"], 2)
        self.assertEqual(s["total_thrust_N"]["rms_ac"], 0)
        self.assertIsNone(s["total_torque_Nm"]["peak_Hz"])
        np.testing.assert_allclose(totals["thrust_N"], 80)
        data = files(wake)
        self.assertEqual(json.loads(data["wake-spectrum.json"]), report)
        row = list(csv.DictReader(data["wake-spectrum.csv"].splitlines()))[7]
        self.assertAlmostEqual(float(row["primary_order"]), 4)
        self.assertAlmostEqual(float(row["total_power_W"]), 2)
        self.assertEqual(len(data["loads-total.csv"].splitlines()), 502)

    def test_drift_and_time_grid(self):
        wake = self.history()
        s = wake["stages"][1]
        s.update(truncated=True, polar_limited=True, torque_drift=.025, encounter_Hz=[.1])
        warnings = " ".join(analyze(wake)[0]["warnings"])
        for text in ("over 1%", "left the interpolation", "section data limits", "two cycles"):
            self.assertIn(text, warnings)
        s["history"][3]["time_s"] = .035
        with self.assertRaisesRegex(ValueError, "time grid"):
            analyze(wake)
