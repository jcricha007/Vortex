import base64
import csv
import io
import json
import shutil
import subprocess
import tempfile
import threading
import unittest
import zipfile
from contextlib import redirect_stderr, redirect_stdout
from dataclasses import replace
from http.client import HTTPConnection
from pathlib import Path

from vortex.__main__ import main
from vortex.case import Case, katana_sections, pyhyp_planform
from vortex.output import archive, records
from vortex.server import Handler, ThreadingHTTPServer
from vortex.solver import Run


EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "hover.json"
CASE = replace(Case.read(EXAMPLE), cells_per_radius=8, max_steps=30)
STATIONS = ("radius_fraction,chord_mm,thickness_ratio,twist_deg,sweep_mm,dihedral_mm\n"
            "0.2,150,0.12,4,0,0\n1,120,0.10,-2,30,0\n")
ROTOR = ("R 0.25 # metre\nnBlades 3\nrootCut 0.2\nnLayers 20\nSECTIONS\n"
         "0.12 0.03 10 0 naca0012\n1 0.02 10 0.005 airfoil/unused.dat\n")


class CaseTests(unittest.TestCase):
    def test_invalid_cases(self):
        for key, bad in [
            ("name", ""), ("blade_count", True), ("rpm", -1), ("rpm", 99999),
            ("axial_m_s", -1), ("radius_m", float("nan")), ("density_kg_m3", float("inf")),
            ("cells_per_radius", 3), ("max_steps", 2.5), ("schema", "vortex.case/0"),
            ("sections", [[.5, .1, 0], [.4, .1, 0], [1, .1, 0]]),
            ("sections", [[.2, .1, 0], [.9, .1, 0]]),
            ("sections", [[.2, 1000, 0], [1, 1000, 0]]),
            ("polar", [[0, 0, -.1], [10, 1, .1]]), ("unknown", 1),
        ]:
            with self.subTest(key=key, bad=bad), self.assertRaises(ValueError):
                Case.parse({**CASE.data(), key: bad})

    def test_katana_conversion_and_collective_once(self):
        rows, notes = katana_sections("\ufeff"+STATIONS)
        case = replace(CASE, sections=rows, source_notes=notes)
        self.assertEqual(case.sections[0], (0.2, 0.15, 4))
        self.assertIn("sweep", notes[1])
        data = Run(case).sample()
        expected = [12 - 6 * (x - 0.2) / 0.8 for x in data["r_over_R"]]
        for a, b in zip(data["pitch_deg"], expected):
            self.assertAlmostEqual(a, b)

    def test_malformed_station_file(self):
        for text in ["a,b,c", STATIONS.replace("150", "NaN"), STATIONS+"1,2\n",
                     STATIONS.replace("twist_deg", "chord_mm")]:
            with self.assertRaises(ValueError):
                katana_sections(text)

    def test_inboard_geometry_retained_only_outboard_loaded(self):
        case = replace(CASE, sections=((0, .1, -20), (.1, .18, 0), (1, .16, 0)),
                       root_cutout=.15)
        run = Run(case)
        self.assertEqual(case.sections[0][0], 0)
        self.assertAlmostEqual(run.disk.dr.sum(), case.radius_m * .85)
        self.assertGreater(run.disk.r.min(), .15 * case.radius_m)
        with self.assertRaisesRegex(ValueError, "solidity"):
            replace(case, sections=((0, 1, 0), (1, .16, 0)))

    def test_pyhyp_pitch_and_overrides(self):
        planform = pyhyp_planform(ROTOR)
        case = replace(CASE, **planform)
        self.assertEqual((case.blade_count, case.radius_m, case.root), (3, .25, .2))
        self.assertEqual(case.collective_deg, 0)
        self.assertAlmostEqual(Run(case).sample()["pitch_deg"][0], 10)
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()):
            base = Path(tmp)
            (base / "plan.dat").write_text(ROTOR)
            args = ["run", str(EXAMPLE), "--out", str(base / "trial"), "--pyhyp",
                    str(base / "plan.dat"), "--max-steps", "1", "--blades", "2"]
            self.assertEqual(main(args), 2)
            result = Case.read(base / "trial" / "case.json")
            self.assertEqual(result.collective_deg, 0)
            self.assertEqual(result.blade_count, 2)

    def test_reject_incomplete_pyhyp(self):
        for text in ("R 1\n", "R 2\n" + ROTOR, ROTOR.replace("0.12", "NaN"),
                     ROTOR.replace("10 0 naca0012", "10 0")):
            with self.assertRaises(ValueError):
                pyhyp_planform(text)

    def test_record_round_trip_and_vtk_order(self):
        result = Run(CASE).solve()
        data = records(result)
        self.assertEqual(Case.parse(json.loads(data["case.json"])), CASE)
        self.assertFalse(json.loads(data["summary.json"])["summary"]["converged"])
        self.assertIn("DIMENSIONS 72 24 1", data["field.vtk"])
        self.assertIn("POINT_DATA 1728", data["field.vtk"])
        lines = data["field.vtk"].splitlines()
        first = lines.index("VECTORS velocity_m_s double") + 1
        for i, j in [(0, 0), (5, 25), (23, 71)]:
            xyz = [float(x) for x in lines[first + i * 72 + j].split()]
            for v, k in zip(xyz, ("axial_m_s", "radial_m_s", "swirl_m_s")):
                self.assertAlmostEqual(v, result["field"][k][i][j], places=8)
        with zipfile.ZipFile(io.BytesIO(archive(result))) as z:
            self.assertEqual(set(z.namelist()), set(data))
            for file in data:
                self.assertEqual(z.read(file).decode(), data[file])

    def test_cli_sweep_no_clobber(self):
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
            root = Path(tmp)
            station_file = root / "stations.csv"
            station_file.write_text(STATIONS, encoding="utf-8")
            args = ["run", str(EXAMPLE), "--out", str(root / "out"), "--max-steps", "2",
                    "--stations", str(station_file), "--cells", "8", "--rpm", "900", "1100"]
            self.assertEqual(main(args), 2)
            with (root / "out/sweep.csv").open(encoding="utf-8") as f:
                rows = list(csv.DictReader(f))
            self.assertEqual([float(row["rpm"]) for row in rows], [900, 1100])
            self.assertEqual(Case.read(root / "out/point-002/case.json").sections[0][1], .15)
            self.assertEqual(main(args), 1)
            self.assertTrue((root / "out/point-001/field.vtk").exists())


class ServerTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        cls.thread = threading.Thread(target=cls.server.serve_forever, daemon=True)
        cls.thread.start()

    @classmethod
    def tearDownClass(cls):
        cls.server.shutdown()
        cls.server.server_close()
        cls.thread.join()

    def request(self, path, data=None, **headers):
        conn = HTTPConnection("127.0.0.1", self.server.server_port, timeout=60)
        try:
            if data is None:
                conn.request("GET", path, headers=headers)
            else:
                conn.request("POST", path, json.dumps(data),
                             {"Content-Type": "application/json", **headers})
            response = conn.getresponse()
            return response.status, response.read()
        finally:
            conn.close()

    def test_saved_case_launch(self):
        from vortex.server import install_case
        suffix=install_case(self.server,CASE.data())
        self.assertRegex(suffix,r"^#case=[A-Za-z0-9_-]{32}$")
        route="/startup/"+suffix.split("=")[1]
        self.assertEqual(Case.parse(json.loads(self.request(route)[1])),CASE)
        self.assertEqual(self.request(route,Origin="http://other.invalid")[0],403)
        self.assertEqual(self.request("/startup/wrong")[0],404)

    def test_assets_and_restricted_origin(self):
        for path in ["/", "/app.js", "/plots.js", "/scene.js", "/controls.js", "/study.js", "/style.css",
                       "/spectrum.js", "/measure.js", "/hover.json", "/propeller.json", "/coaxial.json"]:
            self.assertEqual(self.request(path)[0], 200)
        self.assertEqual(self.request("/../README.md")[0], 404)
        self.assertEqual(self.request("/", Host="other.invalid")[0], 403)
        self.assertEqual(self.request("/solve", {}, Origin="https://other.invalid")[0], 403)

    def test_validation_and_station_routes(self):
        self.assertIn("error", json.loads(self.request("/validate", {})[1]))
        stations = json.loads(self.request("/stations", STATIONS)[1])
        self.assertEqual(stations["sections"][1][1], 0.12)
        planform = json.loads(self.request("/pyhyp", ROTOR)[1])
        self.assertEqual(planform["root_cutout"], 0.2)
        self.assertEqual(Case.parse(json.loads(self.request("/validate", CASE.data())[1])["case"]), CASE)

    def test_streamed_result_and_download(self):
        status, body = self.request("/solve", CASE.data())
        self.assertEqual(status, 200)
        progress, done = [json.loads(line) for line in body.splitlines()]
        self.assertEqual(progress["step"], 25)
        self.assertFalse(done["result"]["summary"]["converged"])
        with zipfile.ZipFile(io.BytesIO(base64.b64decode(done["archive"]))) as z:
            self.assertEqual(json.loads(z.read("summary.json"))["summary"], done["result"]["summary"])

    def test_geometry_without_solver(self):
        status, body = self.request("/geometry", CASE.data())
        self.assertEqual(status, 200)
        response = json.loads(body)
        self.assertTrue(response["report"]["stages"][0]["closed_oriented"])
        with zipfile.ZipFile(io.BytesIO(base64.b64decode(response["archive"]))) as z:
            self.assertEqual(json.loads(z.read("geometry.json")), response["report"])
            self.assertNotIn("field.vtk", z.namelist())

    def test_study_routes_and_saved_point(self):
        request = dict(case=CASE.data(),plan=dict(axes={"rpm":[0,1250]}))
        _, body = self.request("/study",request)
        events = [json.loads(line) for line in body.splitlines()]
        self.assertEqual([e["row"]["status"] for e in events if "row" in e],["failed","unsettled"])
        self.assertIn("delta_power_W",events[-1]["csv"])
        self.assertEqual(json.loads(self.request("/study-plan",request)[1])["total"],2)
        point = json.loads(self.request("/study-point",dict(request,point=2))[1])
        self.assertEqual(point["case"]["rpm"],1250)
        self.assertFalse(point["case"]["wake_enabled"])
        self.assertIn("error",json.loads(self.request("/study-point",dict(request,point=3))[1]))

    def test_unconverged_trim_rejected(self):
        settings = dict(control="rpm",metric="thrust_N",target=400,tolerance=1,low=900,high=1250)
        _, body = self.request("/trim",dict(case=CASE.data(),settings=settings))
        events=[json.loads(line) for line in body.splitlines()]
        self.assertEqual(events[0]["trial"],1)
        self.assertIn("step limit",events[-1]["error"])

    @unittest.skipUnless(shutil.which("node"),"Node is optional")
    def test_workbench_http(self):
        version = subprocess.check_output(["node", "-v"], text=True)
        if int(version.strip().lstrip("v").split(".")[0]) < 23:
            self.skipTest("The JavaScript module tests need Node 23 or later")
        script = Path(__file__).with_name("workbench.mjs")
        # One process now drives multiple studies, a replay and two iterative trims.
        # The JS harness also watches progress during each asynchronous solve.
        subprocess.run(["node", str(script), f"http://127.0.0.1:{self.server.server_port}"],
                       check=True,timeout=480)

    def test_wake_workbench(self):
        case = replace(Case.read(EXAMPLE.with_name("coaxial.json")), cells_per_radius=8)
        status, body = self.request("/wake", case.data())
        self.assertEqual(status, 200)
        done = json.loads(body.splitlines()[-1])
        result = done["result"]
        self.assertEqual(len(result["wake"]["stages"]), 2)
        with zipfile.ZipFile(io.BytesIO(base64.b64decode(done["archive"]))) as z:
            self.assertEqual(json.loads(z.read("wake.json")), result["wake"])
            self.assertEqual(json.loads(z.read("wake-spectrum.json")), result["spectrum"])
            self.assertEqual(json.loads(z.read("blade-loads.json")), result["blade_loads"])
            self.assertIn("blade-cuts.csv", z.namelist())
            self.assertIn("wake.vtk", z.namelist())
        if shutil.which("node"):
            version = subprocess.check_output(["node", "-v"], text=True)
            if int(version.strip().lstrip("v").split(".")[0]) >= 23:
                script = Path(__file__).with_name("scene.mjs")
                subprocess.run(["node", str(script)], input=json.dumps(result).encode(), check=True, timeout=45)
                subprocess.run(["node", str(script.with_name("controls.mjs"))], check=True, timeout=20)
