"""Loopback-only workbench. No user-supplied filesystem paths or remote assets."""
import base64
import csv
import json
import threading
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

from .case import Case, katana_sections, pyhyp_planform
from .output import pack, records
from .solver import Run
from .polars import read_grid

ROOT = Path(__file__).resolve().parent
ASSETS = {
    "/": ("text/html", ROOT / "ui" / "index.html"),
    "/style.css": ("text/css", ROOT / "ui" / "style.css"),
    "/review.js": ("text/javascript", ROOT / "ui" / "review.js"),
    "/app.js": ("text/javascript", ROOT / "ui" / "app.js"),
    "/plots.js": ("text/javascript", ROOT / "ui" / "plots.js"),
    "/scene.js": ("text/javascript", ROOT / "ui" / "scene.js"),
    "/controls.js": ("text/javascript", ROOT / "ui" / "controls.js"),
    "/study.js": ("text/javascript", ROOT / "ui" / "study.js"),
    "/measure.js": ("text/javascript", ROOT / "ui" / "measure.js"),
    "/flight.js": ("text/javascript", ROOT / "ui" / "flight.js"),
    "/optimize.js": ("text/javascript", ROOT / "ui" / "optimize.js"),
    "/schedule.js": ("text/javascript", ROOT / "ui" / "schedule.js"),
    "/spectrum.js": ("text/javascript", ROOT / "ui" / "spectrum.js"),
    "/hover.json": ("application/json", ROOT.parent / "examples" / "hover.json"),
    "/nagashima.json": ("application/json", ROOT.parent / "examples" / "nagashima.json"),
    "/coaxial.json": ("application/json", ROOT.parent / "examples" / "coaxial.json"),
    "/propeller.json": ("application/json", ROOT.parent / "examples" / "propeller.json"),
}
ACTIVE = threading.Lock()
LIMIT = 6 * 1024 * 1024
ERRORS = (ValueError, ArithmeticError, csv.Error, RecursionError)


class Handler(BaseHTTPRequestHandler):
    timeout = 10

    def allowed(self):
        host = f"127.0.0.1:{self.server.server_port}"
        return self.headers.get("Host") == host and self.headers.get("Origin") in (None, "http://" + host)

    def start(self, kind, size=None):
        self.send_response(200)
        self.send_header("Content-Type", kind + "; charset=utf-8")
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Content-Security-Policy", "default-src 'self'; frame-ancestors 'none'; "
                         "object-src 'none'; base-uri 'none'; img-src 'self' data:")
        if size is not None:
            self.send_header("Content-Length", str(size))
        self.end_headers()

    def do_GET(self):
        if not self.allowed():
            return self.send_error(403)
        if self.path==getattr(self.server,"case_path",None):
            payload = self.server.case_payload
            self.start("application/json",len(payload))
            self.wfile.write(payload)
            return
        if self.path not in ASSETS:
            return self.send_error(404)
        kind, path = ASSETS[self.path]
        body = path.read_bytes()
        self.start(kind, len(body))
        self.wfile.write(body)

    def event(self, **payload):
        line = json.dumps(payload, allow_nan=False, separators=(",", ":")) + "\n"
        self.wfile.write(line.encode())

    def do_POST(self):
        if not self.allowed() or self.headers.get_content_type() != "application/json":
            return self.send_error(403)
        if self.path not in ("/solve", "/wake", "/stations", "/pyhyp", "/validate", "/polar",
                             "/geometry", "/trim", "/study", "/study-point", "/study-plan", "/measure", "/interaction",
                             "/airfoil", "/katana", "/flight", "/optimize", "/prop-geometry", "/schedule"):
            return self.send_error(404)
        try:
            length = int(self.headers.get("Content-Length", "0"))
        except ValueError:
            return self.send_error(400)
        if not 0 < length <= LIMIT or "Transfer-Encoding" in self.headers:
            return self.send_error(413)
        body = self.rfile.read(length)
        self.start("application/x-ndjson")
        try:
            data = json.loads(body)
            if self.path == "/prop-geometry":
                from .propbench import geometry
                if not isinstance(data, dict):
                    raise ValueError("Supply geometry, diameter and blade count")
                prop = geometry(data.get("text"), data.get("diameter_m"), data.get("blades"),
                                name=data.get("name", "Imported propeller"))
                return self.event(case=prop.data())
            if self.path == "/airfoil":
                from .airfoil import generate
                if not isinstance(data,dict) or set(data)-{"code","text","cd0","quadratic","reynolds"}:
                    raise ValueError("Expected profile coordinates or NACA code and drag settings")
                return self.event(**generate(**data))
            if self.path == "/polar":
                if isinstance(data,dict) and "grid" in data:
                    from .polars import PolarGrid
                    return self.event(grid=PolarGrid(data["grid"]).data)
                if not isinstance(data, dict) or not isinstance(data.get("text"), str):
                    raise ValueError("Expected polar CSV text and source")
                if data["text"].lstrip("\ufeff \r\n\t").lower().startswith(("airfoil:","reynolds,")):
                    from .experimental import measured
                    result = measured(data["text"], data.get("source"), data.get("re_law","log"))
                    return self.event(grid=result["grid"], holdouts=result["holdouts"],
                                      log_holdouts=result["log_holdouts"], interpolation=result["interpolation"],
                                      common_alpha_deg=result["common_alpha_deg"])
                return self.event(grid=read_grid(data["text"], data.get("source")))
            if self.path in ("/stations", "/pyhyp"):
                if not isinstance(data, str):
                    raise ValueError("Expected geometry text")
                if self.path == "/pyhyp":
                    return self.event(**pyhyp_planform(data))
                sections, notes = katana_sections(data)
                return self.event(sections=sections, source_notes=notes)
            if self.path == "/katana":
                from .katana import preview as katana_preview
                from .geometry import bundle
                if not isinstance(data,dict) or set(data)-{"project","collective","case"}:
                    raise ValueError("Expected a KATANA document and optional operating settings")
                current = Case.parse(data["case"]) if "case" in data else None
                if current and sum((25+len(c.sections))*c.blade_count for c,_ in current.stages())>1600:
                    raise ValueError("Reduce the number of blade stations for browser preview")
                if not ACTIVE.acquire(blocking=False):
                    return self.event(error="A solve is in progress. Retry after it finishes.")
                try:
                    try:
                        model,report,preview,files=katana_preview(data.get("project"),
                            current.collective_deg if current else data.get("collective"),current)
                    except (TypeError,KeyError,AttributeError,IndexError,RuntimeError) as exc:
                        raise ValueError("Invalid KATANA geometry or operating point") from exc
                    return self.event(case=model.data(), report=report, preview=preview,
                                      archive=base64.b64encode(bundle(files)).decode("ascii"))
                finally:
                    ACTIVE.release()
            wrapped = self.path in ("/trim","/study","/study-point","/study-plan","/measure","/flight","/optimize","/schedule","/interaction")
            if wrapped and not isinstance(data, dict):
                raise ValueError("Expected a case and settings")
            case = Case.parse(data.get("case") if wrapped else data)
            if self.path.startswith("/study"):
                from .study import design, point_case, study
                plan = data.get("plan")
                points = design(case,plan)
                if self.path == "/study-plan":
                    return self.event(case=case.data(),plan=plan,total=len(points))
                if self.path == "/study-point":
                    i = data.get("point")
                    if type(i) is not int or not 1 <= i <= len(points):
                        raise ValueError("Unknown study point")
                    return self.event(case=point_case(case,points[i-1],plan.get("wake",False)).data())
            if self.path == "/validate":
                return self.event(case=case.data())
            if not ACTIVE.acquire(blocking=False):
                return self.event(error="A solve is in progress. Retry after it finishes.")
            try:
                if self.path == "/schedule":
                    from .schedule import schedule,table
                    def response(report,**files):
                        if data.get("drive") is not None:
                            from .transient import replay
                            try:
                                transient = replay(report,data["drive"])
                                files.update(drive_csv=table(transient.pop("trace")),transient=transient)
                            except (ValueError,ArithmeticError) as exc:
                                files.update(transient_error=str(exc))
                        return self.event(report=report,**files)
                    if "designs" in data:
                        from .design import study as compare_designs, points
                        report = compare_designs(case,data.get("plan"),data["designs"],emit=self.event)
                        trials = points(report)
                        best = report["best"]
                        return response(report,design_csv=table(report["rows"]),
                                          csv=table(trials) if trials else None,
                                          controls=table(report["studies"][best-1]["selected"]) if best else None)
                    report = schedule(case,data.get("plan"),emit=self.event)
                    return response(report,csv=table(report["rows"]+report["verification"]),
                                      controls=table(report["selected"]) if report["selected"] else None)
                if self.path == "/optimize":
                    from .optimize import optimize
                    from .output import csv_text
                    report = optimize(case, data.get("plan"), emit=self.event)
                    return self.event(report=report, csv=csv_text(report["rows"]),
                                      conditions_csv=csv_text(report["operating_points"]) if report.get("operating_points") else None)
                if self.path == "/flight":
                    from .flight import analyze
                    from .output import csv_text
                    report = analyze(case, data.get("speed_m_s"), data.get("height_R"), data.get("samples", 72),
                                     cos_deg=data.get("cos_deg", 0.), sin_deg=data.get("sin_deg", 0.),
                                     trim=data.get("trim", False),model=data.get("motion"))
                    return self.event(report=report, csv=csv_text(report["azimuth"]))
                if self.path == "/interaction":
                    from .interaction import study as interactions
                    from .output import csv_text
                    report = interactions(case,data.get("gaps"),data.get("hands"),self.event,
                                          seed_cells=data.get("seed_cells"),
                                          min_travel_R=data.get("min_travel_R",10.),
                                          start_tolerance_pct=data.get("start_tolerance_pct"))
                    return self.event(report=report,csv=csv_text(report["rows"]),
                                      profiles=csv_text(report["profiles"]) if report["profiles"] else None)
                if self.path == "/measure":
                    from .measure import HOVER, compare
                    from .output import csv_text
                    source, text = data.get("source"), data.get("text")
                    if data.get("forward") is True:
                        from .forward import compare as compare_flight
                        if data.get("benchmark") is True:
                            case = Case.read(HOVER.with_name("robin.json"))
                            source = "ROBIN reference"
                            text = HOVER.with_name("robin.csv").read_text(encoding="utf-8")
                        report = compare_flight(case, text, source, control_error_deg=data.get("control_error_deg",0.),
                                                model=data.get("motion"),observations=data.get("observations"))
                        return self.event(report=report, csv=csv_text(report["rows"]))
                    if data.get("shaft") is True:
                        from .shaft import compare as compare_shaft
                        report = compare_shaft(case, text, source, self.event)
                        return self.event(report=report, csv=csv_text(report["rows"]))
                    if data.get("propeller") is True:
                        from .propbench import compare as compare_prop
                        report = compare_prop(case, text, source, data.get("rpm"), self.event)
                        return self.event(report=report, csv=csv_text(report["rows"]))
                    if data.get("benchmark") is True:
                        source, text = HOVER.name, HOVER.read_bytes().decode("utf-8")
                    report = compare(case, text, source, self.event)
                    return self.event(report=report, csv=csv_text(report["rows"]))
                if self.path == "/study":
                    from .output import csv_text
                    result = study(case,plan,emit=self.event)
                    return self.event(study=result, csv=csv_text(result["rows"]),
                                      changes_csv=csv_text(result["sensitivity"]) if result["sensitivity"] else None)
                if self.path == "/geometry":
                    from .geometry import bundle, prepare
                    # Bound work and the in-memory download on the loopback server.
                    if sum((25+len(c.sections))*c.blade_count for c,_ in case.stages()) > 1600:
                        raise ValueError("Use python -m vortex.geometry for a dense assembly")
                    report, preview, files = prepare(case)
                    return self.event(report=report, preview=preview,
                                      archive=base64.b64encode(bundle(files)).decode("ascii"))

                def progress(step, monitor):
                    self.event(step=step, monitor=monitor)

                if self.path == "/trim":
                    from .trim import trim
                    result = trim(case, data.get("settings"), lambda i,x,k:
                                  self.event(trial=i, setting=x, step=k))
                else:
                    result = Run(case).solve(progress)
                if self.path == "/wake" or (self.path == "/trim" and case.wake_enabled):
                    if result["summary"]["converged"]:
                        from .wake import simulate
                        try:
                            result["wake"] = simulate(result, progress=lambda i,k,n:
                                                      self.event(wake_stage=i, step=k, steps=n))
                        except ValueError as error:
                            result["warnings"].append(f"Wake skipped. {error}")
                    else:
                        result["warnings"].append("Tip filaments require a converged mean field.")
                files = records(result)
                if "blade-loads.json" in files:
                    result["blade_loads"] = json.loads(files["blade-loads.json"])
                if "wake-spectrum.json" in files:
                    result["spectrum"] = json.loads(files["wake-spectrum.json"])
                payload = base64.b64encode(pack(files)).decode("ascii")
                self.event(result=result, archive=payload)
            finally:
                ACTIVE.release()
        except ConnectionError:
            return  # closing the tab or cancelling a solve stops the next progress write
        except ERRORS as exc:
            self.event(error=str(exc))


def install_case(server,case):
    """Use a per-process URL fragment. Never pass a local path to the browser."""
    import secrets
    token = secrets.token_urlsafe(24)
    server.case_payload = json.dumps(Case.parse(case).data(),allow_nan=False).encode()
    server.case_path = "/startup/"+token
    return "#case="+token


def serve(port=0, launch=True, case=None):
    if not 0 <= port <= 65535:
        raise ValueError("Port must be in 0–65535")
    with ThreadingHTTPServer(("127.0.0.1", port), Handler) as server:
        url = f"http://127.0.0.1:{server.server_port}/"
        if case is not None:
            url += install_case(server,case)
        print(f"Vortex at {url}  •  Ctrl+C to stop", flush=True)
        if launch:
            webbrowser.open(url)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass
