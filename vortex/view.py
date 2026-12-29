"""Explore a Vortex run or a native 3D field in an optional VTK window."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

try:
    import vtk
    from vtk.util.numpy_support import numpy_to_vtkIdTypeArray
except ImportError as exc:
    raise SystemExit("Install the optional viewer with python -m pip install vtk") from exc

from .surface import rotate, surface
from .volume import load, points


def blades(c, z):
    p, f, _ = surface(c)
    mesh = vtk.vtkPolyData()
    mesh.SetPoints(points(p+[0, 0, z]))
    cells = vtk.vtkCellArray()
    cells.SetData(3, numpy_to_vtkIdTypeArray(f.astype(np.int64).ravel(), deep=True))
    mesh.SetPolys(cells)
    normals = vtk.vtkPolyDataNormals()
    normals.SetInputData(mesh)
    normals.SetFeatureAngle(50)
    normals.Update()
    return normals.GetOutput()


def tube(path, radius):
    line = vtk.vtkPolyLineSource()
    line.SetPoints(points(path))
    pipe = vtk.vtkTubeFilter()
    pipe.SetInputConnection(line.GetOutputPort())
    pipe.SetRadius(radius)
    pipe.SetNumberOfSides(10)
    pipe.CappingOn()
    pipe.Update()
    return pipe.GetOutput()


def colors(low, high):
    lut = vtk.vtkColorTransferFunction()
    if low < 0 < high:
        stops = [(low, (1,.28,.44)), (.4*low,(.58,.25,.69)), (0,(.08,.14,.24)),
                 (.52*high,(.01,.71,.79)), (high,(.95,1,.51))]
    else:
        rgb = [(.06,.12,.22), (.08,.27,.54), (.02,.56,.72), (.05,.82,.67),
               (.77,.93,.44), (1,.55,.17), (.98,.22,.18)]
        stops = list(zip(np.linspace(low, high, len(rgb)), rgb))
    for value, color in stops:
        lut.AddRGBPoint(value, *color)
    return lut


class View:
    def __init__(self, volume, offscreen=False):
        self.data = volume
        self.mesh = mesh = volume.mesh
        self.bounds = np.array(mesh.GetBounds()).reshape(3, 2)
        self.center = self.bounds.mean(axis=1)
        self.case = c = volume.case
        self.radius = r = c.radius_m if c else np.max(np.ptp(self.bounds, axis=1))/2
        self.ren = vtk.vtkRenderer()
        self.ren.SetBackground(.037,.070,.118)
        self.win = vtk.vtkRenderWindow()
        self.win.SetWindowName("Vortex   |   3D flow inspection")
        self.win.SetSize(1320, 880)
        self.win.SetMultiSamples(4)
        self.win.SetOffScreenRendering(offscreen)
        self.win.AddRenderer(self.ren)
        self.bar = vtk.vtkScalarBarActor()
        self.bar.SetNumberOfLabels(6)
        self.bar.SetLabelFormat("%.3g")
        self.bar.SetPosition(.86, .29)
        self.bar.SetWidth(.115)
        self.bar.SetHeight(.46)
        self.bar.UnconstrainedFontSizeOn()
        for prop in (self.bar.GetLabelTextProperty(), self.bar.GetTitleTextProperty()):
            prop.SetFontFamilyToArial()
            prop.SetFontSize(16)
            prop.ShadowOff()
            prop.ItalicOff()
            prop.BoldOff()
            prop.SetColor(.84,.91,.98)
        self.ren.AddViewProp(self.bar)
        self.label(.035, .923, "V O R T E X    /    3D", 23, (.38,.91,.82), True)
        self.label(.035, .88, volume.source, 17)
        self.caption = self.label(.035, .84, "", 16, (.60,.72,.85))
        self.label(.035, .04, "X Y Z   Slice     |     Arrows   Move     |     F   Field     |     V   Vectors"
                   "     |     S   Streams     |     I   Iso     |     B   Blades     |     W   Wake"
                   "     |     R   Reset", 15, (.66,.76,.85))

        self.blades, self.paths = [], []
        if volume.stl and volume.stl.exists():
            reader = vtk.vtkSTLReader()
            reader.SetFileName(str(volume.stl))
            reader.Update()
            self.blades.append(self.actor(reader.GetOutput(), (.86,.91,.98)))
        elif c and not volume.stl:
            for i, (rotor, gap) in enumerate(c.stages()):
                paint = [(.85,.94,1), (1,.70,.28)][i]
                blade = self.actor(blades(rotor, gap*r), paint)
                self.blades.append(blade)
                if volume.wake:
                    wake = volume.wake
                    angle = rotor.rotation*rotor.omega*wake["dt_s"]*wake["revolutions"]*wake["steps_per_rev"]
                    blade.SetOrientation(0, 0, np.rad2deg(angle))
                    trail = wake["stages"][i]["tip_path_m"]
                    if len(trail) > 1:
                        for j in range(rotor.blade_count):
                            phase = np.deg2rad(rotor.phase_deg)+angle+2*np.pi*j/rotor.blade_count
                            line = self.actor(tube(rotate(trail, phase), r*.0075), paint)
                            line.GetProperty().SetAmbient(.54)
                            self.paths.append(line)
        if c:
            self.label(.035, .77, c.name, 17, (.91,.95,1), True)
            for i,(rotor,gap) in enumerate(c.stages()):
                self.label(.035,.729-.041*i, f"R{i+1}    {rotor.rotation*rotor.rpm:+g} rpm     {gap:g} R",
                           15, [( .77,.89,1), (1,.71,.34)][i])
        self.plane = vtk.vtkPlane()
        self.cut = vtk.vtkCutter()
        self.cut.SetInputData(mesh)
        self.cut.SetCutFunction(self.plane)
        self.sheet = self.actor(self.cut.GetOutput())
        self.sheet.GetProperty().LightingOff()
        self.sheet.GetProperty().SetOpacity(.94)
        self.iso = self.stream = self.glyph = None
        self.wire = False
        self.focus = bool(c)
        self.field = next(iter(volume.fields))
        self.axis = 2
        self.position = min((2.20 if self.paths else 1.15)*r, self.bounds[2,1]) if c else self.center[2]
        self.update()
        self.reset()

    def label(self, x, y, text, size, color=(.90,.95,1.), bold=False):
        item = vtk.vtkTextActor()
        item.SetInput(text)
        item.GetPositionCoordinate().SetCoordinateSystemToNormalizedViewport()
        item.SetPosition(x, y)
        prop = item.GetTextProperty()
        prop.SetFontFamilyToArial()
        prop.SetFontSize(size)
        prop.SetBold(bold)
        prop.SetColor(*color)
        self.ren.AddViewProp(item)
        return item

    def actor(self, data, color=None):
        mapper = vtk.vtkPolyDataMapper()
        mapper.SetInputData(data)
        actor = vtk.vtkActor()
        actor.SetMapper(mapper)
        if color:
            mapper.ScalarVisibilityOff()
            prop = actor.GetProperty()
            prop.SetColor(*color)
            prop.SetAmbient(.29)
            prop.SetDiffuse(.75)
            prop.SetSpecular(.22)
            prop.SetSpecularPower(20)
        self.ren.AddActor(actor)
        return actor

    def reset(self):
        r = self.radius
        depth = self.case.stages()[-1][1] if self.case else 0
        middle = max(1.28, .5*depth+.8)
        focus = np.array([0,0,middle*r]) if self.focus else self.center
        camera = self.ren.GetActiveCamera()
        camera.ParallelProjectionOn()
        camera.SetFocalPoint(focus)
        camera.SetPosition(focus + np.array([3.5,-6,-4])*r)
        camera.SetViewUp(0,0,-1)
        camera.SetParallelScale((middle+1.03 if self.focus else 1.75)*r)
        self.ren.ResetCameraClippingRange()

    def paint(self, actor):
        mapper = actor.GetMapper()
        mapper.SetScalarModeToUsePointFieldData()
        mapper.SelectColorArray(self.field)
        mapper.SetLookupTable(self.lut)
        mapper.UseLookupTableScalarRangeOn()
        mapper.ScalarVisibilityOn()

    def remove(self, actor):
        if actor:
            self.ren.RemoveActor(actor)

    def update(self):
        field = self.mesh.GetPointData().GetArray(self.field)
        low, high = field.GetFiniteRange()
        if low >= high:
            low, high = low-1, high+1
        self.lut = colors(low, high)
        self.bar.SetTitle(self.data.fields[self.field])
        self.bar.SetLookupTable(self.lut)
        normal = np.eye(3)[self.axis]
        self.plane.SetNormal(normal)
        self.plane.SetOrigin(normal*self.position)
        self.cut.Update()
        sheet = self.cut.GetOutput()
        if self.focus:
            window = vtk.vtkBox()
            r = self.radius
            depth = max(2.85, self.case.stages()[-1][1]+1.6)
            bounds = np.array([[-1.46,1.46],[-1.46,1.46],[-.8,depth]])*r
            bounds[self.axis] = self.bounds[self.axis] + np.array([-.1,.1])*r
            window.SetBounds(bounds.ravel())
            clip = vtk.vtkClipPolyData()
            clip.SetInputData(sheet)
            clip.SetClipFunction(window)
            clip.InsideOutOn()
            clip.Update()
            sheet = clip.GetOutput()
        self.sheet.GetMapper().SetInputData(sheet)
        self.paint(self.sheet)
        pos = f"{self.position/self.radius:+.2f} R" if self.case else f"{self.position:.4g} m"
        self.caption.SetInput(f"{'XYZ'[self.axis]} = {pos}     /     {self.data.fields[self.field]}")
        if self.glyph:
            self.vectors()
        if self.stream:
            self.paint(self.stream)
        if self.iso:
            self.contour()

    def vectors(self):
        self.remove(self.glyph)
        if not self.data.velocity:
            return
        nodes = vtk.vtkMaskPoints()
        sheet = self.sheet.GetMapper().GetInput()
        nodes.SetInputData(sheet)
        nodes.SetOnRatio(max(1, sheet.GetNumberOfPoints()//220))
        arrows = vtk.vtkArrowSource()
        glyph = vtk.vtkGlyph3D()
        glyph.SetInputConnection(nodes.GetOutputPort())
        glyph.SetSourceConnection(arrows.GetOutputPort())
        glyph.SetVectorModeToUseVector()
        glyph.SetScaleModeToScaleByVector()
        glyph.SetScaleFactor(.14*self.radius/max(1e-9, self.mesh.GetPointData().GetArray("speed_m_s").GetRange()[1]))
        glyph.Update()
        self.glyph = self.actor(glyph.GetOutput(), (.91,.97,1))

    def streams(self):
        if not self.data.velocity:
            return
        if self.case:
            angle = np.linspace(0, 2*np.pi, 16, endpoint=False)
            seeds = np.vstack([np.c_[f*np.cos(angle), f*np.sin(angle), angle*0+.03]
                               for f in (.45,.76,.97)])*self.radius
        else:
            sheet = self.sheet.GetMapper().GetInput()
            n = sheet.GetNumberOfPoints()
            if not n:
                return
            seeds = [sheet.GetPoint(i) for i in range(0,n,max(1,n//60))]
        cloud = vtk.vtkPolyData()
        cloud.SetPoints(points(seeds))
        trace = vtk.vtkStreamTracer()
        trace.SetInputData(self.mesh)
        trace.SetSourceData(cloud)
        trace.SetIntegrationDirectionToBoth()
        trace.SetIntegratorTypeToRungeKutta4()
        trace.SetMaximumPropagation(4*self.radius)
        trace.SetMaximumNumberOfSteps(1200)
        trace.SetComputeVorticity(False)
        trace.Update()
        self.stream = self.actor(trace.GetOutput())
        self.stream.GetProperty().SetLineWidth(2)
        self.paint(self.stream)

    def contour(self):
        self.remove(self.iso)
        contour = vtk.vtkContourFilter()
        contour.SetInputData(self.mesh)
        contour.ComputeNormalsOff()
        contour.ComputeGradientsOff()
        contour.SetInputArrayToProcess(0,0,0,0,self.field)
        a, b = self.lut.GetRange()
        contour.SetValue(0, a+.62*(b-a))
        contour.Update()
        self.iso = self.actor(contour.GetOutput())
        self.iso.GetProperty().SetOpacity(.31)
        self.paint(self.iso)

    def key(self, key):
        key = key.lower()
        if key in ("x","y","z"):
            self.axis = "xyz".index(key)
            self.position = 0 if self.case else self.center[self.axis]
            self.update()
        elif key in ("up","down","left","right"):
            sign = 1 if key in ("up","right") else -1
            low, high = self.bounds[self.axis]
            self.position = np.clip(self.position + sign*.05*self.radius, low+1e-7, high-1e-7)
            self.update()
        elif key == "f":
            keys = list(self.data.fields)
            self.field = keys[(keys.index(self.field)+1)%len(keys)]
            self.update()
        elif key in ("b","w","p"):
            for obj in {"b":self.blades, "w":self.paths, "p":[self.sheet]}[key]:
                obj.SetVisibility(not obj.GetVisibility())
        elif key in ("s","v","i"):
            attr, create = {"s":("stream",self.streams), "v":("glyph",self.vectors),
                            "i":("iso",self.contour)}[key]
            if getattr(self, attr):
                self.remove(getattr(self, attr))
                setattr(self, attr, None)
            else:
                create()
        elif key == "m":
            self.wire = not self.wire
            for actor in self.blades:
                actor.GetProperty().SetRepresentation(1 if self.wire else 2)
        elif key == "a":
            self.focus = bool(self.case) and not self.focus
            self.update()
            self.reset()
        elif key == "r":
            self.reset()
        self.ren.ResetCameraClippingRange()
        self.win.Render()

    def snapshot(self, filename):
        self.win.Render()
        capture = vtk.vtkWindowToImageFilter()
        capture.SetInput(self.win)
        capture.ReadFrontBufferOff()
        capture.Update()
        writer = vtk.vtkPNGWriter()
        writer.SetCompressionLevel(9)
        writer.SetInputConnection(capture.GetOutputPort())
        writer.SetFileName(str(filename))
        writer.Write()
        if writer.GetErrorCode() or not Path(filename).is_file():
            raise ValueError("Failed to write snapshot")

    def interact(self):
        interactor = vtk.vtkRenderWindowInteractor()
        interactor.SetRenderWindow(self.win)
        style = vtk.vtkInteractorStyleTrackballCamera()
        interactor.SetInteractorStyle(style)
        style.AddObserver("CharEvent", lambda obj, event: None)
        def press(obj, event):
            key = interactor.GetKeySym()
            if key in ("q", "Escape"):
                interactor.TerminateApp()
            else:
                self.key(key)
        interactor.AddObserver("KeyPressEvent", press)
        self.win.Render()
        interactor.Start()


class ResponseView(View):
    """Compare undeformed and incrementally displaced quadratic blade surfaces."""
    channels = {"magnitude_mm":"Displacement", "axial_mm":"Axial",
                "tangent_mm":"Tangential", "radial_mm":"Radial"}

    def __init__(self,volume,scale=1.,field=None,offscreen=False):
        self.mesh = mesh = volume.mesh
        data = mesh.GetPointData()
        combined = data.HasArray("linear_displacement_m")
        vector = "linear_displacement_m" if combined else "aero_increment_m"
        if combined:
            self.channels = {"linear_magnitude_mm":"Linear displacement",
                             "force_magnitude_N":"Applied nodal force","reaction_magnitude_N":"Root reaction per node"}
        self.field = field or next(iter(self.channels))
        displacement = data.GetArray(vector)
        if (displacement is None or displacement.GetNumberOfComponents()!=3
                or any(key not in volume.fields for key in self.channels) or self.field not in self.channels):
            raise ValueError("Use a Vortex solid response with one of " + ", ".join(self.channels))
        if not 0 <= scale <= 100:
            raise ValueError("Choose a deformation display factor in 0-100")
        self.scale = scale
        rpm = []
        names = ("rpm","blade","review_large_motion") if combined else ("aero_rpm","preload_rpm")
        for name in names:
            values = mesh.GetFieldData().GetArray(name)
            if values is None or values.GetNumberOfTuples()!=1 or not np.isfinite(values.GetTuple1(0)):
                raise ValueError("Missing solid response metadata")
            rpm.append(values.GetTuple1(0))
        from vtk.util.numpy_support import vtk_to_numpy
        if not all(np.isfinite(vtk_to_numpy(data.GetArray(key))).all()
                   for key in [*self.channels,vector]):
            raise ValueError("Nonfinite response field")
        self.ren = vtk.vtkRenderer()
        self.ren.SetBackground(.037,.070,.118)
        self.win = vtk.vtkRenderWindow()
        self.win.SetWindowName("Vortex   |   Blade response")
        self.win.SetSize(1360,850)
        self.win.SetOffScreenRendering(offscreen)
        self.win.AddRenderer(self.ren)
        self.label(.04,.924,"V O R T E X    /    BLADE RESPONSE",21,(.38,.91,.82),True)
        if combined:
            note = "Large motion   /   Nonlinear analysis needed" if rpm[2] else "Linear screening only"
            self.label(.04,.882,f"Combined loads   {rpm[0]:g} rpm     /     Blade {rpm[1]:g}     /     {note}",
                       17,(1.,.71,.38) if rpm[2] else (.86,.92,1.))
            footer = "KATANA axes    /    Fixed root    /    No stress stiffening    /    Illustrative material"
        else:
            self.label(.04,.882,f"Aerodynamic loads   {rpm[0]:g} rpm     /     Centrifugal preload   {rpm[1]:g} rpm",17)
            footer = "KATANA frame    /    +Y radial, -Z axial, -X tangential    /    Static increment from aerodynamic loads"
        self.caption = self.label(.04,.84,"",16,(.66,.78,.9))
        self.label(.04,.064,"1   True scale      2   5x      3   10x      4   20x      /      F   Field      B   Reference      M   Mesh      R   Reset",15)
        self.label(.04,.03,footer,14,(.62,.74,.86))
        surface_filter = vtk.vtkDataSetSurfaceFilter()
        surface_filter.SetInputData(mesh)
        surface_filter.SetNonlinearSubdivisionLevel(1)
        surface_filter.Update()
        self.skin = surface_filter.GetOutput()
        self.reference = self.actor(self.skin,(.61,.76,.88))
        self.reference.GetProperty().SetOpacity(.28)
        self.reference.GetProperty().SetRepresentationToWireframe()
        self.warp = vtk.vtkWarpVector()
        self.warp.SetInputData(self.skin)
        self.warp.SetInputArrayToProcess(0,0,0,vtk.vtkDataObject.FIELD_ASSOCIATION_POINTS,vector)
        self.normals = vtk.vtkPolyDataNormals()
        self.normals.SetInputConnection(self.warp.GetOutputPort())
        self.normals.SetFeatureAngle(65)
        self.response = self.actor(self.normals.GetOutput())
        self.response.GetProperty().SetAmbient(.44)
        self.response.GetProperty().SetDiffuse(.68)
        self.bar = vtk.vtkScalarBarActor()
        self.bar.SetNumberOfLabels(6)
        self.bar.SetLabelFormat("%.4g")
        self.bar.SetPosition(.855,.25)
        self.bar.SetHeight(.52)
        self.bar.SetWidth(.125)
        self.bar.SetTitle("mm")
        self.bar.UnconstrainedFontSizeOn()
        for prop in [self.bar.GetTitleTextProperty(),self.bar.GetLabelTextProperty()]:
            prop.SetFontFamilyToArial()
            prop.SetFontSize(16)
            prop.ItalicOff()
            prop.ShadowOff()
        self.ren.AddViewProp(self.bar)
        self.update()
        self.reset()

    def reset(self):
        bounds = np.array([self.skin.GetBounds(), self.normals.GetOutput().GetBounds()]).reshape(2,3,2)
        low,high = bounds[:,:,0].min(axis=0),bounds[:,:,1].max(axis=0)
        r = np.linalg.norm(high-low)
        center = (low+high)/2
        camera = self.ren.GetActiveCamera()
        camera.SetFocalPoint(*center)
        camera.SetPosition(*(center+r*np.array([1.8,-.65,.95])))
        camera.SetViewUp(-.62,.27,1.)
        camera.ParallelProjectionOn()
        camera.SetParallelScale(.415*r)
        camera.SetWindowCenter(.13,0)
        self.ren.ResetCameraClippingRange()

    def update(self):
        self.warp.SetScaleFactor(self.scale)
        self.normals.Update()
        low,high = self.mesh.GetPointData().GetArray(self.field).GetRange()
        self.lut = colors(low,high) if high>low else colors(low-1,high+1)
        self.paint(self.response)
        self.bar.SetLookupTable(self.lut)
        unit = "N" if self.field.endswith("_N") else "mm"
        self.bar.SetTitle(unit)
        self.caption.SetInput(f"{self.channels[self.field]}   {low:.4g} to {high:.4g} {unit}     /     Shape scale   {self.scale:g}x     /     Colors at true scale")
        self.ren.ResetCameraClippingRange()

    def key(self,key):
        key = key.lower()
        if key in ("1","2","3","4"):
            self.scale = (1,5,10,20)[int(key)-1]
        elif key=="f":
            fields = list(self.channels)
            self.field = fields[(fields.index(self.field)+1)%len(fields)]
        elif key=="b":
            self.reference.SetVisibility(not self.reference.GetVisibility())
        elif key=="m":
            prop = self.response.GetProperty()
            prop.SetEdgeVisibility(not prop.GetEdgeVisibility())
        self.update()
        if key=="r":
            self.reset()
        self.win.Render()


class BladeView(View):
    """Inspect the exact full-resolution artifacts from a geometry export."""
    def __init__(self, root, offscreen=False):
        report = json.loads((root / "geometry.json").read_bytes())
        if report["schema"] != "vortex.geometry/1" or report["units"] != "m":
            raise ValueError("Expected a Vortex geometry bundle in metres")
        self.ren = vtk.vtkRenderer()
        self.ren.SetBackground(.037,.070,.118)
        self.win = vtk.vtkRenderWindow()
        self.win.SetWindowName("Vortex   |   Surface inspection")
        self.win.SetSize(1320, 880)
        self.win.SetOffScreenRendering(offscreen)
        self.win.AddRenderer(self.ren)
        self.label(.035,.923,"V O R T E X    /    BLADES",22,(.38,.91,.82),True)
        self.label(.035,.875,"Exported STL   /   full resolution",17)
        self.blades, self.rims = [], []
        self.wire = False
        self.radius = 0
        for i,stage in enumerate(report["stages"]):
            path = root / f"rotor-{i+1}.stl"
            if hashlib.sha256(path.read_bytes()).hexdigest() != stage["sha256"]:
                raise ValueError(f"Surface changed since preparation: {path.name}")
            reader = vtk.vtkSTLReader()
            reader.SetFileName(str(path))
            reader.Update()
            if reader.GetOutput().GetNumberOfCells() != stage["triangles"]:
                raise ValueError("STL triangle count mismatch")
            normals = vtk.vtkPolyDataNormals()
            normals.SetInputConnection(reader.GetOutputPort())
            normals.SetFeatureAngle(45)
            normals.Update()
            color = ((.81,.90,1.),(1.,.66,.25))[i]
            self.blades.append(self.actor(normals.GetOutput(),color))
            r = stage["max_radius_m"]
            self.radius = max(self.radius, r)
            angle = np.linspace(0, 2*np.pi, 241)
            z = stage["origin_z_m"]
            ring = tube(np.c_[r*np.cos(angle),r*np.sin(angle),angle*0+z],.0018*r)
            rim = self.actor(ring,color)
            rim.GetProperty().SetOpacity(.48)
            self.rims.append(rim)
            direction = "CCW" if stage["rotation"] == 1 else "CW"
            self.label(.035,.80-i*.045,
                       f"R{i+1}    {stage['blade_count']} blades    {direction}    {stage['triangles']:,} faces",
                       16,color)
        self.mid = report["stages"][-1]["origin_z_m"]/2
        if "axial_envelope_gap_m" in report:
            gap = report["axial_envelope_gap_m"]*1000
            self.label(.035,.68,f"Axial gap    {gap:.2f} mm",16,
                       (.97,.43,.32) if gap<=0 else (.55,.84,.86))
        self.label(.035,.045,"1 / 2   Stages     |     M   Wireframe     |     X Y Z   Axis view"
                   "     |     R   Isometric     |     Q   Close",15,(.66,.76,.85))
        self.reset()

    def reset(self, axis="r"):
        r = self.radius
        center = np.array([0,0,self.mid])
        camera = self.ren.GetActiveCamera()
        camera.ParallelProjectionOn()
        camera.SetFocalPoint(center)
        direction = dict(r=[3,-5,-4],x=[1,0,0],y=[0,-1,0],z=[0,0,-1])[axis]
        camera.SetPosition(center + np.array(direction)*5*(r+self.mid))
        camera.SetViewUp((0,-1,0) if axis=="z" else (0,0,-1))
        camera.SetParallelScale(1.32*r+self.mid)
        self.ren.ResetCameraClippingRange()

    def key(self, key):
        key = key.lower()
        if key in ("x","y","z","r"):
            self.reset(key)
        elif key in ("1","2") and int(key)<=len(self.blades):
            i = int(key)-1
            visible = not self.blades[i].GetVisibility()
            self.blades[i].SetVisibility(visible)
            self.rims[i].SetVisibility(visible)
        elif key=="m":
            self.wire = not self.wire
            for obj in self.blades:
                obj.GetProperty().SetRepresentation(1 if self.wire else 2)
        self.win.Render()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--snapshot", type=Path)
    parser.add_argument("--field")
    parser.add_argument("--axis", choices=["x","y","z"], default="z")
    parser.add_argument("--position", type=float, help="plane offset in metres")
    parser.add_argument("--streams", action="store_true")
    parser.add_argument("--deform", type=float, help="show the solid response with this displacement magnification")
    args = parser.parse_args()
    try:
        if args.snapshot and (args.snapshot.exists() or args.snapshot.suffix.lower() != ".png"):
            raise ValueError("Choose a new PNG path")
        if args.deform is not None:
            if args.position is not None or args.streams:
                raise ValueError("Choose the solid response or a flow slice")
            view = ResponseView(load(args.input),args.deform,args.field,args.snapshot is not None)
            try:
                if args.snapshot:
                    view.snapshot(args.snapshot)
                else:
                    view.interact()
            finally:
                view.win.Finalize()
            return
        if (args.input / "geometry.json").is_file():
            if args.field or args.position is not None or args.streams:
                raise ValueError("A blade assembly has no flow fields")
            view = BladeView(args.input, args.snapshot is not None)
            if args.snapshot:
                view.snapshot(args.snapshot)
            else:
                view.interact()
            view.win.Finalize()
            return
        volume = load(args.input)
        if args.field and args.field not in volume.fields:
            raise ValueError("Available fields: " + ", ".join(volume.fields))
        view = View(volume, args.snapshot is not None)
        view.field = args.field or view.field
        view.axis = "xyz".index(args.axis)
        if args.position is not None:
            view.position = args.position
        elif view.axis != 2:
            view.position = view.center[view.axis]
        lo, hi = view.bounds[view.axis]
        if not lo <= view.position <= hi:
            raise ValueError(f"Choose a slice in [{lo}, {hi}] metres")
        view.update()
        if args.streams:
            view.streams()
        if args.snapshot:
            view.snapshot(args.snapshot)
        else:
            view.interact()
        view.win.Finalize()
    except (ValueError, OSError, KeyError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
