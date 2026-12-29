"""VTK data interchange. Keep the NumPy solver independent of the optional renderer."""
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import vtk
from vtk.util.numpy_support import numpy_to_vtk, vtk_to_numpy

from .case import Case


@dataclass
class Volume:
    mesh: object
    fields: dict
    source: str
    case: Case | None = None
    wake: dict | None = None
    stl: Path | None = None
    velocity: str | None = None


def array(name, values):
    result = numpy_to_vtk(np.ascontiguousarray(values, dtype=np.float32), deep=True)
    result.SetName(name)
    return result


def points(xyz):
    pts = vtk.vtkPoints()
    pts.SetData(array("XYZ", xyz))
    return pts


def revolve(meridian):
    """Revolve cell centres around +Z. Spin velocity components with their bases."""
    nz, nr, depth = meridian.GetDimensions()
    if depth != 1 or min(nz, nr) < 2:
        raise ValueError("Expected a Vortex meridional grid")
    z0, r0, _ = meridian.GetOrigin()
    dz, dr, _ = meridian.GetSpacing()
    z = z0 + dz*np.arange(nz)
    # A tiny inner ring avoids zero-volume cells and singular contour gradients.
    r = np.r_[r0*1e-3, r0+dr*np.arange(nr)]
    count = max(24, min(96, 3000000//(nz*(nr+1))))
    a = np.linspace(0, 2*np.pi, count+1)[:,None,None]
    x, y = np.cos(a), np.sin(a)

    def read(name, odd=False):
        data = meridian.GetPointData().GetArray(name)
        if data is None:
            raise ValueError("Missing meridional field " + name)
        v = vtk_to_numpy(data).reshape(nr,nz)
        return np.vstack((np.zeros((1,nz)) if odd else v[:1], v))[None,:,:]

    u = read("axial_m_s")
    v, w = read("radial_m_s", True), read("swirl_m_s", True)
    mesh = vtk.vtkStructuredGrid()
    mesh.SetDimensions(nz, nr+1, count+1)

    def vectors(*args):
        return np.stack(np.broadcast_arrays(*args), axis=-1).reshape(-1,3)

    mesh.SetPoints(points(vectors(x*r[:,None], y*r[:,None], z)))
    data = mesh.GetPointData()
    data.SetVectors(array("velocity_m_s", vectors(x*v-y*w, y*v+x*w, u)))
    for name, values in (("pressure_Pa",read("pressure_Pa")), ("swirl_m_s",w), ("radial_m_s",v)):
        data.AddArray(array(name, np.broadcast_to(values, (count+1,nr+1,nz)).ravel()))
    return mesh


def read_file(path):
    if path.suffix.lower() == ".foam":
        if not (path.parent / "constant/polyMesh/points").exists() and not (
                path.parent / "constant/polyMesh/points.gz").exists():
            raise ValueError("This case has no serial mesh. Run meshing or reconstruct the case first.")
        reader = vtk.vtkOpenFOAMReader()
        reader.SetFileName(str(path))
        reader.SkipZeroTimeOn()
        reader.UpdateInformation()
        times = reader.GetTimeValues()
        if times is None or not times.GetNumberOfTuples():
            raise ValueError("No solved OpenFOAM time found")
        t = times.GetValue(times.GetNumberOfTuples()-1)
        if t <= 0:
            raise ValueError("No positive solution time found")
        reader.EnableAllCellArrays()
        reader.CreateCellToPointOn()
        reader.SetTimeValue(t)
        reader.Update()
        it = reader.GetOutput().NewIterator()
        it.InitTraversal()
        while not it.IsDoneWithTraversal():
            data = it.GetCurrentDataObject()
            if isinstance(data, vtk.vtkUnstructuredGrid) and data.GetNumberOfCells():
                return data, f"OpenFOAM   /   time {t:g}"
            it.GoToNextItem()
        raise ValueError("No internal OpenFOAM mesh")
    if path.suffix.lower() == ".vtk":
        reader = vtk.vtkDataSetReader()
        reader.ReadAllScalarsOn()
        reader.ReadAllVectorsOn()
    elif path.suffix.lower() in (".vtu", ".vts", ".vti", ".vtr"):
        reader = vtk.vtkXMLGenericDataObjectReader()
    else:
        raise ValueError("Choose a run directory, .foam, .vtk, .vtu, .vti, .vtr or .vts")
    reader.SetFileName(str(path))
    reader.Update()
    return reader.GetOutput(), "3D volume   /   " + path.name


def load(path):
    path = Path(path)
    if path.is_dir():
        path = path / ("field.vtk" if (path / "field.vtk").exists() else "rotor.foam")
    if not path.is_file():
        raise ValueError("No solution file at " + str(path))
    mesh, source = read_file(path)
    if not isinstance(mesh, vtk.vtkDataSet) or not mesh.GetNumberOfCells():
        raise ValueError("No field cells found")
    meridian = (isinstance(mesh, vtk.vtkImageData) and mesh.GetDimensions()[2] == 1
                and mesh.GetPointData().HasArray("swirl_m_s"))
    case_file = path.parent / "case.json"
    native = path.suffix.lower() == ".foam" and (path.parent / "preparation.json").exists()
    case = Case.read(case_file) if (native or meridian) and case_file.exists() else None
    wake, stl = None, None
    if meridian:
        mesh = revolve(mesh)
        source = "Revolved mean flow"
        wake_path = path.parent / "wake.json"
        if case and wake_path.exists():
            wake = json.loads(wake_path.read_bytes())
            source += "   /   modeled tip filaments"
        summary = path.parent / "summary.json"
        if summary.exists() and not json.loads(summary.read_bytes())["summary"]["converged"]:
            source += "   /   UNCONVERGED"
    elif mesh.GetCell(0).GetCellDimension() != 3:
        raise ValueError("Expected a 3D volume or a Vortex meridional field")
    if native:
        stl = path.parent / "constant/triSurface/rotor.stl"
    if mesh.GetCellData().GetNumberOfArrays():
        convert = vtk.vtkCellDataToPointData()
        convert.SetInputData(mesh)
        convert.Update()
        mesh = convert.GetOutput()
    data = mesh.GetPointData()
    velocity = next((k for k in ("velocity_m_s","U","Velocity","velocity")
                     if data.HasArray(k) and data.GetArray(k).GetNumberOfComponents() == 3), None)
    fields = {}
    if velocity:
        vec = vtk_to_numpy(data.GetArray(velocity))
        data.SetActiveVectors(velocity)
        data.AddArray(array("speed_m_s", np.linalg.norm(vec, axis=1)))
        data.AddArray(array("axial_m_s", vec[:,2]))
        fields.update(speed_m_s="Speed  (m/s)", axial_m_s="Axial  (m/s)")
    if native and case and data.HasArray("p"):
        data.AddArray(array("pressure_Pa", vtk_to_numpy(data.GetArray("p"))*case.density_kg_m3))
    for key, label in [("pressure_Pa","Pressure  (Pa)"),("swirl_m_s","Swirl  (m/s)"),
                       ("radial_m_s","Radial  (m/s)")]:
        if data.HasArray(key):
            fields[key] = label
    for i in range(data.GetNumberOfArrays()):
        field = data.GetArray(i)
        if field and field.GetName() and field.GetNumberOfComponents() == 1:
            fields.setdefault(field.GetName(), field.GetName())
    if not fields:
        raise ValueError("No scalar fields or recognized velocity vectors")
    return Volume(mesh, fields, source, case, wake, stl, velocity)
