"""Preserve native C3D10 connectivity and incremental displacement for 3D inspection."""
from pathlib import Path

import numpy as np


def write_response(path, mesh, rpm, increment, preload, aero_rpm):
    write_fields(path,mesh,{"aero_increment_m":increment,"centrifugal_preload_m":preload},
                 {"magnitude_mm":np.linalg.norm(increment,axis=1)*1000,"axial_mm":-increment[:,2]*1000,
                  "tangent_mm":-increment[:,0]*1000,"radial_mm":increment[:,1]*1000},
                 {"preload_rpm":rpm,"aero_rpm":aero_rpm})


def write_fields(path,mesh,vectors,scalars,metadata):
    """Write an ANVIL mesh in its original axes, with the first vector active."""
    import vtk
    from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray

    path = Path(path)
    if path.exists() or path.suffix.lower()!=".vtu":
        raise ValueError("Choose a fresh .vtu file")
    xyz = np.asarray(mesh.nodes,float)
    elements = np.asarray(mesh.tetrahedra,dtype=np.int64)
    grid = vtk.vtkUnstructuredGrid()
    points = vtk.vtkPoints()
    points.SetData(numpy_to_vtk(xyz,deep=True))
    grid.SetPoints(points)
    cells = vtk.vtkCellArray()
    cells.SetData(numpy_to_vtkIdTypeArray(np.arange(len(elements)+1,dtype=np.int64)*10,deep=True),
                  numpy_to_vtkIdTypeArray(elements.ravel(),deep=True))
    grid.SetCells(vtk.VTK_QUADRATIC_TETRA,cells)
    for key,values in vectors.items():
        if np.shape(values)!=xyz.shape or not np.isfinite(values).all():
            raise ValueError("Supply finite node vectors")
        data = numpy_to_vtk(np.ascontiguousarray(values,dtype=float),deep=True)
        data.SetName(key)
        grid.GetPointData().AddArray(data)
    grid.GetPointData().SetActiveVectors(next(iter(vectors)))
    for key,values in scalars.items():
        if np.shape(values)!=(len(xyz),) or not np.isfinite(values).all():
            raise ValueError("Supply finite node scalars")
        a = numpy_to_vtk(np.ascontiguousarray(values,dtype=float),deep=True)
        a.SetName(key)
        grid.GetPointData().AddArray(a)
    for key,value in metadata.items():
        a = numpy_to_vtk(np.array([value],float),deep=True)
        a.SetName(key)
        grid.GetFieldData().AddArray(a)
    writer = vtk.vtkXMLUnstructuredGridWriter()
    writer.SetInputData(grid)
    writer.SetFileName(str(path))
    if not writer.Write() or writer.GetErrorCode():
        raise OSError("Failed to export solid response")
