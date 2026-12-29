"""Optional local CPU transport library. Never load a path from a case or request."""
import ctypes
from pathlib import Path

import numpy as np

from .grid import MAX_SHAPE


class Transport:
    def __init__(self, path):
        library = Path(path)
        if not library.is_absolute() or not library.is_file():
            raise ValueError("Set VORTEX_TRANSPORT_LIBRARY to an absolute path to a trusted build")
        try:
            self.kernel = ctypes.CDLL(str(library.resolve())).vortex_transport_v1
        except (AttributeError,OSError) as exc:
            raise ValueError("Could not load the selected Vortex transport library") from exc
        array = np.ctypeslib.ndpointer(dtype=np.float64,ndim=2,flags=("C_CONTIGUOUS","ALIGNED"))
        self.kernel.argtypes = 2*[ctypes.c_int]+3*[ctypes.c_double]+8*[array]
        self.kernel.restype = None

    def __call__(self,grid,u,v,angular):
        nr,nz = grid.shape
        if (not 2<=nr<=MAX_SHAPE[0] or not 2<=nz<=MAX_SHAPE[1]
                or grid.r.shape!=(nr,1) or grid.rf.shape!=(nr+1,1)
                or u.shape!=(nr,nz+1) or v.shape!=(nr+1,nz) or angular.shape!=(nr,nz)):
            raise ValueError("Inconsistent staggered grid dimensions")
        du = np.empty((nr,nz-1))
        dv = np.empty((nr-1,nz))
        dl = np.empty((nr,nz))
        self.kernel(nr,nz,grid.h,grid.nu,grid.ambient,grid.r,grid.rf,u,v,angular,du,dv,dl)
        if not all(np.isfinite(x).all() for x in (du,dv,dl)):
            raise FloatingPointError("Nonfinite transport derivative")
        return du,dv,dl
