"""Sample nested material bands at ANVIL C3D10 integration points."""
import numpy as np

from . import layup,structure
from .case import number


def classify(polygons, points, boundaries):
    """Point in scaled section using half-open edge crossings around the area centroid."""
    a = polygons
    b = np.roll(a,-1,axis=1)
    cross = a[:,:,0]*b[:,:,1]-a[:,:,1]*b[:,:,0]
    area2 = cross.sum(axis=1)
    if not np.all(np.isfinite(area2)) or np.any(abs(area2)<1e-14):
        raise ValueError("Degenerate material band section")
    center = ((a+b)*cross[:,:,None]).sum(axis=1)/(3*area2[:,None])
    a = a-center[:,None]
    b = b-center[:,None]
    d = b-a
    x,y = (points-center).T[:,:,None]
    def inside(scale):
        traverse = (a[:,:,1]*scale>y)!=(b[:,:,1]*scale>y)
        right = (scale*a[:,:,0]-x)*d[:,:,1]+(y-scale*a[:,:,1])*d[:,:,0]
        return np.logical_xor.reduce(traverse & ((right>0)==(d[:,:,1]>0)),axis=1)
    outer = inside(1.)
    index = np.zeros(len(points),dtype=int)
    previous = outer
    for size in boundaries:
        inner = inside(size) if size else np.zeros(len(points),bool)
        if np.any(inner & ~previous):
            raise ValueError("Bands cross at a concave section")
        index += inner
        previous = inner
    return index,outer


def sample(mesh,rings,spec,core_density):
    from anvil.solids import GAUSS, shape
    if not isinstance(spec,dict) or set(spec)!={"shells","materials","core_E_pa","core_nu"}:
        raise ValueError("Supply shells, directional materials and isotropic core constants")
    core = number(spec["core_E_pa"],"Core Young modulus")
    nu = number(spec["core_nu"],"Core Poisson ratio")
    if core<=0 or not -1<nu<.5 or number(core_density,"Core density")<=0:
        raise ValueError("Invalid core properties")
    shells,materials = spec["shells"],spec["materials"]
    effective = layup.section(core,core_density,shells)
    if (not shells or len(shells)>12 or not isinstance(materials,list)
            or len(materials)!=len(shells)):
        raise ValueError("Use 1 to 12 shells with one transverse material per band")
    matrices,densities = [],[]
    for shell,material,(_,span_E) in zip(shells,materials,effective["bands"]):
        if not isinstance(material,dict) or set(material)!={"E_xz_pa","G_pa","nu"}:
            raise ValueError("Supply the transverse modulus, G_pa and nu for every shell")
        e = material["E_xz_pa"]
        matrices.append(structure.material(dict(E_pa=[e,span_E,e],G_pa=material["G_pa"],nu=material["nu"])))
        densities.append(shell["density_kg_m3"])
    matrices.append(structure.material(dict(E_pa=[core]*3,G_pa=[core/(2*(1+nu))]*3,nu=[nu]*3)))
    densities.append(core_density)
    if np.max(np.ptp(rings[:,:,0],axis=1))>1e-7:
        raise ValueError("Expected radial KATANA planes")
    span = rings[:,:,0].mean(axis=1)
    if np.any(np.diff(span)<=0):
        raise ValueError("Expected increasing KATANA radii")
    profiles = -rings[:,:,1:]  # Vortex (r,t,z) to KATANA (Y,-X,-Z).
    basis = np.array([shape(l)[0] for l in GAUSS])
    nodes = np.asarray(mesh.nodes)
    elements = np.asarray(mesh.tetrahedra)
    bands = np.empty((len(elements),len(basis)),int)
    outside = 0
    for i in range(0,len(elements),512):
        pos = (basis@nodes[elements[i:i+512]]).reshape(-1,3)
        y = pos[:,1]
        if y.min()<span[0]-1e-7 or y.max()>span[-1]+1e-7:
            raise ValueError("Solid mesh extends beyond section radii")
        j = np.clip(np.searchsorted(span,y),1,len(span)-1)
        t = ((y-span[j-1])/(span[j]-span[j-1]))[:,None,None]
        poly = (1-t)*profiles[j-1]+t*profiles[j]
        idx,ok = classify(poly,pos[:,[0,2]],[s["inner_scale"] for s in shells])
        outside += int(np.count_nonzero(~ok))
        bands[i:i+512] = idx.reshape(-1,len(basis))
    counts = np.bincount(bands.ravel(),minlength=len(matrices))
    if any(counts[:-1]==0) or (shells[-1]["inner_scale"] and not counts[-1]):
        raise ValueError("Unresolved material band. Refine the mesh or review the section scales")
    audit = dict(input=spec,points_per_band=counts.tolist(),outside_section_points=outside,
                 beam_bending_pa=effective["EI_pa"],beam_density_kg_m3=effective["density"],
                 scope="KATANA Y span. Four stiffness samples per tetrahedron. Mean sampled density per element. "
                       "Outside linear section assigned to outer shell. Check mesh sensitivity.")
    return np.array(matrices)[bands],np.array(densities)[bands].mean(axis=1),audit
