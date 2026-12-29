"""Cross-check a quadratic blade with separate element assembly and banded Cholesky."""
import math

import numpy as np


def _basis():
    # Differentiate the ten quadratic cardinal polynomials on the unit tetrahedron.
    p = np.vstack((np.zeros(3),np.eye(3)))
    edges = np.array([[0,1],[1,2],[2,0],[0,3],[1,3],[2,3]])
    nodes = np.vstack((p,p[edges].mean(axis=1)))
    i,j = np.triu_indices(3)
    coeff = np.linalg.inv(np.column_stack((np.ones(10),nodes,nodes[:,i]*nodes[:,j])))
    deriv = []
    for x in (1-1/math.sqrt(5))/4+p/math.sqrt(5):
        grad = np.vstack((np.zeros(3),np.eye(3),np.eye(3)[i]*x[j,None]+np.eye(3)[j]*x[i,None]))
        deriv.append(coeff.T@grad)
    return np.array(deriv)


def _elements(case,preload):
    xyz = np.asarray(case.mesh.nodes)
    tet = np.asarray(case.mesh.tetrahedra)
    E,nu = case.material.young_modulus_pa,case.material.poisson_ratio
    mu = E/(2*(1+nu))
    lam = 2*mu*nu/(1-2*nu)
    natural = _basis()
    eye = np.eye(3)
    for start in range(0,len(tet),192):
        ids = tet[start:start+192]
        k = np.zeros((len(ids),10,3,10,3))
        for d in natural:
            jac = d.T@xyz[ids]
            det = np.linalg.det(jac)
            if np.any(det<=0):
                raise ValueError("Invalid Jacobian in reference solve")
            g = np.linalg.solve(jac,np.broadcast_to(d.T,(len(ids),3,10))).transpose(0,2,1)
            # K_ia,jb = mu (gi.gj) delta_ab + lambda gi_a gj_b + mu gi_b gj_a
            block = (lam*np.einsum("eia,ejb->eiajb",g,g)
                     + mu*np.einsum("eib,eja->eiajb",g,g))
            gt = g.transpose(0,2,1)
            scalar = mu*(g@gt)
            if preload is not None:
                u = gt@preload[ids]
                stress = mu*(u+u.transpose(0,2,1))+lam*np.trace(u,axis1=1,axis2=2)[:,None,None]*eye
                scalar += g@stress@gt
            block += np.einsum("eij,ab->eiajb",scalar,eye)
            k += block*(det/24)[:,None,None,None,None]
        yield ids,k.reshape(-1,30,30)


def reference(case,density,rpm,*,max_gib=6.,progress=None):
    """Re-use the boundary, nodal forces, body load integration and tip averaging only."""
    from anvil.solids import applied_forces
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import reverse_cuthill_mckee
    from scipy.linalg import cholesky_banded,cho_solve_banded
    from .inertia import body_loads
    from .solid import _tip
    from .case import number

    rpm = number(rpm,"Preload rpm")
    if not 0<rpm<=100000 or number(max_gib,"Band memory limit")<=0:
        raise ValueError("Set a positive spin and band memory budget")
    mesh = case.mesh
    xyz = np.asarray(mesh.nodes)
    tet = np.asarray(mesh.tetrahedra,dtype=np.int32)
    n = len(xyz)
    i,j = np.indices((10,10))
    graph = coo_matrix((np.ones(tet.size*10,dtype=np.int32),
                        (tet[:,i.ravel()].ravel(),tet[:,j.ravel()].ravel())),shape=(n,n))
    order = reverse_cuthill_mckee(graph.tocsr(),symmetric_mode=True)
    fixed = np.zeros((n,3),bool)
    for support in case.supports:
        fixed[support.node,np.array(support.dofs)-1] = True
    mapping = np.full((n,3),-1,dtype=int)
    size = int((~fixed).sum())
    free = np.arange(n*3).reshape(n,3)[order][~fixed[order]]
    mapping.ravel()[free] = np.arange(size)
    width = int(np.ptp(order.argsort()[tet],axis=1).max()*3+3)
    gib = width*size*8/(2**30)
    if gib>max_gib:
        raise ValueError(f"Cholesky band needs {gib:.2f} GiB. Use a smaller mesh or increase --band-gib.")
    aero = applied_forces(case)
    body,_ = body_loads(mesh,density,rpm*math.pi/30,[0.,0.,0.])
    tip = _tip(mesh)
    def solve(rhs,preload=None):
        band = np.zeros((width,size),order="F")
        for ids,k in _elements(case,preload):
            dofs = mapping[ids].reshape(-1,30)
            batch,r,c = np.nonzero((dofs[:,:,None]>=dofs[:,None,:]) & (dofs[:,None,:]>=0))
            col = dofs[batch,c]
            np.add.at(band,(dofs[batch,r]-col,col),k[batch,r,c])
        if progress:
            progress(f"Factoring {size} DOF, band width {width}, {gib:.2f} GiB")
        f = cholesky_banded(band,lower=True,overwrite_ab=True,check_finite=False)
        u = np.zeros((n,3,len(rhs)))
        force = np.column_stack([v.ravel()[free] for v in rhs])
        u.reshape(-1,len(rhs))[free] = cho_solve_banded((f,True),force,check_finite=False)
        del band,f
        # Reassemble element forces without storing a second copy of the global matrix.
        internal = np.zeros_like(u)
        for ids,k in _elements(case,preload):
            ku = k@u[ids].reshape(-1,30,len(rhs))
            np.add.at(internal,ids,ku.reshape(-1,10,3,len(rhs)))
        res = np.linalg.norm(internal.reshape(-1,len(rhs))[free]-force,axis=0)/np.maximum(np.linalg.norm(force,axis=0),1.)
        if not np.isfinite(res).all() or max(res)>1e-5:
            raise ValueError("Reference solve failed equilibrium")
        return u,res

    initial,r0 = solve([aero,body])
    loaded,r1 = solve([aero],initial[:,:,1])
    def row(speed,field,res):
        x,y,z = tip@field
        return dict(preload_rpm=speed,solid_axial_m=float(-z),solid_tangent_m=float(-x),
                    solid_radial_m=float(y),residual=float(res))
    return dict(method="Polynomial C3D10 tensor assembly and LAPACK banded Cholesky",
                free_dofs=size,band_gib=gib,preload_residual=float(r0[1]),
                rows=[row(0.,initial[:,:,0],r0[0]),row(rpm,loaded[:,:,0],r1[0])])
