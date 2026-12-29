"""Engineering constants in the KATANA frame and root rotational compliance."""
import numpy as np

from .case import number


def grip(values):
    if values is None:
        return None
    if not isinstance(values,(list,tuple)) or len(values)!=2:
        raise ValueError("Specify flap and edge grip stiffness in N m/rad")
    k = [number(v,"Grip stiffness") for v in values]
    if min(k)<=0:
        raise ValueError("Both grip stiffnesses must be positive")
    return k


def material(spec):
    """Symmetric compliance for engineering strains xx yy zz xy yz zx."""
    if not isinstance(spec,dict) or set(spec)!={"E_pa","G_pa","nu"}:
        raise ValueError("Supply orthotropic E_pa, G_pa and nu triples")
    def triple(name):
        data = spec[name]
        if not isinstance(data,list) or len(data)!=3:
            raise ValueError("Supply three "+name+" values")
        return [number(v,name) for v in data]
    young,shear,nu = (triple(k) for k in ("E_pa","G_pa","nu"))
    if min(*young,*shear)<=0:
        raise ValueError("Elastic and shear moduli must be positive")
    s = np.diag(1./np.array(young+shear))
    for i,j,value in [(0,1,nu[0]),(0,2,nu[1]),(1,2,nu[2])]:
        s[i,j] = s[j,i] = -value/young[i]
    if not np.isfinite(s).all() or np.linalg.eigvalsh(s)[0]<=0 or np.linalg.cond(s)>1e10:
        raise ValueError("Orthotropic compliance must be positive definite and well conditioned")
    return np.linalg.inv(s)


def coupling(mesh,free,k):
    """Map free DOFs and root rotations about +X and +Z to the full displacement."""
    from scipy.sparse import coo_matrix,diags
    root = np.flatnonzero(~free.any(axis=1))
    if (not len(root) or set(root)!=set(mesh.region_nodes("ymin"))
            or np.any(free.any(axis=1)!=free.all(axis=1))):
        raise ValueError("Grip flexibility requires a fully supported ymin face only")
    xyz = np.asarray(mesh.nodes)[root]
    if np.max(abs(xyz[:,1]))>1e-7:
        raise ValueError("Grip pivot must lie at the shaft origin on y=0")
    dof = np.flatnonzero(free)
    rows = (root[:,None]*3+np.arange(3)).ravel()
    n = len(dof)
    # Rigid root motion about the shaft origin, u = rotation cross position.
    values = np.r_[np.ones(n),np.cross([1.,0.,0.],xyz).ravel(),np.cross([0.,0.,1.],xyz).ravel()]
    indices = np.r_[np.arange(n),np.full(len(rows),n),np.full(len(rows),n+1)]
    p = coo_matrix((values,(np.r_[dof,rows,rows],indices)),shape=(free.size,n+2)).tocsr()
    p.eliminate_zeros()
    return p,diags(np.r_[np.zeros(n),k],format="csc")
