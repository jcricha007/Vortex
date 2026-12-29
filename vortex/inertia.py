"""Consistent rotating-frame loads on a homogeneous quadratic solid, in SI."""
import numpy as np

from .case import number
from .transfer import balance


def _rule(shape):
    # Duffy map. N_i * x * det(J) has degree <= 7 for curved C3D10 elements.
    # The cube Jacobian adds at most two powers. Five Gauss points integrate degree 9.
    x, w = np.polynomial.legendre.leggauss(5)
    u, v, t = np.stack(np.meshgrid(*([(x+1)/2]*3), indexing="ij")).reshape(3, -1)
    weights = np.prod(np.meshgrid(*([w/2]*3), indexing="ij"), axis=0).ravel() * (1-u)**2 * (1-v)
    bary = np.stack(((1-u)*(1-v)*(1-t), u, (1-u)*v, (1-u)*(1-v)*t), axis=1)
    values, gradients = zip(*(shape(row) for row in bary))
    return np.asarray(values), np.asarray(gradients), weights


def _vector(raw, label):
    if not isinstance(raw, (tuple, list)) or len(raw) != 3:
        raise ValueError(f"Supply three components for {label}")
    return np.array([number(x, label) for x in raw])


def body_loads(mesh, density, omega, origin, *, angular_accel=0., gravity=(0., 0., 0.),
               acceleration=(0., 0., 0.), element_density=None, blade_mass_kg=None):
    """Positive angular acceleration is spin-up in the specified rotor direction."""
    from anvil.solids import shape

    if blade_mass_kg is not None:
        blade_mass_kg = number(blade_mass_kg,"Blade mass")
        if density is not None or element_density is not None or blade_mass_kg<=0:
            raise ValueError("Supply a positive mass per blade instead of a density")
        density = 1.  # Integrate the actual quadratic mesh volume before normalizing.
    density = number(density, "Solid density")
    if density <= 0:
        raise ValueError("Use a positive solid density in kg/m3")
    gravity = _vector(gravity, "gravity")
    acceleration = _vector(acceleration, "hub acceleration")
    omega = number(float(omega),"Signed angular speed")
    if omega==0 and angular_accel:
        raise ValueError("Spin-up requires a defined rotation direction")
    alpha = number(angular_accel, "Angular acceleration") * np.sign(omega)
    xyz = np.asarray(mesh.nodes, float)
    origin = np.asarray(origin,float)
    if origin.shape!=(3,) or not np.isfinite(origin).all():
        raise ValueError("Invalid shaft origin")
    tet = np.asarray(mesh.tetrahedra)
    if element_density is not None:
        element_density = np.asarray(element_density,float)
        if (element_density.shape!=(len(tet),) or not np.isfinite(element_density).all()
                or np.any(element_density<=0)):
            raise ValueError("Supply one positive density per tetrahedron")
    n, grad, weight = _rule(shape)
    # Signed consistent weights at quadratic nodes can be negative. Integrate at
    # physical quadrature points first, then project to the element shape functions.
    moments = np.zeros((len(xyz), 4))
    mass, first = 0., np.zeros(3)
    polar_inertia = 0.
    total_force, total_moment = np.zeros(3), np.zeros(3)
    spin = np.array([[omega**2, alpha, 0.], [-alpha, omega**2, 0.], [0., 0., 0.]])
    uniform = gravity - acceleration
    for start in range(0, len(tet), 512):
        ids = tet[start:start+512]
        coords = xyz[ids] - origin
        jac = grad.transpose(0, 2, 1) @ coords[:, None, :, :]
        det = np.linalg.det(jac)
        if not np.all(np.isfinite(det) & (det > 0)):
            raise ValueError("Invalid quadratic element Jacobian during mass integration")
        rho = density if element_density is None else element_density[start:start+len(ids),None]
        dm = rho * (det * weight)
        r = n @ coords
        mr = dm[:, :, None] * r
        mass += dm.sum()
        first += mr.sum(axis=(0, 1))
        polar_inertia += np.sum(mr[:, :, :2] * r[:, :, :2])
        df = mr @ spin.T + dm[:, :, None] * uniform
        total_force += df.sum(axis=(0, 1))
        total_moment += np.cross(r + origin, df).sum(axis=(0, 1))
        weighted = np.concatenate((dm[:, :, None], mr), axis=2)
        np.add.at(moments, ids, n.T @ weighted)
    if not np.isfinite(mass) or mass <= 0:
        raise ValueError("Invalid integrated mass")
    volume = float(mass/density) if element_density is None else None
    if blade_mass_kg is not None:
        density = blade_mass_kg/volume
        moments *= density
        first *= density
        polar_inertia *= density
        total_force *= density
        total_moment *= density
        mass = blade_mass_kg
    centrifugal = moments[:, 1:] * [omega**2, omega**2, 0.]
    euler = moments[:, [2, 1, 3]] * [alpha, -alpha, 0.]
    translation = moments[:, :1] * uniform
    combined = centrifugal + euler + translation
    components = {}
    for name, forces in (("centrifugal", centrifugal), ("spin_acceleration", euler),
                         ("gravity_and_hub_acceleration", translation)):
        components[name] = dict(force_N=forces.sum(axis=0).tolist(),
                                moment_Nm=np.cross(xyz, forces).sum(axis=0).tolist())
    check = balance(xyz, combined, xyz, combined, expected=np.r_[total_force, total_moment])
    return combined, dict(density_kg_m3=density if element_density is None else None,
                          specified_blade_mass_kg=blade_mass_kg,volume_m3=volume,
                          mass_kg=float(mass), centroid_m=(origin+first/mass).tolist(),
                          polar_inertia_kg_m2=float(polar_inertia), shaft_origin_m=origin.tolist(),
                          omega_rad_s=omega, angular_accel_z_rad_s2=float(alpha),
                          gravity_m_s2=gravity.tolist(), hub_acceleration_m_s2=acceleration.tolist(),
                          components=components, balance=check)
