"""Reduce ANVIL nodal loads to blade roots and an independent shaft balance."""
import math

import numpy as np


def frame(rotor,blade):
    """Rows are outward radial, increasing azimuth and +Z in KATANA axes."""
    angle = math.radians(rotor.phase_deg)+math.tau*(blade-1)/rotor.blade_count
    c,s = math.cos(angle),math.sin(angle)
    return np.array([[-s,c,0.],[-c,-s,0.],[0.,0.,1.]])


def wrench(report):
    return np.array(report["applied_force_N"]+report["applied_moment_Nm"],float)


def local_load(shaft,axes,root):
    """Loads transmitted to the grip. Constraint reactions have opposite sign."""
    force = axes @ shaft[:3]
    moment = axes @ (shaft[3:]-np.cross(root,shaft[:3]))
    return dict(radial_N=float(force[0]),tangential_N=float(force[1]),axial_N=float(force[2]),
                torsion_Nm=float(moment[0]),flap_Nm=float(moment[1]),edge_Nm=float(moment[2]))


def _close(actual,target,scale,label):
    if not np.all(np.isfinite(actual)) or not np.all(np.abs(actual-target)<=1.e-9*np.maximum(1.,scale)):
        raise ValueError(f"Load balance failed for {label}")


def reduce_loads(rotor,point,audits):
    """Cross-check integrated rigid motion independently of nodal summation."""
    if sorted(a["blade"] for a in audits)!=list(range(1,rotor.blade_count+1)):
        raise ValueError("Require one transfer per physical blade")
    applied = np.zeros(6)
    aero_total = np.zeros(6)
    rigid = np.zeros(6)
    first = np.zeros(3)
    mass = inertia = 0.
    roots = []
    omega = rotor.rotation*rotor.omega
    reference = audits[0]["body"]
    alpha = reference["angular_accel_z_rad_s2"]
    uniform = np.subtract(reference["gravity_m_s2"],reference["hub_acceleration_m_s2"])
    for a in audits:
        i = a["blade"]
        body = a["body"]
        if (body["shaft_origin_m"]!=[0.,0.,0.] or body["omega_rad_s"]!=omega or
                any(body[k]!=reference[k] for k in ("angular_accel_z_rad_s2","gravity_m_s2","hub_acceleration_m_s2"))):
            raise ValueError("Inconsistent motion or shaft origin")
        m = body["mass_kg"]
        center = np.asarray(body["centroid_m"])
        j = body["polar_inertia_kg_m2"]
        if not (math.isfinite(m) and math.isfinite(j) and m>0 and j>0):
            raise ValueError("Invalid mass or shaft inertia")
        axes = frame(rotor,i)
        root = rotor.sections[0][0]*rotor.radius_m*axes[0]
        aero = wrench(a["aerodynamic_balance"])
        parts = {k:np.array(v["force_N"]+v["moment_Nm"]) for k,v in body["components"].items()}
        centrifugal = parts["centrifugal"]
        spin = parts["spin_acceleration"]
        x,y,_ = center
        _close(centrifugal[:3],m*omega**2*np.array([x,y,0.]),m*omega**2*rotor.radius_m,"centrifugal force")
        _close(centrifugal[5],0.,j*omega**2,"centrifugal torque")
        _close(spin[:3],m*alpha*np.array([y,-x,0.]),m*abs(alpha)*rotor.radius_m,"spin force")
        _close(spin[5],-alpha*j,abs(alpha*j),"spin torque")
        _close(parts["gravity_and_hub_acceleration"],m*np.r_[uniform,np.cross(center,uniform)],
               m*np.linalg.norm(uniform)*max(1.,rotor.radius_m),"gravity and translation")
        net = wrench(a["balance"])
        body_total = sum(parts.values())
        _close(net,aero+body_total,np.abs(aero)+sum(map(np.abs,parts.values())),"combined blade")
        applied += net
        aero_total += aero
        rigid += body_total
        first += m*center
        mass += m
        inertia += j
        components = {k:local_load(w,axes,root) for k,w in dict(parts,aerodynamic=aero).items()}
        roots.append(dict(blade=i,root_m=root.tolist(),centroid_m=center.tolist(),mass_kg=m,
                          polar_inertia_kg_m2=j,density_kg_m3=body["density_kg_m3"],
                          centrifugal_radial_N_per_kg=components["centrifugal"]["radial_N"]/m,
                          combined=local_load(net,axes,root),components=components))
    expected = np.array([0.,0.,point["thrust_N"],0.,0.,-point["torque_Nm"]])
    _close(aero_total,expected,np.abs(expected),"aerodynamic shaft")
    expected += rigid
    # Retain the actual first moment of the independently meshed blades.
    # Slight mesh mass differences can give a nonzero residual rotating force.
    x,y,_ = first
    expected[:3] = (mass*uniform+omega**2*np.array([x,y,0.])+alpha*np.array([y,-x,0.])
                    +np.array([0.,0.,point["thrust_N"]]))
    expected[5] = -point["torque_Nm"]-alpha*inertia+np.cross(first,uniform)[2]
    _close(applied,expected,np.abs(expected),"assembled shaft")
    return dict(mass_kg=mass,polar_inertia_kg_m2=inertia,centroid_m=(first/mass).tolist(),
                omega_rad_s=omega,angular_accel_z_rad_s2=alpha,gravity_m_s2=reference["gravity_m_s2"],
                hub_acceleration_m_s2=reference["hub_acceleration_m_s2"],
                applied=applied.tolist(),expected=expected.tolist(),
                max_force_error_N=float(max(abs(applied[:3]-expected[:3]))),
                max_moment_error_Nm=float(max(abs(applied[3:]-expected[3:]))),roots=roots,
                convention="KATANA XYZ about shaft origin. Loads on grip at first CAD station radius on "
                           "the radial axis. Positive radial outward, tangent with increasing angle, axial +Z. "
                           "Moments about those axes are torsion, flap and edge.")


def root_table(loading):
    return [dict(blade=r["blade"],mass_kg=r["mass_kg"],density_kg_m3=r["density_kg_m3"],
                 polar_inertia_kg_m2=r["polar_inertia_kg_m2"],
                 centrifugal_radial_N_per_kg=r["centrifugal_radial_N_per_kg"],component=k,**values)
            for r in loading["roots"] for k,values in dict(r["components"],combined=r["combined"]).items()]
