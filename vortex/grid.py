"""Axisymmetric staggered finite-volume grid and pressure projection."""
import os

import numpy as np

from .case import MAX_CELLS, MAX_DOMAIN_SCALE


def dimensions(n,scale):
    nr = round(3*n*scale)
    return nr,3*nr


MAX_SHAPE = dimensions(MAX_CELLS,MAX_DOMAIN_SCALE)


class Grid:
    # u is axial on z faces, v radial on r faces, angular momentum and p cell-centered.
    def __init__(self, case):
        n = case.cells_per_radius
        nr, nz = dimensions(n,case.domain_scale)
        self.shape = nr, nz
        self.plane = nr
        self.h = case.radius_m / n
        self.r = (np.arange(nr)[:, None] + 0.5) * self.h
        self.rf = np.arange(nr + 1)[:, None] * self.h
        self.z = (np.arange(nz) + 0.5 - self.plane) * self.h
        self.volume = 2 * np.pi * self.r[:, 0] * self.h**2
        self.ambient = case.axial_m_s
        self.nu = case.viscosity_m2_s + case.eddy_viscosity_ratio * case.tip_speed * case.radius_m
        self.native = None
        library = os.environ.get("VORTEX_TRANSPORT_LIBRARY")
        if library:
            from .native_flux import Transport
            self.native = Transport(library)
        self._prepare_projection()

    def _prepare_projection(self):
        # Diagonalize -h² div grad. Symmetrize the radial operator with sqrt(r).
        # Fixed upstream flux, axis symmetry, zero gauge pressure at side and exit.
        nr, nz = self.shape
        r = self.r[:, 0]
        off = -self.rf[1:-1, 0] / np.sqrt(r[1:] * r[:-1])
        matrix = 2 * np.eye(nr) + np.diag(off, 1) + np.diag(off, -1)
        matrix[-1, -1] += self.rf[-1, 0] / r[-1]  # half-cell to boundary
        eigen, modes = np.linalg.eigh(matrix)
        self.forward = modes.T * np.sqrt(r)
        self.inverse = modes / np.sqrt(self.r)
        k = (np.arange(nz) + 0.5) * np.pi / nz
        # The axial eigenbasis is the orthonormal type-IV cosine transform.
        # Reuse the dense NumPy path on small grids and without SciPy.
        self.dct = None
        if nz >= 256:
            try:
                from scipy.fft import dct
            except ImportError:
                pass
            else:
                self.dct = dct
        if self.dct is None:
            self.cosine = np.cos(np.outer(np.arange(nz) + 0.5, k)) * np.sqrt(2 / nz)
        self.kernel = -self.h**2 / (eigen[:, None] + 4 * np.sin(k / 2)**2)

    def divergence(self, u, v):
        return (np.diff(u, axis=1) + np.diff(self.rf * v, axis=0) / self.r) / self.h

    def project(self, u, v, dt):
        """Update both face arrays in place and return kinematic gauge pressure."""
        radial = self.forward @ self.divergence(u, v)
        if self.dct is None:
            modes = radial @ self.cosine
            impulse = self.inverse @ (modes * self.kernel) @ self.cosine.T
        else:
            modes = self.dct(radial,type=4,norm="ortho",workers=1,overwrite_x=True)
            modes *= self.kernel
            impulse = self.inverse @ self.dct(modes,type=4,norm="ortho",workers=1,overwrite_x=True)
        u[:, 1:-1] -= np.diff(impulse, axis=1) / self.h
        u[:, -1] += 2 * impulse[:, -1] / self.h
        v[1:-1] -= np.diff(impulse, axis=0) / self.h
        v[-1] += 2 * impulse[-1] / self.h
        return impulse / dt

    def transport(self, u, v, angular):
        """First-order donor-cell convection and centered molecular diffusion."""
        if self.native is not None:
            return self.native(self,u,v,angular)
        h, nu, r, rf = self.h, self.nu, self.r, self.rf
        uc = 0.5 * (u[:, :-1] + u[:, 1:])
        vc = 0.5 * (v[:-1] + v[1:])
        w = angular / r
        # Dual grid around the internal axial faces. Boundary inflow carries ambient u.
        uf = u[:, 1:-1]
        vr = 0.5 * (v[:, 1:] + v[:, :-1])
        dz = np.diff(u, axis=1)
        dr = np.empty_like(vr)
        dr[1:-1] = np.diff(uf, axis=0)
        dr[0] = 0
        dr[-1] = np.where(vr[-1] < 0, 2 * (self.ambient - uf[-1]), 0)
        flux_z = uc * np.where(uc >= 0, u[:, :-1], u[:, 1:]) - nu / h * dz
        flux_r = np.zeros_like(vr)
        flux_r[1:-1] = vr[1:-1] * np.where(vr[1:-1] >= 0, uf[:-1], uf[1:])
        flux_r[-1] = vr[-1] * np.where(vr[-1] >= 0, uf[-1], self.ambient)
        du = -(np.diff(flux_z, axis=1) +
               np.diff(rf * (flux_r - nu / h * dr), axis=0) / r) / h

        # Radial dual volumes, including centrifugal acceleration and vector Laplacian.
        rv = rf[1:-1]
        uz = (r[1:] * u[1:] + r[:-1] * u[:-1]) / (2 * rv)
        vf = v[1:-1]
        flux_r = vc * np.where(vc >= 0, v[:-1], v[1:]) - nu / h * np.diff(v, axis=0)
        flux_z = np.empty_like(uz)
        flux_z[:, 1:-1] = (uz[:, 1:-1] * np.where(uz[:, 1:-1] >= 0, vf[:, :-1], vf[:, 1:])
                           - nu / h * np.diff(vf, axis=1))
        # Zero cross-flow and zero swirl at the inlet, half a cell away.
        flux_z[:, 0] = -2 * nu / h * vf[:, 0]
        flux_z[:, -1] = np.maximum(uz[:, -1], 0) * vf[:, -1]
        dv = -(np.diff(flux_z, axis=1) + np.diff(r * flux_r, axis=0) / rv) / h
        dv += (0.5 * (w[:-1] + w[1:]))**2 / rv - nu * vf / rv**2

        # Transport r*w conservatively. Radial viscous torque is proportional
        # to r² (dw/dr - w/r), zero for solid-body rotation.
        fz = np.empty_like(u)
        fz[:, 1:-1] = (uf * np.where(uf >= 0, angular[:, :-1], angular[:, 1:])
                       - nu / h * np.diff(angular, axis=1))
        fz[:, 0] = -2 * nu / h * angular[:, 0]
        fz[:, -1] = np.maximum(u[:, -1], 0) * angular[:, -1]
        fr = np.zeros_like(v)
        fr[1:-1] = vf * np.where(vf >= 0, angular[:-1], angular[1:])
        fr[1:-1] -= nu * (rv / h * np.diff(w, axis=0) - 0.5 * (w[1:] + w[:-1]))
        fr[-1] = np.maximum(v[-1], 0) * angular[-1]
        dl = -(np.diff(fz, axis=1) + np.diff(rf * fr, axis=0) / r) / h
        return du, dv, dl
