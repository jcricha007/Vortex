// Optional fused finite-volume fluxes for the NumPy grid in vortex/grid.py.
// No Python, library or platform headers are required.
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C" __attribute__((visibility("default")))
#endif

namespace {
inline double donor(double speed, double left, double right) {
    return speed * (speed >= 0 ? left : right);
}
inline double flux(double speed, double left, double right, double diff) {
    return donor(speed, left, right) - diff * (right - left);
}
inline double outflow(double speed) {
    return speed > 0 ? speed : 0;
}
}

API void vortex_transport_v1(int nr, int nz, double h, double nu, double ambient,
                             const double* r, const double* rf, const double* u,
                             const double* v, const double* angular,
                             double* du, double* dv, double* dl) {
    const double diff = nu / h;
    const int stride = nz + 1;
    for (int i = 0; i < nr; ++i) {
        const double* a = u + i * stride;
        const double* b = v + i * nz;
        const double* L = angular + i * nz;
        const double ri = r[i];
        const bool last = i == nr - 1;

        // Axial momentum on interior z faces. The outer inflow is half
        // a cell from the prescribed ambient axial velocity.
        double zin = flux(0.5*(a[0]+a[1]), a[0], a[1], diff);
        for (int j = 1; j < nz; ++j) {
            const double zout = flux(0.5*(a[j]+a[j+1]), a[j], a[j+1], diff);
            const double vm = 0.5 * (b[j-1] + b[j]);
            const double vp = 0.5 * (b[nz+j-1] + b[nz+j]);
            const double inner = i == 0 ? 0 : flux(vm, a[j-stride], a[j], diff);
            const double outer = last
                ? (vp < 0 ? vp*ambient - 2*diff*(ambient-a[j]) : vp*a[j])
                : flux(vp, a[j], a[stride+j], diff);
            du[i*(nz-1)+j-1] = -(zout-zin + (rf[i+1]*outer - rf[i]*inner)/ri)/h;
            zin = zout;
        }

        // Torque flux on radial faces and angular momentum at cell centres.
        zin = -2*diff*L[0];
        for (int j = 0; j < nz; ++j) {
            const double w = L[j] / ri;
            const double zout = j+1 == nz ? outflow(a[nz])*L[j] : flux(a[j+1], L[j], L[j+1], diff);
            double inner = 0;
            if (i > 0) {
                const double wm = L[j-nz] / r[i-1];
                inner = donor(b[j], L[j-nz], L[j])
                    - nu*(rf[i]/h*(w-wm) - 0.5*(w+wm));
            }
            double outer = outflow(b[nz+j])*L[j];
            if (!last) {
                const double wp = L[j+nz] / r[i+1];
                outer = donor(b[nz+j], L[j], L[j+nz])
                    - nu*(rf[i+1]/h*(wp-w) - 0.5*(wp+w));
            }
            dl[i*nz+j] = -(zout-zin + (rf[i+1]*outer - rf[i]*inner)/ri)/h;
            zin = zout;
        }

        // Radial momentum at face i. No update at the axis or outer wall.
        if (i == 0) continue;
        const double face = rf[i];
        zin = -2*diff*b[0];
        for (int j = 0; j < nz; ++j) {
            const double speed = (ri*a[j+1]+r[i-1]*a[j+1-stride])/(2*face);
            const double zout = j+1 == nz ? outflow(speed)*b[j] : flux(speed, b[j], b[j+1], diff);
            const double inner = flux(0.5*(b[j-nz]+b[j]), b[j-nz], b[j], diff);
            const double outer = flux(0.5*(b[j]+b[nz+j]), b[j], b[nz+j], diff);
            const double swirl = 0.5*(L[j-nz]/r[i-1]+L[j]/ri);
            dv[(i-1)*nz+j] = -(zout-zin + (ri*outer - r[i-1]*inner)/face)/h
                + (swirl*swirl/face - nu*b[j]/(face*face));
            zin = zout;
        }
    }
}
