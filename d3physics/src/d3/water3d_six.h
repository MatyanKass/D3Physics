// D3 Physics 3D: the 6 x 6 system of a body in the water, velocity and spin. Internal.
#pragma once

#include "d3/physics/d3/math3.h"

namespace d3::phys::dim3 {

struct Six { float a[6][6] = {}; float r[6] = {}; };
// Gauss without pivoting: the matrix is symmetric and positive.
inline void solveSix(Six& s) {
    for (int k = 0; k < 6; ++k) {
        const float d = s.a[k][k];
        if (!(d > 0)) { s.r[k] = 0; continue; }
        const float id = 1.0f / d;
        for (int i = k + 1; i < 6; ++i) {
            const float f = s.a[i][k] * id;
            if (f == 0) continue;
            for (int j = k; j < 6; ++j) s.a[i][j] -= f * s.a[k][j];
            s.r[i] -= f * s.r[k];
        }
    }
    for (int k = 5; k >= 0; --k) {
        float v = s.r[k];
        for (int j = k + 1; j < 6; ++j) v -= s.a[k][j] * s.r[j];
        s.r[k] = s.a[k][k] > 0 ? v / s.a[k][k] : 0.0f;
    }
}
inline void addSym(Six& s, int at, const Sym3& m) {
    s.a[at][at] += m.xx; s.a[at + 1][at + 1] += m.yy; s.a[at + 2][at + 2] += m.zz;
    s.a[at][at + 1] += m.xy; s.a[at + 1][at] += m.xy; s.a[at][at + 2] += m.xz; s.a[at + 2][at] += m.xz; s.a[at + 1][at + 2] += m.yz; s.a[at + 2][at + 1] += m.yz;
}

}  // namespace d3::phys::dim3
