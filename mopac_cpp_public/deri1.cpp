// deri1.cpp — C++ translation of MOPAC 2016 "deri1.F90" (complete).

// ============================================================================
// 【中文导读】deri1.cpp —— 能量对笛卡尔坐标的非松弛导数
// ----------------------------------------------------------------------------
// 对应 MOPAC 2016 deri1.F90（已完整移植）。作用：对“非变分优化”波函数
// （CI/开壳等）计算能量对某一笛卡尔坐标的一阶导数，并在 MO 基下组装
// 非松弛 Fock 导数（F/FD），供 deri2 的松弛项（CPHF/Z-vector）使用。
// 约定：1-based 索引；矩阵按 Fortran 列主序平铺；导数积分由 dcart 路径给出。
// 阅读顺序：deri1() 主循环 → 逐坐标的密度/积分累加 → 返回 F、FD 块。
// ============================================================================

// Computes the non-relaxed derivative of the non-variationally optimized
// wavefunction energy with respect to one Cartesian coordinate, and the
// non-relaxed Fock matrix derivative in MO basis (F/FD) as required by the
// relaxation section (deri2).
//
// Packed arrays (f/fd/scalar/fmat/hmat/wmat) follow the Fortran 1-based
// convention: element 0 is padding. xy follows the F90 column-major index
// xy(i,j,k,l) = ((l-1)*nmos + (k-1))*nmos*nmos + (j-1)*nmos + i (1-based
// semantic; physical element 0 padding). work comes in as
// vector<vector<double>> sized (norbs+1) x (norbs+1); the internal flat
// buffer wf is 1-based semantic (physical offset i == Fortran element i).

//
// 【中文导读】deri1() —— 非弛豫部分的解析导数
// ---------------------------------------------------------------------------
// 计算波函数对单个笛卡尔坐标的（未弛豫）导数：构造 Fock 导数 F/FD 的 MO
// 基表示，写入 f/fd，并给出非弛豫能量导数；随后由 deri2 做弛豫修正。
// 打包数组 1-based（0 号 padding）；xy 是四维 MO 导数索引。

#include "deri1.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "common_arrays_C.h"
#include "derivs_C.h"
#include "dhcore.h"
#include "dfock2.h"
#include "dijkl1.h"
#include "funcon_C.h"
#include "helect.h"
#include "mecid.h"
#include "mecih.h"
#include "meci_C.h"
#include "molkst_C.h"
#include "mxm.h"
#include "mtxm.h"
#include "supdot.h"

using namespace common_arrays_C;
using namespace derivs_C;
using namespace funcon_C;
using namespace meci_C;
using namespace molkst_C;

static int icalcn = 0;
static double const_step = 0.0;  // F90 save

void deri1(int number, double& grad,
           std::vector<double>& fv, int minear,
           std::vector<double>& fd,
           const std::vector<double>& scalar,
           std::vector<std::vector<double>>& work) {
    if (icalcn != numcal) {
        wmat.clear();
        wmat.resize(std::max(n2elec + mpack,
                     std::max((lab * (lab + 1)) / 2,
                     std::max(20 * mpack, maxci * (maxci + 1) / 2))));
        hmat.clear();
        hmat.resize(std::max((lab * (lab + 1)) / 2,
                     std::max(20 * minear, mpack)));
        fmat.clear();
        fmat.resize(std::max((lab * (lab + 1)) / 2,
                     std::max(20 * minear, mpack)));
        const_step = fpc_9;
        icalcn = numcal;
    }
    double step = 1.0e-3;

    // 2-point finite difference for the integral derivatives: stored in
    // hmat (1-electron) and wmat (2-electron), without dividing by step.
    static const bool _dprof = std::getenv("DERIPROF") != nullptr;
    static long long _t_dh = 0, _t_df = 0, _t_he = 0, _t_mo = 0,
                     _t_dij = 0, _t_ci = 0, _t_all = 0, _n = 0;
    long long _c0 = 0;
    auto _us = []() {
        return (long long)std::chrono::duration_cast<std::chrono::microseconds>(
                   std::chrono::steady_clock::now().time_since_epoch())
            .count();
    };
    long long _c1 = 0;
    if (_dprof) { _c0 = _us(); }
    int nati = (number - 1) / 3 + 1;
    int natx = number - 3 * (nati - 1);
    std::vector<double> coord_flat(3 * numat + 1);
    for (int a = 1; a <= numat; ++a)
        for (int x = 1; x <= 3; ++x)
            coord_flat[(a - 1) * 3 + (x - 1)] = coord[x-1][a];
    double enucl2 = 0.0;
    dhcore(coord_flat.data(), hmat.data(), wmat.data(), enucl2, nati, natx,
           step);
    step = 0.5 / step;
    if (_dprof) { _t_dh += _us() - _c0; _c1 = _us(); }

    // Non-relaxed Fock matrix derivative in AO basis, divided by step.
    for (int i = 1; i <= mpack; ++i) fmat[i] = hmat[i];
    dfock2(fmat.data(), p.data(), pa.data(), wmat.data(), numat,
           nfirst.data(), nlast.data(), nati);
    if (_dprof) { _t_df += _us() - _c1; _c1 = _us(); }

    // Derivative of the SCF-only energy (before CI correction).
    grad = (helect(norbs, p.data(), hmat.data(), fmat.data()) + enucl2) *
           step;
    if (_dprof) { _t_he += _us() - _c1; _c1 = _us(); }
    for (int i = 1; i <= mpack; ++i) fmat[i] *= step;

    // Column-major flat MO coefficients: c(ip,i) -> cflat[(i-1)*norbs+ip].
    std::vector<double> cflat(norbs * norbs + 1, 0.0);
    for (int i = 1; i <= norbs; ++i)
        for (int ip = 1; ip <= norbs; ++ip)
            cflat[(i - 1) * norbs + ip] = c[ip][i];

    // PART 1: work(n,n) = fmat * c(n,n). fmat is a 1-based-padding buffer
    // (Fortran element n sits at physical n), so hoff=1.
    // Size mirrors Fortran dernvo.F90: allocate(work( max(norbs^2+45*lm61,
    // (lab*(lab+1))/2, n2elec+mpack) )). The CI path (mecid/mecih/supdot)
    // writes/reads wf[1..lab] and PART1 needs norbs*norbs, so allocate at
    // least max(norbs^2, lab*(lab+1)/2, n2elec+mpack)+1.
    const int wf_n =
        std::max(norbs * norbs,
                 std::max(lab * (lab + 1) / 2, n2elec + mpack)) + 1;
    std::vector<double> wf(wf_n, 0.0);
    for (int i = 1; i <= norbs; ++i)
        supdot(&wf[(i - 1) * norbs], fmat.data(), &cflat[(i - 1) * norbs],
               norbs, 1);

    // PART 2: f(ij) = (C'*WORK)(i,j), off-diagonal blocks only.
    // 1) open-closed, 2) virtual-closed, 3) virtual-open.
    // cflat/wf are 1-based-padding buffers (physical offset == Fortran
    // element number); matrix-segment starts therefore carry a +1 so the
    // 0-based access inside mtxm/mxm hits the Fortran 1-based element.
    int l = 1;
    if (nbo[2] != 0 && nbo[1] != 0) {
        mtxm(&cflat[nbo[1] * norbs + 1], nbo[2], &wf[1], norbs, &fv[l],
             nbo[1]);
        l += nbo[2] * nbo[1];
    }
    if (nbo[3] != 0 && nbo[1] != 0) {
        mtxm(&cflat[nopen * norbs + 1], nbo[3], &wf[1], norbs, &fv[l],
             nbo[1]);
        l += nbo[3] * nbo[1];
    }
    if (nbo[3] != 0 && nbo[2] != 0)
        mtxm(&cflat[nopen * norbs + 1], nbo[3],
             &wf[nbo[1] * norbs + 1], norbs, &fv[l], nbo[2]);
    for (int i = 1; i <= minear; ++i) fv[i] *= scalar[i];

    // PART 3: super-vector FD, CI-active diagonal blocks, unscaled.
    l = 1;
    int nend = 0, ninit = 0, n2 = 0;
    for (int loop = 1; loop <= 3; ++loop) {
        ninit = nend + 1;
        nend = nend + nbo[loop];
        int n1 = std::max(ninit, nelec + 1);
        n2 = std::min(nend, nelec + nmos);
        if (n2 < n1) continue;
        for (int i = n1; i <= n2; ++i) {
            if (i <= ninit) continue;
            mxm(&cflat[(i - 1) * norbs + 1], 1,
                &wf[(ninit - 1) * norbs + 1], norbs, &fd[l], i - ninit);
            l += i - ninit;
        }
    }
    int ncol = n2 - ninit + 1;
    if (ncol > 0 && n2 < norbs) {
        mtxm(&cflat[n2 * norbs + 1], norbs - n2,
             &wf[(ninit - 1) * norbs + 1], norbs, &fd[l], ncol);
        l += ncol * (norbs - n2);
    }

    // CI-active Fock eigenvalue derivatives, stored in FD (continued).
    int lcut = l;
    for (int i = nelec + 1; i <= nelec + nmos; ++i) {
        double s = 0.0;
        for (int k = 1; k <= norbs; ++k)
            s += cflat[(i - 1) * norbs + k] * wf[(i - 1) * norbs + k];
        fd[l] = s;
        ++l;
    }

    // CI-active 2-electron integral derivatives, stored in xy. F90 passes
    // (wmat, fmat, hmat, fmat) as (w, cij, wcij, ckl); fmat is reused as
    // scratch inside dijkl1. cv is the active-MO slice c(ip, nelec+i).
    std::vector<std::vector<double>> cv(norbs, std::vector<double>(nmos, 0.0));
    for (int ip = 1; ip <= norbs; ++ip)
        for (int i = 1; i <= nmos; ++i)
            cv[ip - 1][i - 1] = c[ip][nelec + i];
    dijkl1(cv, norbs, nati, wmat, fmat, hmat, fmat, xy);
    if (_dprof) { _t_mo += _us() - _c1; _c1 = _us(); }
    // xy is indexed by the F90 column-major linear index minus one
    // (physical element 0 == xy(1,1,1,1)); scale the whole active block.
    for (int i = 0; i < nmos * nmos * nmos * nmos; ++i) xy[i] *= step;
    if (_dprof) { _t_dij += _us() - _c1; _c1 = _us(); }

    // Build the CI matrix derivative, stored in wmat. eigs starts at the
    // Fortran element lcut (fd is 1-based-padding), so pass offset lcut-1.
    double gse = 0.0;
    mecid(&fd[lcut], gse, eigb.data(), wf.data(), xy.data());
    mecih(wf.data(), wmat.data(), nmos, &lab, xy.data());
    if (_dprof) { _t_ci += _us() - _c1; _c1 = _us(); }

    // Non-relaxed CI contribution to the energy derivative. vectci is
    // 1-based-padding: state i starts at Fortran element j=(i-1)*lab+1.
    double sum = 0.0;
    for (int i = 1; i <= nstate; ++i) {
        int j = (i - 1) * lab + 1;
        // vectci is 1-based-padding (meci writes vectci[1..lab]); F90 reads
        // vectci(j) with j=1 => physical element 1. supdot's g[] is
        // physically 0-based (g[1] reads physical element 1), so pass
        // &vectci[j-1] to make g[1] == vectci(j) == physical j.
        supdot(wf.data(), wmat.data(), &vectci[j - 1], lab);
        for (int k = 1; k <= lab; ++k)
            sum += vectci[j + k - 1] * wf[k];
    }
    grad = (grad + sum / nstate) * const_step;

    // Copy the flat work buffer back into the out-parameter (1-based rows).
    for (int i = 1; i <= norbs; ++i)
        for (int j = 1; j <= norbs; ++j)
            work[i][j] = wf[(j - 1) * norbs + i];
    if (_dprof) {
        _t_all += _us() - _c0;
        ++_n;
        std::fprintf(stderr,
                     "DERIPROF n=%lld dh=%lld df=%lld he=%lld mo=%lld "
                     "dij=%lld ci=%lld all=%lld\n",
                     _n, _t_dh, _t_df, _t_he, _t_mo, _t_dij, _t_ci, _t_all);
    }
}
