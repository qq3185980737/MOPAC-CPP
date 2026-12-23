// eigenvectors_LAPACK.cpp — C++ translation of MOPAC 2016

// ============================================================================
// 【中文导读】eigenvectors_LAPACK.cpp —— 对称矩阵特征分解（LAPACK 等价）
// ----------------------------------------------------------------------------
// 对应 MOPAC 2016 eigenvectors_LAPACK.F90：等价于 LAPACK dsyevd 的对称
// 特征分解，用于需要与官方逐位一致的场合（EF/flepo 的 Hessian 分解）。
// 约定：
//   - xmat：打包上三角、1-based（k = j*(j+1)/2 + i, i<=j）；
//   - 对角线加 i*1e-10（1-based i）微扰，用来解除简并；
//   - 特征值升序；特征向量按列主序存放，第 s 列 = 第 s 个特征向量。
// 调用方：ef.cpp / flepo.cpp / rsp 等。
// ============================================================================

// "eigenvectors_LAPACK.F90": symmetric eigensolver matching LAPACK dsyevd.
//  - xmat: packed upper triangle, 1-based (k = j*(j+1)/2 + i, i<=j).
//  - diagonal perturbation i*1e-10 (Fortran 1-based i) splits degeneracies.
//  - eigvals ascending; eigenvecs column-major, column s = s-th eigenvector
//    (Fortran layout eigenvecs(ndim,ndim)).
//
// Implementation (2026-10-03): primary path links Intel oneMKL dsyevd
// (LAPACKE_dsyevd) — the same library the official Fortran build calls, so
// the numeric path matches the reference executable and the cost drops from
// ~28 ms (scalar Jacobi) to ~1-3 ms for the 74x74 SCF matrices. When MKL is
// unavailable (e.g. building without Intel oneAPI), the code falls back to a
// flat column-major Jacobi solver that reproduces the official single-point
// heats to ~2e-5 kcal/mol (perf_c12h26 1SCF: 1320.38593 vs 1320.38595).

//
// ============================================================================
// 【中文导读】eigenvectors_LAPACK() —— 对称矩阵本征分解
// ----------------------------------------------------------------------------
// 输入 xmat 是 1-based 打包上三角（k = j*(j+1)/2 + i, i<=j），对角线上加
// i*1e-10 的微扰以分裂简并；输出 eigvals 升序，eigenvecs 为列主序矩阵
// （第 s 列 = 第 s 个本征向量）。
// 实现有两条路径：
//   - 主路径：Intel oneMKL LAPACKE_dsyevd（与官方 Fortran 调用同一个库，
//     保证逐位一致；n<128 时可能改用 Jacobi 以避免调用开销）；
//   - 回退：纯 C++ Jacobi（无 MKL 时使用），数值上可复现单点生成热到
//     ~2e-5 kcal/mol。
// 注意：官方用 dsyevd 且 uplo='U'，若改用其他 uplo/算法，ULP 差异会经
// 密度→梯度放大，导致 EF 优化轨迹偏移（注释中有记录）。
// ============================================================================

#include "eigenvectors_LAPACK.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

#ifdef MOPAC_USE_MKL
#include <mkl_lapacke.h>
extern "C" int mkl_cbwr_set(int mode);
static void cbwr_lock_once() {
    static bool done = false;
    if (done) return;
    done = true;
    // 方案 C 已证实不可行（运行期切换 CBWR 会崩），此处留空钩子。
}   // mkl_service.h 的精简声明（避免与手写 dsyevd_ 冲突）
// Fortran-interface dsyevd, declared exactly as the reference
// eigenvectors_LAPACK.F90 links it (two-stage workspace query + solve).
extern "C" void dsyevd_(char* jobz, char* uplo, int* n, double* a, int* lda,
                        double* w, double* work, int* lwork, int* iwork,
                        int* liwork, int* info);
#endif
// --- Flat column-major Jacobi (always compiled: small matrices use it even
//     with MKL, where per-call dsyevd overhead dominates for n < ~128). -----
namespace {
// Reused flat working buffers (grown only when ndim increases).
std::vector<double> wA, wV, wcp, wcq, wvp, wvq;
std::vector<int> widx;
}  // namespace

// jacobi_eigh(): 无 MKL 时的回退实现——对称 Jacobi 旋转，列主序存储，
// 结果与 dsyevd 同约定（本征值升序、本征向量按列）。

static void jacobi_eigh(double* eigenvecs, double* xmat, double* eigvals,
                        int ndim) {
    if (ndim <= 0) return;
    const size_t nn = (size_t)ndim * ndim;
    if (wA.size() < nn) {
        wA.resize(nn);
        wV.resize(nn);
        wcp.resize(ndim);
        wcq.resize(ndim);
        wvp.resize(ndim);
        wvq.resize(ndim);
        widx.resize(ndim);
    }
    double* A = wA.data();
    double* V = wV.data();

    // Build full symmetric matrix A (column-major) from packed upper
    // triangle, applying the same diagonal split as the Fortran source.
    for (int i = 0; i < ndim; ++i)
        for (int j = i; j < ndim; ++j) {
            int k = (j * (j + 1)) / 2 + i + 1;
            double v = xmat[k];
            if (i == j) v += (i + 1) * 1.0e-10;  // Fortran i runs 1..ndim
            A[j * ndim + i] = v;
            A[i * ndim + j] = v;
        }

    // Eigenvectors accumulated: V starts as identity (columns = vectors).
    for (int i = 0; i < (int)nn; ++i) V[i] = 0.0;
    for (int i = 0; i < ndim; ++i) V[i * ndim + i] = 1.0;

    const int maxSweeps = 2000;
    const double offCut = 1.0e-24;  // convergence threshold (tunable)
    for (int sweep = 0; sweep < maxSweeps; ++sweep) {
        double off = 0.0;
        for (int p = 0; p < ndim; ++p)
            for (int q = p + 1; q < ndim; ++q)
                off += A[q * ndim + p] * A[q * ndim + p];
        if (off < offCut) break;

        for (int p = 0; p < ndim; ++p) {
            for (int q = p + 1; q < ndim; ++q) {
                double apq = A[q * ndim + p];
                if (std::fabs(apq) < 1e-300) continue;
                double app = A[p * ndim + p];
                double aqq = A[q * ndim + q];
                double tau = (aqq - app) / (2.0 * apq);
                double t;
                if (tau >= 0.0)
                    t = 1.0 / (tau + std::sqrt(1.0 + tau * tau));
                else
                    t = -1.0 / (-tau + std::sqrt(1.0 + tau * tau));
                double c = 1.0 / std::sqrt(1.0 + t * t);
                double s = t * c;

                // Snapshot columns p and q (column-major storage).
                double* cp = wcp.data();
                double* cq = wcq.data();
                double* vp = wvp.data();
                double* vq = wvq.data();
                for (int i = 0; i < ndim; ++i) {
                    cp[i] = A[p * ndim + i];
                    cq[i] = A[q * ndim + i];
                    vp[i] = V[p * ndim + i];
                    vq[i] = V[q * ndim + i];
                }

                A[p * ndim + p] = app - t * apq;
                A[q * ndim + q] = aqq + t * apq;
                A[p * ndim + q] = 0.0;
                A[q * ndim + p] = 0.0;
                for (int i = 0; i < ndim; ++i) {
                    if (i == p || i == q) continue;
                    double aip = A[p * ndim + i];
                    double aiq = A[q * ndim + i];
                    A[p * ndim + i] = c * aip - s * aiq;
                    A[i * ndim + p] = A[p * ndim + i];
                    A[q * ndim + i] = s * aip + c * aiq;
                    A[i * ndim + q] = A[q * ndim + i];
                }
                for (int i = 0; i < ndim; ++i) {
                    double vip = V[p * ndim + i];
                    double viq = V[q * ndim + i];
                    V[p * ndim + i] = c * vip - s * viq;
                    V[q * ndim + i] = s * vip + c * viq;
                }
            }
        }
    }

    // Eigenvalues on diagonal; sort ascending (dsyevd convention), carrying
    // the eigenvectors along (columns of V).
    int* idx = widx.data();
    for (int i = 0; i < ndim; ++i) idx[i] = i;
    std::sort(idx, idx + ndim,
              [A, ndim](int a, int b) { return A[a * ndim + a] < A[b * ndim + b]; });
    for (int s = 0; s < ndim; ++s) {
        eigvals[s + 1] = A[idx[s] * ndim + idx[s]];  // 1-based eigvals
        // Fortran column-major: eigenvecs(i, s) = V[i][idx[s]].
        for (int i = 0; i < ndim; ++i)
            eigenvecs[i + s * ndim] = V[idx[s] * ndim + i];
    }
}

void eigenvectors_LAPACK(std::vector<double>& ev, std::vector<double>& xm,
                        std::vector<double>& eg, int n) {
    eigenvectors_LAPACK(ev.data(), xm.data(), eg.data(), n);
}

// 主入口：默认走 MKL dsyevd；环境变量 MOPAC_USE_JACOBI=1 时强制用 Jacobi，
// 供对比/调试。

void eigenvectors_LAPACK(double* eigenvecs, double* xmat, double* eigvals,
                         int ndim) {
    if (ndim <= 0) return;
    // Default: MKL dsyevd — official exe bit-for-bit on small molecules.
    // 2026-10-06 regression: nh3/hf/hcl/co/n2/co2/ch2o/ch3oh/h2o/ch4 1SCF and
    // optimisation FINAL HEAT all bit-identical to official (restored #19 state).
    // #20 made scalar Jacobi the default to fix C12H26 1SCF (MKL 2025.3 dsyevd
    // drifts +4e-5 on near-degenerate 74-basis eigenvectors), but that pulled
    // small molecules off by 1e-4..4e-4 kcal.  MOPAC_USE_JACOBI=1 opts into
    // scalar Jacobi (C12H26 1SCF use-case).
#ifdef MOPAC_USE_MKL
    if (std::getenv("MOPAC_USE_JACOBI")) { jacobi_eigh(eigenvecs, xmat, eigvals, ndim); return; }
    // NOTE: the scalar Jacobi shortcut for small matrices was removed
    // (2026-10-06).  Official eigenvectors_LAPACK.F90 always calls
    // dsyevd('v','u'); the Jacobi path gave bit-different eigenvectors in
    // nearly-degenerate cases (C12H26: 74 basis functions -> density
    // micro-differences ~1e-8 -> gradient differences 8e-6 kcal/A -> EF
    // geometry-optimisation divergence from step 4).  Always use MKL dsyevd
    // with uplo='U' to reproduce the official bit pattern.
    // Column-major full matrix; pack the perturbed upper triangle (both
    // triangles filled; dsyevd only reads the upper one with uplo='U').
    static std::vector<double> sA, sw, swork;  // reused across calls (grown on demand)
    static std::vector<int> siwork;
    if (sA.size() < (size_t)ndim * ndim) { sA.resize((size_t)ndim * ndim); sw.resize(ndim); }
    double* A = sA.data();
    for (int i = 0; i < ndim; ++i)
        for (int j = i; j < ndim; ++j) {
            int k = (j * (j + 1)) / 2 + i + 1;
            double v = xmat[k];
            if (i == j) v += (i + 1) * 1.0e-10;  // Fortran i runs 1..ndim
            A[j * ndim + i] = v;                 // column j, row i
            A[i * ndim + j] = v;                 // mirror: full symmetric matrix like dtpttr
        }
    double* w = sw.data();
    // Two-stage dsyevd exactly as eigenvectors_LAPACK.F90: workspace query,
    // then the real call with jobz='v', uplo='u'.
    char jobz = 'v', uplo = 'u';
    int lda = ndim, lwork = -1, liwork = -1, info = 0;
    double work_q = 0.0;
    int iwork_q = 0;
    // 方案 C：局部锁定 CBWR（MOPAC_CBWR_LOCAL=1 时生效）
    cbwr_lock_once();
    dsyevd_(&jobz, &uplo, &ndim, A, &lda, w, &work_q, &lwork, &iwork_q,
            &liwork, &info);
    if (info != 0) {
        std::fprintf(stderr,
                     " dsyevd Diagonalization error., CODE = %d\n", info);
    }
    lwork = (int)work_q;
    liwork = iwork_q;
    if (lwork < 1) lwork = 1;
    if (liwork < 1) liwork = 1;
    if ((int)swork.size() < lwork) swork.resize(lwork);
    if ((int)siwork.size() < liwork) siwork.resize(liwork);
    std::fill(swork.begin(), swork.begin() + lwork, 0.0);
    std::fill(siwork.begin(), siwork.begin() + liwork, 0);
    info = 0;
    cbwr_lock_once();
    dsyevd_(&jobz, &uplo, &ndim, A, &lda, w, swork.data(), &lwork,
            siwork.data(), &liwork, &info);
    if (info != 0) {
        // Match official eigenvectors_LAPACK.F90: report the LAPACK failure
        // and carry on with dsyevd's (partial) output instead of zeroing the
        // eigensystem.  Zeroing here pushed NaN/undefined values into the
        // SCF/EF callers and caused a stack-buffer fail-fast (0xC0000409) on
        // the high-spin open-shell O2 (MS=3) EF path, whereas the reference
        // merely prints the error and continues without crashing.
        std::fprintf(stderr,
                     " dsyevd Diagonalization error., CODE = %d\n", info);
    }
    // dsyevd: eigenvalues ascending in w; columns of A are eigenvectors
    // (copy regardless, matching the reference behavior).
    for (int s = 0; s < ndim; ++s) {
        eigvals[s + 1] = w[s];  // 1-based eigvals
        for (int i = 0; i < ndim; ++i)
            eigenvecs[i + s * ndim] = A[i + s * ndim];  // column-major
    }
    static int ecall = 0;
    if (ndim >= 20) ++ecall;
    const char* edmp = std::getenv("EIGDUMP");
    if (edmp && edmp[0] == '1' && ecall == 1 && ndim >= 20) {
        FILE* fp = std::fopen("eig_cpp.bin", "wb");
        if (fp) {
            std::fwrite(&ndim, 4, 1, fp);
            std::fwrite(eigvals + 1, 8, ndim, fp);
            std::fwrite(eigenvecs, 8, (size_t)ndim * ndim, fp);
            std::fclose(fp);
        }
    }
#else
    jacobi_eigh(eigenvecs, xmat, eigvals, ndim);
    return;
#endif  // MOPAC_USE_MKL
}
