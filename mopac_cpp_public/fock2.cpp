// fock2.cpp 鈥?C++ translation of MOPAC 2016 "fock2.F90".
// Forms the two-electron two-center repulsion part of the Fock matrix.
// 1-based packing convention: f/ptot/p/w/wj/wk all 1-based (index 0 padding).

//
// ============================================================================
// 銆愪腑鏂囧璇汇€慺ock2() 鈥斺€?鐢ㄥ瘑搴︾煩闃?P 鏋勫缓 Fock 鐭╅樀鐨勫弻鐢靛瓙閮ㄥ垎
// ----------------------------------------------------------------------------
// 瀵瑰簲 fock2.F90銆俰ter() 姣忚疆 SCF 閮戒細璋冪敤锛欶 = H + 鍙岀數瀛愯础鐚?P)銆?// 鏂囦欢鍐呯粨鏋勶細
//   - fockdorbs(): d 杞ㄩ亾锛堟垨澶ц建閬撳潡锛夌殑鍙屼腑蹇冪Н鍒嗚础鐚?(ij|kl)锛?//   - fock1dorbs(): 涓€涓績 d 杞ㄩ亾鍧楋紱
//   - addfck(): COSMO 淇锛堝凡鎺ョ嚎 cosmo.cpp 鐪熷疄瀹炵幇锛夛紱
//   - fock2(): 涓诲叆鍙ｂ€斺€旀寜鍘熷瓙瀵?(i,j) 閬嶅巻锛岀敤 W 鐨勫綋鍓嶆父鏍?kk 鍙栫Н鍒嗭紝
//     鎶婂簱浠?浜ゆ崲椤圭疮鍔犺繘 F銆傚垎鏀寜杞?閲嶅師瀛? hh锛坖ab+kab锛?00 椤瑰潡锛夈€?//     hl銆乴l锛屼互鍙婂懆鏈熸€т綋绯伙紙id!=0锛夌殑鍥涢噸寰幆銆?// 鏁扮粍绾﹀畾锛欶/P/W 鍧囦负 1-based 鎵撳寘涓嬩笁瑙掞紝绱㈠紩 j*(j-1)/2+i锛泈 娓告爣 kk 鐨?// 鎺ㄨ繘椤哄簭蹇呴』涓?Fortran 瀹屽叏涓€鑷达紝鍚﹀垯 W 浼氶敊浣嶃€?// 绾跨▼妯″瀷锛氶粯璁や覆琛屼互淇濋€愪綅涓€鑷达紱鍙湁瀵兼暟璺緞锛坉cart锛夊拰 OpenMP/纭畾鎬?// 骞惰锛圡OPAC_DSPAR锛夋墠浣跨敤绾跨▼绉佹湁 Fock 绱姞鍣紝瑙佹枃浠跺悗鍗婅鏄庛€?// ============================================================================

#include "fock2.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>
#include "molkst_C.h"
#include "cosmo.h"
#include "cosmo_C.h"
#include "jab.h"
#include "kab.h"
#include "common_arrays_C.h"


namespace {

// 【修复7】把三处调试开关的环境查询提到进程级一次性读取。原来 F7SUM /
// CXXWH / F7TRACE 的 getenv 位于 fock2 的原子对循环/每次调用路径上，
// EF 梯度阶段被触发数百万次，单次 getenv 约 1 us 量级。
const bool kDbgF7SUM = std::getenv("F7SUM") != nullptr;
const bool kDbgCXXWH = std::getenv("CXXWH") != nullptr;
const bool kDbgF7TRACE = std::getenv("F7TRACE") != nullptr;

// thread_local: the derivative path (dcart) calls fock2 concurrently from
// multiple OpenMP threads; each thread keeps its own lookup tables, one-time
// init flag and per-atom density block buffer.
thread_local std::vector<int> ifact, i1fact;
thread_local int icalcn = 0;
thread_local int ione = 1;
thread_local bool lid = true;
thread_local int jindex[257] = {};
// Reused flat buffer for per-atom density blocks: row i occupies [i*82, i*82+81].
// Allocated once, grown only if a larger numat appears (MOPAC allows numat up to
// 46000, so a fixed static array would be a latent overflow).
thread_local std::vector<double> ptot2buf;
thread_local int ptot2_rows = 0;

// fockdorbs: general d-orbital (or large) two-center block.
// 涓枃锛歞 杞ㄩ亾锛堟垨澶у潡锛夊弻涓績璐＄尞銆俰a>ja 涓?ia<=ja 涓ょ瀛樺偍/閬嶅巻椤哄簭瀵瑰簲
// F90 鐨勪袱涓垎鏀紝aa/bb 鏄瑙掑潡 1銆侀潪瀵硅鍧?2 鐨勬潈閲嶃€?
void fockdorbs(int ia, int ib, int ja, int jb, std::vector<double>& f,
               const std::vector<double>& p, const std::vector<double>& ptot,
               const std::vector<double>& w, int& kr, const std::vector<int>& fact) {
    if (ia > ja) {
        for (int i = ia; i <= ib; ++i) {
            int ka = fact[i];
            double aa = 2.0;
            for (int j = ia; j <= i; ++j) {
                if (i == j) aa = 1.0;
                int kb = fact[j];
                int ij = ka + j;
                for (int k = ja; k <= jb; ++k) {
                    int kc = fact[k];
                    int ik = ka + k;
                    int jk = kb + k;
                    double bb = 2.0;
                    for (int l = ja; l <= k; ++l) {
                        if (k == l) bb = 1.0;
                        int il = ka + l;
                        int jl = kb + l;
                        int kl = kc + l;
                        kr = kr + 1;
                        double a = w[kr];
                        f[ij] += bb * a * ptot[kl];
                        f[kl] += aa * a * ptot[ij];
                        a = a * aa * bb * 0.25;
                        f[ik] -= a * p[jl];
                        f[il] -= a * p[jk];
                        f[jk] -= a * p[il];
                        f[jl] -= a * p[ik];
                    }
                }
            }
        }
    } else {
        int kref = kr;
        int nn = jb - ja + 1;
        nn = (nn * (nn + 1)) / 2;
        int n1 = 0;
        for (int i = ja; i <= jb; ++i) {
            int ka = fact[i];
            double aa = 2.0;
            for (int j = ja; j <= i; ++j) {
                n1 = n1 + 1;
                if (i == j) aa = 1.0;
                int kb = fact[j];
                int ij = ka + j;
                int n2 = 0;
                for (int k = ia; k <= ib; ++k) {
                    int kc = fact[k];
                    int ik = ka + k;
                    int jk = kb + k;
                    double bb = 2.0;
                    for (int l = ia; l <= k; ++l) {
                        n2 = n2 + 1;
                        if (k == l) bb = 1.0;
                        int il = ka + l;
                        int jl = kb + l;
                        int kl = kc + l;
                        kr = kr + 1;
                        double a = w[kref + (n2 - 1) * nn + n1];
                        f[ij] += bb * a * ptot[kl];
                        f[kl] += aa * a * ptot[ij];
                        a = a * aa * bb * 0.25;
                        f[ik] -= a * p[jl];
                        f[il] -= a * p[jk];
                        f[jk] -= a * p[il];
                        f[jl] -= a * p[ik];
                    }
                }
            }
        }
    }
}

// 2026-10 淇锛氬垹闄ら伄钄?cosmo.cpp 鐪熷疄瀹炵幇鐨勭┖ addfck锛涜皟鐢ㄧ偣鏀逛负
// addfck(density, fock)锛圕++ 瀹炵幇鐨勫弬鏁伴『搴忎负 (pin=density, fin=Fock)锛夈€?
} // namespace

void fock1dorbs(std::vector<double>& f, const std::vector<double>& ptot,
                const std::vector<double>& pa, int mpack,
                const std::vector<double>& w,
                int& kr, int ia, int ib, int ilim) {
    // F90 declares w(ilim,ilim) but indexes it as w(ijw,klw) with packed
    // ijw/klw up to ilim*(ilim+1)/2, i.e. it reads w(kk+1) in column-major
    // order with a stride of ilim, running past the ilim*ilim window into
    // the neighbouring integral blocks.  Reproduce that exact addressing on
    // the full global w array; do not copy a small window.
    int kk = kr;
    for (int i = ia; i <= ib; ++i) {
        int iw = i - ia + 1;
        for (int j = ia; j <= i; ++j) {
            int jw = j - ia + 1;
            int ij = (i * (i - 1)) / 2 + j;
            int ijw = (iw * (iw - 1)) / 2 + jw;
            double sum = 0.0;
            for (int k = ia; k <= ib; ++k) {
                int kw = k - ia + 1;
                for (int l = ia; l <= ib; ++l) {
                    int lw = l - ia + 1;
                    int ip = std::max(k, l), jp = std::min(k, l);
                    int ijp = (ip * (ip - 1)) / 2 + jp;
                    int im = std::max(kw, lw), jm = std::min(kw, lw);
                    int klw = (im * (im - 1)) / 2 + jm;
                    im = std::max(kw, jw); jm = std::min(kw, jw);
                    int ikw = (im * (im - 1)) / 2 + jm;
                    im = std::max(lw, iw); jm = std::min(lw, iw);
                    int jlw = (im * (im - 1)) / 2 + jm;
                    sum = sum + ptot[ijp] * w[kk + ijw + (klw - 1) * ilim] -
                           pa[ijp] * w[kk + ikw + (jlw - 1) * ilim];
                }
            }
            if (i == 4 && j == 1 && kDbgF7SUM) {
                unsigned long long qh; std::memcpy(&qh, &sum, 8);
                std::fprintf(stderr, "F7SUM %016llx\n", qh);
            }
            f[ij] += sum;
        }
    }
    kr += ilim * ilim;
}

// fock2 涓诲叆鍙ｏ細f 鏄疮鍔犲櫒锛宲tot 鏄€诲瘑搴︼紙UHF 鏃朵负 alpha+beta锛夛紱mpack 涓?// 鎵撳寘闀垮害銆傚嚱鏁板厛鎶?ptot 澶嶅埗鎴愭寜鍘熷瓙鍒嗗潡鐨?ptot2 缂撳瓨锛岀劧鍚庨亶鍘嗗師瀛愬銆?
void fock2(std::vector<double>& f, const std::vector<double>& ptot,
           std::vector<double>& p, const std::vector<double>& w,
           const std::vector<double>& wj, const std::vector<double>& wk,
           int numat, const std::vector<int>& nfirst, const std::vector<int>& nlast,
           int mode) {
    using namespace molkst_C;
    bool deriv = numat < 0;
    numat = std::abs(numat);
    if (numat == 0) return;
    auto t0 = std::chrono::steady_clock::now();
    static thread_local long long n_hh = 0, n_hl = 0, n_ll = 0, n_fd = 0, n_pr = 0;
    static thread_local long long t_hh = 0, t_hl = 0, t_ll = 0, t_fd = 0, t_pr = 0;
    if (icalcn != molkst_C::numcal) {
        ifact.assign(molkst_C::norbs + 4, 0);
        i1fact.assign(molkst_C::norbs + 4, 0);
        for (int i = 1; i <= molkst_C::norbs; ++i) {
            ifact[i] = (i * (i - 1)) / 2;
            i1fact[i] = ifact[i] + i;
        }
        int m = 0;
        for (int i = 1; i <= 4; ++i)
            for (int j = 1; j <= 4; ++j) {
                int ij = std::min(i, j);
                int ji = i + j - ij;
                for (int k = 1; k <= 4; ++k) {
                    int ik = std::min(i, k);
                    for (int l = 1; l <= 4; ++l) {
                        m = m + 1;
                        int kl = std::min(k, l);
                        int lk = k + l - kl;
                        int jl = std::min(j, l);
                        jindex[m] = (ifact[ji] + ij) * 10 + ifact[lk] + kl - 10;
                    }
                }
            }
        lid = molkst_C::id == 0;
        ione = (molkst_C::id != 0) ? 0 : 1;
        icalcn = molkst_C::numcal;
    }
    // ptot2 rows are fully overwritten below (m = 1..block^2 <= 81), so no
    // clearing is needed -- avoids one heap allocation per SCF iteration.
    if (numat > ptot2_rows) {
        ptot2buf.resize((size_t)(numat + 1) * 82);
        ptot2_rows = numat;
    }
    int l = 0;
    for (int i = 1; i <= numat; ++i) {
        int ia = nfirst[i];
        int ib = nlast[i];
        int m = 0;
        for (int j = ia; j <= ib; ++j)
            for (int k = ia; k <= ib; ++k) {
                m = m + 1;
                int jk = std::min(j, k);
                int kj = k + j - jk;
                jk = jk + (kj * (kj - 1)) / 2;
                ptot2buf[(size_t)i * 82 + m] = ptot[jk];
            }
    }
    int kk = 0;

    // Phase-3: per-thread initialisation of the thread_local scratch buffers
    // (ifact, i1fact, jindex, ptot2buf).  OpenMP worker threads start with
    // default-constructed thread_local objects, so they must be filled inside
    // the parallel region -- otherwise fockdorbs/jab/kab read out of bounds
    // (this was the NB>1 access violation).
    auto init_thread_scratch = [&]() {
        const int norb = molkst_C::norbs;
        ifact.assign((size_t)norb + 4, 0);
        i1fact.assign((size_t)norb + 4, 0);
        for (int i = 1; i <= norb; ++i) {
            ifact[i] = (i * (i - 1)) / 2;
            i1fact[i] = ifact[i] + i;
        }
        int m = 0;
        for (int i = 1; i <= 4; ++i)
            for (int j = 1; j <= 4; ++j) {
                int ij = std::min(i, j);
                int ji = i + j - ij;
                for (int k = 1; k <= 4; ++k) {
                    for (int l = 1; l <= 4; ++l) {
                        ++m;
                        int kl = std::min(k, l);
                        int lk = k + l - kl;
                        jindex[m] = (ifact[ji] + ij) * 10 + ifact[lk] + kl - 10;
                    }
                }
            }
        ptot2buf.assign((size_t)(numat + 1) * 82, 0.0);
        for (int i = 1; i <= numat; ++i) {
            int ia = nfirst[i];
            int ib = nlast[i];
            int mm = 0;
            for (int j = ia; j <= ib; ++j)
                for (int k = ia; k <= ib; ++k) {
                    ++mm;
                    int jk = std::min(j, k);
                    int kj = k + j - jk;
                    jk = jk + (kj * (kj - 1)) / 2;
                    ptot2buf[(size_t)i * 82 + mm] = ptot[jk];
                }
        }
    };

    // ---- atom-pair body shared by the serial and OpenMP paths ----

    // 浠ヤ笅鍘熷瓙瀵瑰惊鐜綋鍦ㄤ覆琛屻€丱penMP銆佺‘瀹氭€у苟琛岋紙MOPAC_DSPAR 鍒嗘《锛変笁鏉?    // 璺緞闂村叡浜紱kk锛圵 娓告爣锛夐殢姣忎釜鍘熷瓙瀵规寜鍥哄畾椤哄簭鎺ㄨ繘銆?
    // kk (w cursor) is advanced inside; f_out is the Fock accumulator (f in
    // serial, a per-thread private copy under OpenMP).
    auto work_pair = [&](int ii, int jj, int& kk, std::vector<double>& f_out) {
        int ia = nfirst[ii];
        int ib = nlast[ii];
        int ja = nfirst[jj];
        int jb = nlast[jj];
        if (lid) {
            if (ib - ia >= 6 || jb - ja >= 6) {
                auto b0 = std::chrono::steady_clock::now();
                fockdorbs(ia, ib, ja, jb, f_out, p, ptot, w, kk, ifact);
                t_fd += std::chrono::duration_cast<std::chrono::nanoseconds>(
                            std::chrono::steady_clock::now() - b0).count();
                ++n_fd;
            } else if (ib - ia >= 3 && jb - ja >= 3) {
                auto b0 = std::chrono::steady_clock::now();
                // heavy-atom - heavy-atom: jab + kab, w block 100

                // 涓枃锛氶噸鍘熷瓙-閲嶅師瀛愬锛屽簱浠戦」鐢?jab銆佷氦鎹㈤」鐢?kab锛學 姣忓鎺ㄨ繘 100銆?
                double pja[17] = {}, pjb[17] = {}, pk[17] = {};
                for (int mm = 1; mm <= 16; ++mm) {
                    pja[mm] = ptot2buf[(size_t)ii * 82 + mm];
                    pjb[mm] = ptot2buf[(size_t)jj * 82 + mm];
                }
                jab(ia, ja, pja, pjb, &w[kk], f_out.data());
                int ll = 1;
                for (int i = ia; i <= ib; ++i) {
                    int i1 = ifact[i] + ja;
                    for (int j = ll; j <= ll + 3; ++j) {
                        pk[j] = p[i1];
                        i1 = i1 + 1;
                    }
                    ll = 4 + ll;
                }
                kab(ia, ja, pk, &w[kk], f_out.data());
                kk = kk + 100;
                t_hh += std::chrono::duration_cast<std::chrono::nanoseconds>(
                            std::chrono::steady_clock::now() - b0).count();
                ++n_hh;
            } else if (ib - ia >= 3 && ja == jb) {
                auto b0 = std::chrono::steady_clock::now();
                // heavy-atom ii - light-atom jj  (F90 fock2.F90:190-233)
                double sumdia = 0.0, sumoff = 0.0;
                int ll = i1fact[ja];          // F90:199 ll=i1fact(ja) (light jj diagonal)
                int k = 0;
                for (int i = 0; i <= 3; ++i) {
                    int j1 = ifact[ia + i] + ia - 1;  // F90:202 j1=ifact(ia+i)+ia-1 (heavy ii)
                    if (i > 0) {
                        for (int j = 1; j <= i; ++j) {
                            f_out[j + j1] += ptot[ll] * w[j + kk + k];
                            sumoff += ptot[j + j1] * w[j + kk + k];
                        }
                        k = i + k;
                        j1 = i + j1;
                    }
                    j1 = j1 + 1;
                    k = k + 1;
                    f_out[j1] += ptot[ll] * w[kk + k];
                    sumdia += ptot[j1] * w[kk + k];
                }
                f_out[ll] = f_out[ll] + sumoff * 2.0 + sumdia;
                k = 0;
                for (int i = ia; i <= ib; ++i) {
                    int i1 = ifact[i] + ja;
                    double sum = 0.0;
                    for (int j = 1; j <= ib - ia + 1; ++j)
                        sum += p[ifact[j - 1 + ia] + ja] * w[kk + jindex[j + k]];
                    k = ib - ia + 1 + k;
                    f_out[i1] -= sum;
                }
                kk = kk + 10;
                t_hl += std::chrono::duration_cast<std::chrono::nanoseconds>(
                            std::chrono::steady_clock::now() - b0).count();
                ++n_hl;
            } else if (jb - ja >= 3 && ia == ib) {
                auto b0 = std::chrono::steady_clock::now();
                double sumdia = 0.0, sumoff = 0.0;
                int ll = i1fact[ia];          // F90:243 ll=i1fact(ia) (light ii diagonal)
                int k = 0;
                for (int i = 0; i <= 3; ++i) {
                    int j1 = ifact[ja + i] + ja - 1;  // F90:246 j1=ifact(ja+i)+ja-1 (heavy jj)
                    if (i > 0) {
                        for (int j = 1; j <= i; ++j) {
                            f_out[j + j1] += ptot[ll] * w[j + kk + k];
                            sumoff += ptot[j + j1] * w[j + kk + k];
                        }
                        k = i + k;
                        j1 = i + j1;
                    }
                    j1 = j1 + 1;
                    k = k + 1;
                    f_out[j1] += ptot[ll] * w[kk + k];
                    sumdia += ptot[j1] * w[kk + k];
                }
                f_out[ll] = f_out[ll] + sumoff * 2.0 + sumdia;
                k = ifact[ia] + ja;
                int j = 0;
                for (int i = k; i <= k + 3; ++i) {
                    double sum = 0.0;
                    for (int ll2 = 1; ll2 <= 4; ++ll2)
                        sum += p[ll2 - 1 + k] * w[kk + jindex[ll2 + j]];
                    j = 4 + j;
                    f_out[i] -= sum;
                }
                kk = kk + 10;
                t_hl += std::chrono::duration_cast<std::chrono::nanoseconds>(
                            std::chrono::steady_clock::now() - b0).count();
                ++n_hl;
            } else {
                auto b0 = std::chrono::steady_clock::now();
                // light-atom - light-atom
                int i1 = i1fact[ia];
                int j1 = i1fact[ja];
                int ij = i1 + ja - ia;
                f_out[i1] += ptot[j1] * w[kk + 1];
                f_out[j1] += ptot[i1] * w[kk + 1];
                f_out[ij] -= p[ij] * w[kk + 1];
                kk = kk + 1;
                t_ll += std::chrono::duration_cast<std::chrono::nanoseconds>(
                            std::chrono::steady_clock::now() - b0).count();
                ++n_ll;
            }
        } else {
            auto b0 = std::chrono::steady_clock::now();
            // periodic / solid-state general four-fold loop
            for (int i = ia; i <= ib; ++i) {
                int ka = ifact[i];
                for (int j = ia; j <= i; ++j) {
                    int kb = ifact[j];
                    int ij = ka + j;
                    double aa = 2.0;
                    if (i == j) aa = 1.0;
                    for (int k = ja; k <= jb; ++k) {
                        int kc = ifact[k];
                        int ik = (i >= k) ? ka + k : 0;
                        int jk = (j >= k) ? kb + k : 0;
                        for (int ll = ja; ll <= k; ++ll) {
                            int il = (i >= ll) ? ka + ll : 0;
                            int jl = (j >= ll) ? kb + ll : 0;
                            int kl = kc + ll;
                            double bb = 2.0;
                            if (k == ll) bb = 1.0;
                            kk = kk + 1;
                            double aj = wj[kk];
                            double ak = wk[kk];
                            if (kl > ij) continue;
                            if (i == k && aa + bb < 2.1) {
                                f_out[ij] += aj * ptot[kl];
                            } else {
                                f_out[ij] += bb * aj * ptot[kl];
                                f_out[kl] += aa * aj * ptot[ij];
                                double a = ak * aa * bb * 0.25;
                                if (jl > 0) f_out[ik] -= a * p[jl];
                                if (jk > 0) f_out[il] -= a * p[jk];
                                if (jk > 0) f_out[jk] -= a * p[il];
                                if (jl > 0) f_out[jl] -= a * p[ik];
                            }
                        }
                    }
                }
            }
            t_pr += std::chrono::duration_cast<std::chrono::nanoseconds>(
                        std::chrono::steady_clock::now() - b0).count();
            ++n_pr;
        }
    };
#ifdef _OPENMP

    // 骞惰绛栫暐锛氭櫘閫氬垎瀛?闈炲鏁拌矾寰勫彲閫?OpenMP锛涜鏂囩敤鐨勭‘瀹氭€ц矾寰?    // 锛圡OPAC_DSPAR锛夋妸鍘熷瓙瀵规寜鍥哄畾椤哄簭鍒嗗埌 NB 涓《銆佸悇妗剁鏈?Fock锛?    // 鏈€鍚庢寜妗跺簭褰掔害锛屼繚璇佷笌绾跨▼鏁版棤鍏炽€傞粯璁わ紙鏃犵幆澧冨彉閲忥級璧颁覆琛屻€?
    // OpenMP parallel atom-pair loop (molecular, non-derivative, non-periodic,
    // mode != 2 and large enough). Each thread accumulates into a private Fock
#endif
#ifdef _OPENMP
    // Deterministic parallel atom-pair loop (MOPAC_DSPAR=1, paper path C2):
    // per-pair w-cursor (kk) offsets are computed in the serial traversal order
    // from closed-form counts (fd/hh/hl/ll/pr); pairs are dispatched to a FIXED
    // number of buckets (NB=8, independent of the OpenMP thread count); each
    // bucket accumulates a private Fock in the serial sub-order; buckets are
    // merged in fixed order 0..NB-1.  Result is therefore independent of thread
    // count / scheduling 鈥?deterministic parallel SCF.  The default serial path
    // (DSPAR unset) stays bit-identical to the official exe.
    // Phase-3: DSPAR for the SCF path (mode==2) is experimental.  The one-centre
    // block cursor (kkend) reproduces the serial result exactly for NB=1, but
    // NB>1 currently hits an access violation because some scratch buffers used
    // by work_pair are not thread-safe; it is therefore gated behind
    // MOPAC_DSPAR_SCF and kept off by default until that audit is done.
    const bool dspar_scf = (mode == 2) &&
                           std::getenv("MOPAC_DSPAR_SCF") != nullptr;
    if (!deriv && (mode == 0 || dspar_scf) && std::getenv("MOPAC_DSPAR")) {
        int NB = 8;
        if (std::getenv("MOPAC_DSPAR_NB"))
            NB = std::max(1, std::min(64, std::atoi(std::getenv("MOPAC_DSPAR_NB"))));
        auto pair_kind = [&](int ii, int jj, long long& inc) -> int {
            int ia = nfirst[ii], ib = nlast[ii], ja = nfirst[jj], jb = nlast[jj];
            long long a = (long long)(ib - ia + 1) * (ib - ia + 2) / 2;
            long long b = (long long)(jb - ja + 1) * (jb - ja + 2) / 2;
            if (lid) {
                if (ib - ia >= 6 || jb - ja >= 6) { inc = a * b; return 0; } // fd
                if (ib - ia >= 3 && jb - ja >= 3) { inc = 100; return 1; }  // hh
                if (ib - ia >= 3 && ja == jb)     { inc = 10;  return 2; }  // hl
                if (jb - ja >= 3 && ia == ib)     { inc = 10;  return 2; }  // hl
                inc = 1; return 3;                                          // ll
            }
            inc = a * b; return 4;                                          // pr
        };
        // 1) scan: per-pair kk offset + kind in serial order
        std::vector<long long> kkoff, incv;
        std::vector<int> kkind, pii, pjj;
        std::vector<long long> kkend(numat + 1, 0);   // kk cursor at the end of atom ii
        long long kkcur = 0;
        for (int ii = 1; ii <= numat; ++ii) {
            int iminus = deriv ? ii - 1 : ii - ione;
            for (int jj = 1; jj <= iminus; ++jj) {
                long long inc = 0;
                int kd = pair_kind(ii, jj, inc);
                kkoff.push_back(kkcur); incv.push_back(inc);
                kkind.push_back(kd); pii.push_back(ii); pjj.push_back(jj);
                kkcur += inc;
            }
            kkend[ii] = kkcur;
            if (mode == 2) {
                // In the serial cursor each atom's one-centre block follows that
                // atom's pair integrals, so advance the cursor by ilim^2.
                int ia2 = nfirst[ii], ib2 = nlast[ii];
                int ilim2 = ((ib2 - ia2 + 1) * (ib2 - ia2 + 2)) / 2;
                kkcur += (long long)ilim2 * ilim2;
            }
        }
        const size_t np = kkoff.size();
        // 2) fixed-NB buckets, round-robin dispatch by pair index (load
        //    balanced).  Bucket-internal order remains the serial sub-order,
        //    so each bucket's partial Fock is unchanged by the dispatch.
        std::vector<int> bsz(NB, 0);
        for (size_t p = 0; p < np; ++p) bsz[p % NB]++;
        std::vector<int> bstart(NB + 1, 0);
        for (int b = 0; b < NB; ++b) bstart[b + 1] = bstart[b] + bsz[b];
        std::vector<std::vector<int>> bidx(NB);
        for (size_t p = 0; p < np; ++p) bidx[p % NB].push_back((int)p);
        // per-bucket private Fock; bucket 0 carries the input f (so NB=1
        // reproduces the serial accumulation bit-identically)
        size_t fsz = f.size();
        std::vector<std::vector<double>> fbk(NB, std::vector<double>(fsz, 0.0));
        for (size_t i = 0; i < fsz; ++i) fbk[0][i] = f[i];
        // 3) process buckets in parallel.  Bucket contents depend only on the
        //    pair set inside the bucket (serial sub-order) 鈥?never on how the
        //    OpenMP runtime distributes buckets across threads 鈥?and the merge
        //    order 0..NB-1 is fixed, so the final Fock is bit-identical for
        //    ANY thread count / scheduling (deterministic parallel SCF).
#pragma omp parallel
        {
            init_thread_scratch();
#pragma omp for schedule(static)
            for (int b = 0; b < NB; ++b) {
                auto& fb = fbk[b];
                for (int idx : bidx[b]) {
                    int kkt = (int)kkoff[idx];
                    work_pair(pii[idx], pjj[idx], kkt, fb);
                }
            }
        }
        // 4) fixed-order merge 0..NB-1
        for (size_t i = 0; i < fsz; ++i) {
            double s = 0.0;
            for (int b = 0; b < NB; ++b) s += fbk[b][i];
            f[i] = s;
        }
        // 5) mode==2 (SCF path): apply the one-centre d-orbital blocks that the
        // serial loop applies per atom.  The scan above already advanced the
        // cursor by each atom's ilim^2 block, so kkend[ii] is the base offset of
        // atom ii's block (same value the serial loop passes as kr).  Applying
        // them after the pair merge changes only the floating-point accumulation
        // order (deterministic, not bit-identical to serial); DSPAR is opt-in
        // and used for MD only.
        if (mode == 2) {
            static thread_local std::vector<double> wsub2;
            for (int ii = 1; ii <= numat; ++ii) {
                int ia = nfirst[ii];
                int ib = nlast[ii];
                int ilim = ((ib - ia + 1) * (ib - ia + 2)) / 2;
                if (wsub2.size() < static_cast<size_t>(ilim) * ilim + 1)
                    wsub2.assign(static_cast<size_t>(ilim) * ilim + 1, 0.0);
                long long base = kkend[ii];
                for (int b = 1; b <= ilim; ++b)
                    for (int a = 1; a <= ilim; ++a)
                        wsub2[a + (b - 1) * ilim] = w[base + (a - 1) + (b - 1) * ilim + 1];
                    int kr3 = (int)base;
                fock1dorbs(f, ptot, p, molkst_C::mpack, wsub2, kr3, ia, ib, ilim);

            }
        }
        if (cosmo_C::useps) addfck(const_cast<double*>(ptot.data()), f.data());
        return;
    }
#endif
        static int once_f7in = 0;
        if (mode == 2 && !deriv && std::getenv("WDEP") && once_f7in++ == 0) {
            for (int qw = 1; qw <= mpack; ++qw) {
                unsigned long long qh; double qd = common_arrays_C::h[qw];
                std::memcpy(&qh, &qd, 8);
                std::fprintf(stderr, "F7IN %d %016llx\n", qw, qh);
            }
        }
    for (int ii = 1; ii <= numat; ++ii) {
        int ia = nfirst[ii];
        int ib = nlast[ii];
        int iminus = deriv ? ii - 1 : ii - ione;
        for (int jj = 1; jj <= iminus; ++jj) {
            work_pair(ii, jj, kk, f);
            if (ii == 2 && jj == 1 && kDbgCXXWH) {
                for (int qw = 0; qw < 10; ++qw) {
                    unsigned long long qh; double qd = w[qw];
                    std::memcpy(&qh, &qd, 8);
                    std::fprintf(stderr, "CXXWH %d %016llx\n", qw, qh);
                }
            }
        }
        if (mode == 2) {
            int ilim = ((ib - ia + 1) * (ib - ia + 2)) / 2;
            fock1dorbs(f, ptot, p, molkst_C::mpack, w, kk, ia, ib, ilim);
        }
        if (mode == 2 && !deriv && kDbgF7TRACE) {
            unsigned long long qh7, qh11;
            double qd7 = f[7], qd11 = f[11];
            std::memcpy(&qh7, &qd7, 8);
            std::memcpy(&qh11, &qd11, 8);
            std::fprintf(stderr, "F7TRACE %d %016llx %016llx\n", ii, qh7, qh11);
        }
    }
    if (cosmo_C::useps) addfck(const_cast<double*>(ptot.data()), f.data());
}




