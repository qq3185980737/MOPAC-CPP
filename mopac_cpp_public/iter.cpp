// iter.cpp 鈥?SCF main loop (translated from iter.F90).

// ============================================================================
// 【中文导读】iter() —— SCF 自洽场迭代主循环（对应 iter.F90，1173 行）
// ----------------------------------------------------------------------------
// 目标：由单电子矩阵 H 和双电子积分 W 出发，迭代求 Fock 矩阵 F、密度矩阵 P、
// 轨道能量 eigs，直到能量/密度变化小于阈值，返回电子能量 ee（单位 eV）。
//
// 迭代框架（代码按此顺序阅读即可）：
//   1. 初始化：首次进入按关键字设置调试开关、收敛阈值(scfcrt/selcon)、初始
//      密度（ATOMIC/OLDENS）、UHF/half-electron/CI 等模式；
//   2. L250 迭代起点：按 level-shift 方案平移 eigs，组装 F = H + shift*P；
//   3. L320：fock2() 加双电子部分，得到完整 F；
//   4. 对角化：diag_for_GPU()（官方默认的“伪对角化”路径，名字沿用 GPU 移植）
//      或 eigenvectors_LAPACK()（全对角化）；
//   5. 由本征向量构建新密度（density_for_GPU/densit），cnvg() 给出密度变化 pl；
//   6. L410/L490：比较能量差 diff 与 pl，判断是否收敛；
//   7. L600：SCF 收尾——最终精确对角化一次、按需 meci()（CI）并累加能量。
//
// 数组约定与 Fortran 完全一致：下标从 1 开始；F/P/H 用下三角打包一维数组，
// 元素 (i,j)（i>=j）偏移 = j*(j-1)/2+i；eigs/eigb 是按 MO 序号的一维数组；
// c 类矩阵按 Fortran 列主序平铺（cflat[(col-1)*norbs + row-1]）。
//
// 原版语句标号：L180=重新开始 SCF；L250=迭代开始；L320=建 Fock；L410=收敛/
// 能量比较；L470=撤销 level shift 后重算 F；L490=能量下界监控；L540=收敛标志
// 更新；L600=SCF 收尾（post-SCF / CI）。
//
// 移植期新增（默认关闭，不影响与 Fortran 的逐位一致）：
//   - DIIS（环境变量 MOPAC_FAST）：Pulay 外推加速，仅 RHF 非 CI 使用；
//   - 全对角化（关键字 FULLDIAG / 环境变量 MOPAC_FULL_DIAG）；
//   - HYBRID 关键字：收敛后做一次精确对角化以精修能量。
// ============================================================================

#include "iter.h"
#include "iter_C.h"
#include "md_C.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <string>


#include <vector>
#include <iostream>
#include <cstdio>

// external I-routines (declared in respective units)
extern double reada(const std::string&, int);
extern "C" { void dcopy_(int*,const double*,int*,double*,int*); }
extern void vecprt(const std::vector<double>&, int);
extern void fock2(std::vector<double>&,const std::vector<double>&,std::vector<double>&,
                  const std::vector<double>&,const std::vector<double>&,const std::vector<double>&,
                  int,const std::vector<int>&,const std::vector<int>&,int);
extern double helect(int,const std::vector<double>&,const std::vector<double>&,const std::vector<double>&);
extern void eigenvectors_LAPACK(std::vector<double>&,std::vector<double>&,std::vector<double>&,int);
extern double meci();
extern double second(int);
extern void timer(const char*);
extern void writmo();
extern void mopend(const char*);
extern double capcor(const std::vector<int>&,const std::vector<int>&,const std::vector<int>&,const std::vector<double>&,const std::vector<double>&);
extern void matout(std::vector<double>&,const std::vector<double>&,int,int&,int);
extern void swap(std::vector<double>&,int,int,int,int&);
extern void density_for_GPU(std::vector<double>&,double,int,int,double,int,int,int,std::vector<double>&,int);
extern void cnvg(std::vector<double>&,std::vector<double>&,std::vector<double>&,int,double&);
extern void densit(std::vector<double>&,int,int,int,double,int,double,std::vector<double>&,int);
extern void pulay(std::vector<double>&,std::vector<double>&,int,std::vector<double>&,std::vector<double>&,std::vector<double>&,
                  int&,int&,int,bool&,double&);
extern void diag_for_GPU(std::vector<double>&,std::vector<double>&,int,std::vector<double>&,int,int);
extern void interp(int,int,int&,double,double*,double*,double*,double*,double*,double*,double*,double*,double&);
extern void memory_error(const char*);
extern void to_screen(const std::string&);
extern void chrge(const std::vector<double>&,std::vector<double>&);
extern void phase_lock(std::vector<double>&,int);
extern void delete_iter_arrays();
extern void den_in_out(int);

static void md_stop_set() { md_C::md_stop = true; }

// 【修复8】CXXF（niter==1 时 dump 整条 F 向量）原来是无条件执行：每个 SCF
// cycle 写约 1210 行到 stderr，EF 全程 45 万行、45 万次无缓冲 write，
// 实测占总耗时相当可观。改为环境变量 CXXF 控制，默认关闭。
static const bool kDbgCXXF = std::getenv("CXXF") != nullptr;

// globals from common_arrays_C / molkst_C (via using)
namespace common_arrays_C {
extern std::vector<double> f,fb,h,p,pa,pb,eigs,eigb,w,wk,pdiag;
extern std::vector<int> nat;
extern std::vector<int> nfirst,nlast;
extern std::vector<std::vector<double> > c;
}
// c/cb: F90 common_arrays_C holds (norbs,norbs) 2-D arrays; iter.F90 uses them as flat
// lower-half storage only via helper calls.  Use file-static flat vectors here to keep
// the SCF chain linkable; 2-D unification happens in the M03 main-chain batch.
static std::vector<double> cflat, cbflat;
namespace molkst_C {
extern int numcal,norbs,numat,nclose,nalpha,nbeta,nopen,mpack;
extern std::string keywrd;
extern bool uhf,moperr;
extern double fract,gnorm,emin,enuclr,atheat,enrgy;
extern int last,nscf,id,iscf,iflepo;
extern bool limscf;
extern int nalpha_open, nbeta_open;
}
using namespace common_arrays_C;
using namespace molkst_C;
using namespace iter_C;

static void dcopy(int n, const double* a, int, std::vector<double>& b, int bi){
    for(int i=0;i<n;++i) b[i+bi-1]=a[i];
}

// ---- DIIS (Pulay) extrapolation, enabled only via MOPAC_FAST ----
// Residual e = F*P - P*F (packed upper triangle); B_ij = <e_i,e_j>;
// solve [B 1; 1^T 0][c; lam] = [0; 1] by Gaussian elimination; F* = sum c_i F_i.
// Default (no MOPAC_FAST) path is untouched: pure official level-shift SCF.
static bool diis_solve(double* c, const std::vector<std::vector<double>>& E, int m,
                       int mpack) {
    double B[7][7];
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < m; ++j) {
            double s = 0.0;
            for (int k = 1; k <= mpack; ++k) s += E[i][k] * E[j][k];
            B[i][j] = s;
        }
    double A[8][8] = {};
    double rhs[8] = {};
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < m; ++j) A[i][j] = B[i][j];
        A[i][m] = 1.0;
        A[m][i] = 1.0;
    }
    rhs[m] = 1.0;
    int n = m + 1;
    for (int col = 0; col < n; ++col) {
        int piv = col;
        for (int r = col + 1; r < n; ++r)
            if (std::fabs(A[r][col]) > std::fabs(A[piv][col])) piv = r;
        if (std::fabs(A[piv][col]) < 1e-12) return false;
        if (piv != col) {
            for (int j2 = col; j2 < n; ++j2) std::swap(A[col][j2], A[piv][j2]);
            std::swap(rhs[col], rhs[piv]);
        }
        for (int r = col + 1; r < n; ++r) {
            double t = A[r][col] / A[col][col];
            for (int j2 = col; j2 < n; ++j2) A[r][j2] -= t * A[col][j2];
            rhs[r] -= t * rhs[col];
        }
    }
    for (int r = n - 1; r >= 0; --r) {
        double s = rhs[r];
        for (int j2 = r + 1; j2 < n; ++j2) s -= A[r][j2] * c[j2];
        c[r] = s / A[r][r];
    }
    return true;
}

// Coupled DIIS for UHF: one set of coefficients for both spin channels,
// B_ij = <e_alpha_i,e_alpha_j> + <e_beta_i,e_beta_j> (standard Pulay UHF DIIS).
static bool diis_solve_coupled(double* c,
                               const std::vector<std::vector<double>>& Ea,
                               const std::vector<std::vector<double>>& Eb,
                               int m, int mpack) {
    double B[7][7];
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < m; ++j) {
            double s = 0.0;
            for (int k = 1; k <= mpack; ++k) s += Ea[i][k] * Ea[j][k];
            for (int k = 1; k <= mpack; ++k) s += Eb[i][k] * Eb[j][k];
            B[i][j] = s;
        }
    double A[8][8] = {};
    double rhs[8] = {};
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < m; ++j) A[i][j] = B[i][j];
        A[i][m] = 1.0;
        A[m][i] = 1.0;
    }
    rhs[m] = 1.0;
    int n = m + 1;
    for (int col = 0; col < n; ++col) {
        int piv = col;
        for (int r = col + 1; r < n; ++r)
            if (std::fabs(A[r][col]) > std::fabs(A[piv][col])) piv = r;
        if (std::fabs(A[piv][col]) < 1e-12) return false;
        if (piv != col) {
            for (int j2 = col; j2 < n; ++j2) std::swap(A[col][j2], A[piv][j2]);
            std::swap(rhs[col], rhs[piv]);
        }
        for (int r = col + 1; r < n; ++r) {
            double t = A[r][col] / A[col][col];
            for (int j2 = col; j2 < n; ++j2) A[r][j2] -= t * A[col][j2];
            rhs[r] -= t * rhs[col];
        }
    }
    for (int r = n - 1; r >= 0; --r) {
        double s = rhs[r];
        for (int j2 = r + 1; j2 < n; ++j2) s -= A[r][j2] * c[j2];
        c[r] = s / A[r][r];
    }
    return true;
}

static void diis_residual(std::vector<double>& e, const std::vector<double>& f,
                          const std::vector<double>& p, int mpack, int norbs) {
#pragma omp parallel for schedule(static)
    for (int i = 1; i <= norbs; ++i) {
        for (int j = i; j <= norbs; ++j) {
            int ij = j * (j - 1) / 2 + i;
            double s = 0.0;
            for (int k = 1; k <= norbs; ++k) {
                int ik = (i <= k) ? k * (k - 1) / 2 + i : i * (i - 1) / 2 + k;
                int kj = (k <= j) ? j * (j - 1) / 2 + k : k * (k - 1) / 2 + j;
                s += f[ik] * p[kj] - p[ik] * f[kj];
            }
            e[ij] = s;
        }
    }
}

static void diis_extrapolate(std::vector<double>& f,
                             const std::vector<std::vector<double>>& Fh,
                             const double* c, int m, int mpack) {
    for (int k = 1; k <= mpack; ++k) {
        double s = 0.0;
        for (int i = 0; i < m; ++i) s += c[i] * Fh[i][k];
        f[k] = s;
    }
}

// Phase-1: SCF-restart flag.  iter() sets this when it has to restart the SCF
// after hitting itrmax (the md_test fallback path).  The MD driver rejects such
// a step and retries with a smaller dt instead of accepting an inconsistent
// energy/force pair (measured: 20-130 kcal/mol jumps at those steps).
bool md_scf_restart = false;

// iter(): 求解一次 SCF。fulscf=false 时只构建一次 Fock（用于单点/调试）；
// rand 控制首轮密度是否加随机扰动以打破对称性（默认 1.0 表示不加）。

void iter(double& ee, bool fulscf, bool rand){
    auto _t0 = std::chrono::steady_clock::now();
    md_scf_restart = false;
    long long _tf2 = 0, _tdiag = 0, _tdens = 0, _tpseudo = 0, _tfull = 0;
    int _n_pseudo = 0, _n_full = 0;
    bool diis_on = getenv("MOPAC_FAST") != nullptr;
    // Optional UHF defect fixes (default OFF to preserve the bitwise path).
    //   D1: beta density residual (plb) also enters the SCF exit test
    //   D2: beta level-shift gap uses the beta spectrum (eigb), not alpha
    //   D3: the beta diagonalization honours FULLDIAG / MOPAC_FULL_DIAG
    //   D4: UHF gets the open-shell SCFCRT tightening (x0.01)
    const bool uhf_fix = std::getenv("MOPAC_UHF_FIX") != nullptr;
    std::vector<std::vector<double>> diis_F, diis_E;  // DIIS window (Fock, residual)
    double diis_prev_norm = 1e30;
    int diis_bad = 0;
    // Phase-1: separate DIIS window for the beta (UHF) Fock matrix.
    std::vector<std::vector<double>> diis_Fb, diis_Eb;
    double diis_prev_norm_b = 1e30;
    int diis_bad_b = 0;

    // ---- Phase-1: MD warm start -------------------------------------------
    // In MOLDYN each geometry is a separate "calculation", so the density was
    // re-initialised from pdiag at every step (no density inheritance for UHF
    // either: the nscf>0 branch below is RHF-only).  Warm-starting from the
    // previous step's converged density removes ~2-4x of the SCF iterations in
    // hot MD runs and keeps the electronic state continuous across steps.
    // Enabled only when the keyword MOLDYN is present (1SCF/OPT paths are
    // byte-identical); MOPAC_NOWARM=1 disables it for debugging.
    static thread_local std::vector<double> warm_pa, warm_pb;
    static thread_local bool warm_ready = false;
    static thread_local bool md_warm = false;
    md_warm = keywrd.find("MOLDYN") != std::string::npos &&
              getenv("MOPAC_NOWARM") == nullptr;
    static thread_local double selcon;
    static thread_local int l=0, icalcn=0, itrmax=2000, na2el=0, na1el=0, nb1el=0, ifill=0,
         irrr=5, jalp=0, ialp=0, jbet=0, ibet=0, ihomo=1, ihomob=1, i=0, j=0,
         iemin=0, iemax=0, iredy=1, niter=0, modea=0, modeb=0;
    static thread_local std::vector<double> q, escf0, theta_;
    static thread_local double plb=0, scfcrt=1e-4, pl=1.0, bshift=-80.0, pltest=0.05, trans=0.2,
           w1=0.5,w2=0.5, random=1.0, shift=0.0, shiftb=0.0, shfmax=20.0,
           ten=10.0, tenold=10.0, plchek=0.005, scorr=0.0, shfto=0.0, shftbo=0.0,
           titer0=0.0, eold=100.0, diff=0.0, enrgy_=23.060529, titer=0.0, escf=0.0,
           sellim=0.0, sum=0.0, eold_alpha_=0.0, eold_beta_=0.0;
    static thread_local bool debug=false,prtfok=false,prteig=false,prtden=false,prt1el=false,minprt=false,
         newdg=false,prtpl=false,prtvec=false,camkin=false,ci=false,okpuly=false,
         oknewd=false,times=false,force=false,allcon=false,halfe=false,gs=false,
         capps=false,incitr=false,timitr=false,frst=true,bfrst=true,ready=false,
         glow=false,makea=true,makeb=true,getout=false,l_param=true;
    static thread_local std::string abprt[4]={"","","ALPHA"," BETA"};
    static thread_local int iopc_calcp=3;
    md_test=true; is_PARAM=false; ifill=0;
    // Phase-3 XL-BOMD-lite: relaxed SCF energy tolerance for (most) MD steps;
    // set per call from MOPAC_SCF_ETOL, reset every MOPAC_SCF_REFRESH steps.
    double md_esellim = 0.0;
    ihomo=std::max(1,nclose+nalpha); ihomob=std::max(1,nclose+nbeta);
    
    if ((int)cflat.size() <= norbs * norbs) { cflat.assign(norbs * norbs + 1, 0.0); cbflat.assign(norbs * norbs + 1, 0.0); }
    if(icalcn!=numcal){
        if (q.size() < (size_t)numat+1) { q.assign(numat+1,0.0); escf0.assign(11,0.0); theta_.assign(norbs+1,0.0); }
        eold=100.0; ready=false; diff=0.0;
        delete_iter_arrays(); l_param=true; enrgy_=23.060529; glow=false; irrr=5; shift=0.0; icalcn=numcal; shfmax=20.0;  // F90 iter.F90:94 enrgy=fpc_9 (kcal/mol)
        debug = keywrd.find(" DEBUG")!=std::string::npos;
        minprt = (keywrd.find(" SADDLE")+0)==0;
        if(minprt) minprt = (false || debug);
        prteig = keywrd.find(" EIGS")!=std::string::npos;
        prtpl = keywrd.find(" PL ")!=std::string::npos || keywrd.find(" PLS")!=std::string::npos;
        prt1el = keywrd.find(" 1ELE")!=std::string::npos && debug;
        prtden = keywrd.find(" DENS")!=std::string::npos && debug;
        prtfok = keywrd.find(" FOCK")!=std::string::npos && debug;
        prtvec = (keywrd.find(" VEC")!=std::string::npos || keywrd.find(" ALLVEC")!=std::string::npos) && debug;
        debug = keywrd.find(" ITER")!=std::string::npos;
        newdg=false; camkin=false; plchek=0.005; pl=1.0; plb=0; bshift=-80.0; shift=1.0;  // F90 iter.F90:97 shift=0 then :121 shift=1 -> final 1.0
        // NOTE: the level shift is zeroed later, after diis_on has been resolved
        // for UHF/halfe/CI (a MOPAC_FAST+UHF run used to lose BOTH DIIS and the
        // level shift, which made it ~10x slower and divergent).
        shfto=0; shftbo=0; itrmax=(md_test ? 300 : 2000); na2el=nclose; na1el=nalpha+nopen; nb1el=nbeta+nopen;
        if(keywrd.find(" FILL")!=std::string::npos) ifill=-(int)reada(keywrd,(int)keywrd.find(" FILL"));
        if(keywrd.find(" SHIFT")!=std::string::npos) bshift=-reada(keywrd,(int)keywrd.find(" SHIFT"));
        if(std::abs(bshift)>1e-20) ten=bshift;
        if(keywrd.find(" ITRY")!=std::string::npos) itrmax=(int)reada(keywrd,(int)keywrd.find(" ITRY"));
        ci = keywrd.find(" MICROS")!=std::string::npos || keywrd.find(" C.I.")!=std::string::npos;
        okpuly = keywrd.find(" PULAY")!=std::string::npos;
        oknewd = std::abs(bshift)<0.001;
        if(camkin && std::abs(bshift)>1e-5) bshift=4.44;
        times = keywrd.find(" TIMES")!=std::string::npos; timitr=times;
        force = keywrd.find(" FORCE")!=std::string::npos;
        gs = (keywrd.find(" TS")==std::string::npos && keywrd.find(" NLLSQ")==std::string::npos && keywrd.find(" SIGMA")==std::string::npos) && !force;
        allcon = okpuly || camkin;
        j=0;
        for(int ii=1;ii<=numat;++ii) if(nat[ii]==102) ++j;
        capps=j>0; iscf=1; trans=0.2;
        if(keywrd.find(" OLDENS")!=std::string::npos){
            den_in_out(0); if(moperr) return;
            if(uhf){ for(int ii=1;ii<=mpack;++ii) pold[ii]=pa[ii]; for(int ii=1;ii<=mpack;++ii) pbold[ii]=pb[ii]; }
            else { for(int ii=1;ii<=mpack;++ii) pold[ii]=pa[ii]*2.0; }
        } else {
            if (md_warm && warm_ready &&
                (int)warm_pa.size() > mpack && (int)warm_pb.size() > mpack) {
                // Phase-1 warm start: inherit the previous MD step's density.
                for (int ii = 1; ii <= mpack; ++ii) {
                    pa[ii] = warm_pa[ii];
                    pb[ii] = warm_pb[ii];
                    p[ii] = pa[ii] + pb[ii];
                }
            } else if(!is_PARAM){
                for(int ii=1;ii<=mpack;++ii){ p[ii]=0; pa[ii]=0; pb[ii]=0; }
                w1=na1el/(na1el+1e-6+nb1el); w2=1.0-w1;
                if(w1<1e-6) w1=0.5; if(w2<1e-6) w2=0.5;
                random=1.0;
                glow = glow || (gnorm<2.0 && gnorm>1e-9);
                if(!glow && uhf && na1el==nb1el) random=1.1;
                for(int ii=1;ii<=norbs;++ii){
                    int jj=(ii*(ii+1))/2; p[jj]=pdiag[ii]; // F90 iter.F90:181 p(j)=pdiag(i)
                    pa[jj]=p[jj]*w1*random; random=1.0/random; pb[jj]=p[jj]*w2*random;
                }
                if(uhf){ for(int ii=1;ii<=norbs;++ii){ random=1.0/random; int jj=(ii*(ii+1))/2; pb[jj]=p[jj]*w2*random; } }
            }
            for(int ii=1;ii<=mpack;++ii) pold[ii]=pa[ii];
            if(uhf){ for(int ii=1;ii<=mpack;++ii) pbold[ii]=pb[ii]; }
            for(int ii=1;ii<=norbs;++ii) pold2[ii]=pold[(ii*(ii+1))/2];
        }
        halfe = (nopen!=nclose && std::abs(fract-2.0)>1e-20 && std::abs(fract)>1e-20);
        if (diis_on && (halfe || ci)) diis_on = false;  // coupled alpha/beta DIIS supports UHF
        if (diis_on) shift = 0.0;  // DIIS needs the pure Fock (no level shift) for extrapolation
        if(halfe){ iopc_calcp=3; if(lgpu) iopc_calcp=2; }
        else { iopc_calcp=5; if(lgpu) iopc_calcp=4; }
        if(gs) gs = !halfe && !ci;
        scfcrt=1e-4;
        if((keywrd.find(" NLLSQ")!=std::string::npos || keywrd.find(" SIGMA")!=std::string::npos || keywrd.find(" TS")!=std::string::npos) || force || keywrd.find(" THERMO_PREC")!=std::string::npos) scfcrt*=0.001;
        else if(keywrd.find(" PRECISE")!=std::string::npos || nopen!=nclose || (uhf_fix && uhf)) scfcrt*=0.01;
        if(keywrd.find(" POLAR")!=std::string::npos) scfcrt=std::min(1e-6,scfcrt);
        scfcrt=std::max(scfcrt,1e-12);
        int ii=keywrd.find(" SCFCRT"), jj=keywrd.find(" RELSCF");
        if(ii!=-1) scfcrt=reada(keywrd,ii);
        else if(jj!=-1) scfcrt=reada(keywrd,jj)*scfcrt;
        if(id==3) scfcrt=scfcrt*numat/20;
    } else if(nscf>0 && !uhf){
        for(int ii=1;ii<=mpack;++ii) pb[ii]=pa.data()[ii];;
        for(int ii=1;ii<=mpack;++ii) p[ii]=2.0*pa[ii];
    }
    makea=true; makeb=true; iemin=0; iemax=0;
    if(irrr!=5){
        if(uhf){
            for(int ii=1;ii<=mpack;++ii) pold[ii]=pa.data()[ii];; for(int ii=1;ii<=mpack;++ii) pbold[ii]=pb.data()[ii];;
            for(int ii=1;ii<=norbs;++ii){ pold2[ii]=pa[(ii*(ii+1))/2]; pbold2[ii]=pb[(ii*(ii+1))/2]; }
        } else {
            for(int ii=1;ii<=mpack;++ii) pold[ii]=p.data()[ii];;
            for(int ii=1;ii<=norbs;++ii) pold2[ii]=p[(ii*(ii+1))/2];
        }
    }
    camkin = keywrd.find(" KING")!=std::string::npos || keywrd.find(" CAMP")!=std::string::npos;
    if(!fulscf) shift=0;
    if(newdg) newdg=std::abs(bshift)<0.001;
    if(last==1) newdg=false;
    selcon=scfcrt;
    if(gs) selcon=std::min(std::min(scfcrt*100.0,0.1),std::max(scfcrt*std::pow(gnorm,3)*std::pow(10.0,-id*3),scfcrt));
    pltest=0.05*std::sqrt(std::abs(selcon));
    if(nalpha!=nbeta && uhf) pltest=0.001;

    // Phase-3 XL-BOMD-lite: on MD steps (except the periodic full-tolerance
    // refresh) relax the SCF convergence criteria so that warm-started SCF stops
    // after a few iterations.  The MD driver's energy-jump rejection +
    // compensation absorbs the resulting small force/energy errors, so this is a
    // controlled stand-in for a full extended-Lagrangian propagation while the
    // real XL-BOMD is being prototyped.
    //   MOPAC_SCF_RELAX=<factor>   multiplies pltest (e.g. 20 -> 2e-2 for UHF)
    //   MOPAC_SCF_ETOL=<Hartree>   floors the energy-difference tolerance sellim
    //   MOPAC_SCF_REFRESH=<k>      every k-th MD step is solved at full tolerance
    if (md_warm) {
        const char* env_relax = std::getenv("MOPAC_SCF_RELAX");
        if (env_relax != nullptr) {
            const double factor = std::atof(env_relax);
            const char* env_ref = std::getenv("MOPAC_SCF_REFRESH");
            const int refresh = env_ref ? std::atoi(env_ref) : 10;
            const bool refresh_step = (refresh > 0) && ((nscf % refresh) == 0);
            if (factor > 0.0 && !refresh_step) {
                pltest *= factor;
                if (const char* env_etol = std::getenv("MOPAC_SCF_ETOL"))
                    md_esellim = std::atof(env_etol);
            }
        }
    }
    if(prt1el) vecprt(h,norbs);
    iredy=1;

    // L180: 外层 SCF 起点。SCF 失败/参数变化后从这里重新开始迭代。

L180:
    niter=0; frst=true;
    if (diis_on) { diis_F.clear(); diis_E.clear(); diis_prev_norm = 1e30; diis_bad = 0;
                   diis_Fb.clear(); diis_Eb.clear(); diis_prev_norm_b = 1e30; diis_bad_b = 0; }
    modea = camkin?1:0; modeb = camkin?1:0;
    bfrst=true;

    // L250: 每轮迭代起点——累加迭代计数、更新时间戳、按当前 eigs/pl 调整
    // level shift（shift/shiftb，UHF 时 alpha/beta 各一套）。

L250:
    incitr = (modea!=3 && modeb!=3);
    if(incitr) ++niter;
    if(timitr){ titer=second(1); titer0=titer; }
    if(std::abs(shift)>1e-10 && bshift!=0.0){
        l=0;
        if(niter>1){
            if(newdg && !(halfe||camkin)){
                if(diff>0){ shift=1.0; if(diff>1) newdg=false; } else shift=-0.1;
            } else shift=ten+eigs[ihomo+1]-eigs[ihomo]+shift;
            if(diff>0){
                if(shift>4.0) shfmax=4.5;
                if(shift>shfmax) shfmax=std::max(shfmax-0.5,0.0);
            }
            shift=std::max(-20.0,std::min(shfmax,shift));
            if(std::abs(shift-shfmax)<1e-5) shfmax+=0.01;
            if(okpuly || std::abs(bshift-4.44)<1e-5){ shift=-8.0; if(newdg) shift=0; }
            if(uhf){
                if(newdg && !(halfe||camkin)) shiftb=ten-tenold;
                else if(uhf_fix) shiftb=ten+eigb[ihomob+1]-eigb[ihomob]+shiftb;
                else shiftb=ten+eigs[ihomob+1]-eigs[ihomob]+shiftb;
                if(diff>0) shiftb=std::min(4.0,shiftb);
                shiftb=std::max(-20.0,std::min(shfmax,shiftb));
                if(okpuly || std::abs(bshift-4.44)<1e-5){ shiftb=-8.0; if(newdg) shiftb=0; }
                for(int ii=ihomob+1;ii<=norbs;++ii) eigb[ii]+=shiftb;
            }
        }
        tenold=ten;
        if(pl>plchek){ shftbo=shiftb; shfto=shift; } else { shiftb=shftbo; shift=shfto; }
        if(id!=0) shift=0;
        for(int ii=ihomo+1;ii<=norbs;++ii) eigs[ii]+=shift;
        if(id!=0) shift=-80;
        for(int ii=1;ii<=mpack;++ii) f[ii]=h[ii]+shift*pa[ii]+1e-16*ii;
        for(int ii=1;ii<=norbs;++ii) f[(ii*(ii+1))/2]-=shift;
    } else if(last==0 && niter<2 && fulscf){
        random=0.001; glow = glow || (gnorm<2.0 && gnorm>1e-9);
        if(glow) random=0;
        for(int ii=1;ii<=mpack;++ii){ random=-random; f[ii]=h[ii]+random; }
    } else { for(int ii=1;ii<=mpack;++ii) f[ii]=h.data()[ii];; }

    // L320: 用当前密度 P 构建 Fock 矩阵（fock2 加双电子项）。

L320:
    {
        auto _b0 = std::chrono::steady_clock::now();
        if(id!=0) fock2(f,p,pa,w,w,wk,numat,nfirst,nlast,2);
        else      fock2(f,p,pa,w,w,w,numat,nfirst,nlast,2);
        _tf2 += std::chrono::duration_cast<std::chrono::microseconds>(
                    std::chrono::steady_clock::now() - _b0).count();
    }
    if (niter == 1 && kDbgCXXF) {
    }
    if (diis_on && !getout) {

        // 中文：DIIS 用“上一轮”密度 P_{n-1} 构造残差 F_n*P_{n-1}-P_{n-1}*F_n；
        // 整个过程只在 MOPAC_FAST 时启用，默认走官方 level-shift 路径。

        // DIIS residual uses the OLD density (the one F_n was built from):
        //   e_n = F_n*P_{n-1} - P_{n-1}*F_n   (P_n would make e ~ 0 by construction)
        std::vector<double> e(mpack + 1, 0.0);
        const std::vector<double>& pd = uhf ? pa : p;
        diis_residual(e, f, pd, mpack, norbs);
        double norm = 0.0;
        for (int k = 1; k <= mpack; ++k) norm += e[k] * e[k];
        norm = std::sqrt(norm);
        if (norm > diis_prev_norm * 1.2) ++diis_bad; else diis_bad = 0;
        if (diis_bad >= 3) { diis_F.clear(); diis_E.clear(); diis_bad = 0; }
        diis_prev_norm = norm;
        if (diis_F.size() >= 6) { diis_F.erase(diis_F.begin()); diis_E.erase(diis_E.begin()); }
        diis_F.push_back(f);
        diis_E.push_back(e);
        // NOTE: Fortran has no DIIS-residual SCF exit; the only convergence
        // test is L410 (pl < pltest && |diff| < sellim && ready).  The former
        // "norm < 1e-3" exit stopped at a different density in FORCE/THERMO
        // displaced geometries (~3% force-matrix error).
        // extrapolate F* = sum c_i F_i, damped: f = 0.7*F* + 0.3*F_n (stable).
        // Delayed start (niter>=5) and |c_i|<=2 guard against wild early extrapolation.
        // Fortran only extrapolates when the Pulay/Camp-King converger is on
        // (PULAY/forced ALLCON); by default no DIIS extrapolation is applied.
        if (!uhf && (okpuly || allcon || camkin || diis_on) && diis_F.size() >= 2 && niter >= 5) {
            // RHF extrapolation here; for UHF it is done jointly after the beta
            // Fock is built (see the coupled-DIIS block below).
            double c[8];
            int m = (int)diis_F.size();
            bool ok = diis_solve(c, diis_E, m, mpack);
            if (ok) for (int i = 0; i < m; ++i) if (std::fabs(c[i]) > 2.0) ok = false;
            if (!ok && m > 2) {
                diis_F.erase(diis_F.begin());
                diis_E.erase(diis_E.begin());
                m = (int)diis_F.size();
                ok = (m >= 2) && diis_solve(c, diis_E, m, mpack);
                if (ok) for (int i = 0; i < m; ++i) if (std::fabs(c[i]) > 2.0) ok = false;
            }
            if (ok && m >= 2) {
                std::vector<double> fstar(mpack + 1);
                diis_extrapolate(fstar, diis_F, c, m, mpack);
                for (int k = 1; k <= mpack; ++k) f[k] = 0.7 * fstar[k] + 0.3 * f[k];
            }
        }
    }
    if(prtfok) vecprt(f,norbs);
    if(uhf){
        if(shiftb!=0.0){
            l=0;
            for(int ii=1;ii<=norbs;++ii){
                for(int k=1;k<=ii;++k) fb[l+k]=h[l+k]+shiftb*pb[l+k];
                l+=ii; fb[l]-=shiftb;
            }
        } else if(rand && last==0 && niter<2 && fulscf){
            random=0.001; if(glow) random=0;
            for(int ii=1;ii<=mpack;++ii){ random=-random; fb[ii]=h[ii]+random; }
        } else for(int ii=1;ii<=mpack;++ii) fb[ii]=h.data()[ii];;
        auto _b1 = std::chrono::steady_clock::now();
        if(id!=0) fock2(fb,p,pb,w,w,wk,numat,nfirst,nlast,2);
        else      fock2(fb,p,pb,w,w,w,numat,nfirst,nlast,2);
        _tf2 += std::chrono::duration_cast<std::chrono::microseconds>(
                    std::chrono::steady_clock::now() - _b1).count();
        // Phase-1: beta (UHF) DIIS, mirrors the alpha block.
        if (diis_on && uhf && !getout) {
            std::vector<double> eb(mpack + 1, 0.0);
            diis_residual(eb, fb, pb, mpack, norbs);
            double normb = 0.0;
            for (int k = 1; k <= mpack; ++k) normb += eb[k] * eb[k];
            normb = std::sqrt(normb);
            if (normb > diis_prev_norm_b * 1.2) ++diis_bad_b; else diis_bad_b = 0;
            if (diis_bad_b >= 3) { diis_Fb.clear(); diis_Eb.clear(); diis_bad_b = 0; }
            diis_prev_norm_b = normb;
            if (diis_Fb.size() >= 6) { diis_Fb.erase(diis_Fb.begin()); diis_Eb.erase(diis_Eb.begin()); }
            diis_Fb.push_back(fb);
            diis_Eb.push_back(eb);
            if (diis_Fb.size() >= 2 && niter >= 5 &&
                diis_F.size() == diis_Fb.size()) {
                double cc[8];
                int mb = (int)diis_Fb.size();
                bool okb = diis_solve_coupled(cc, diis_E, diis_Eb, mb, mpack);
                if (okb) for (int i = 0; i < mb; ++i) if (std::fabs(cc[i]) > 2.0) okb = false;
                if (!okb && mb > 2) {
                    diis_F.erase(diis_F.begin());  diis_E.erase(diis_E.begin());
                    diis_Fb.erase(diis_Fb.begin()); diis_Eb.erase(diis_Eb.begin());
                    mb = (int)diis_Fb.size();
                    okb = (mb >= 2) && diis_solve_coupled(cc, diis_E, diis_Eb, mb, mpack);
                    if (okb) for (int i = 0; i < mb; ++i) if (std::fabs(cc[i]) > 2.0) okb = false;
                }
                if (okb && mb >= 2) {
                    std::vector<double> fsa(mpack + 1), fsb(mpack + 1);
                    diis_extrapolate(fsa, diis_F, cc, mb, mpack);
                    diis_extrapolate(fsb, diis_Fb, cc, mb, mpack);
                    for (int k = 1; k <= mpack; ++k) {
                        f[k]  = 0.7 * fsa[k] + 0.3 * f[k];
                        fb[k] = 0.7 * fsb[k] + 0.3 * fb[k];
                    }
                }
            }
        }
        if(prtfok) vecprt(fb,norbs);
    }
    if(!fulscf) goto L600;
    if(irrr==0){ for(int ii=1;ii<=norbs;++ii) f[(ii*(ii+1))/2]*=0.5; }
    irrr=2;
    if(niter>=itrmax){
        if(diff<1e-3 && pl<1e-4 && !force){ incitr=true; getout=true; goto L410; }
        if(md_test){
            okpuly=true; camkin=!halfe; allcon=true; bshift=4.44;
            iredy=-4; eold=100.0; newdg=false; md_test=false;
            md_scf_restart = true;   // MD driver will reject/retry this step
            goto L180;
        }
        iscf=2;
        if (md_warm) {            // MD: let the driver reject/retry this step
            md_scf_restart = true;
            return;
        }
        md_stop_set();
        writmo(); mopend("UNABLE TO ACHIEVE SELF-CONSISTENCE"); return;
    }
    ee=helect(norbs,pa,h,f);
    if(uhf) ee+=helect(norbs,pb,h,fb); else ee*=2.0;
    if(capps) ee+=capcor(nat,nfirst,nlast,p,h);
    if(uhf){
        if(bshift!=0.0){
            if(nalpha_open>nalpha) scorr=shift*(nalpha_open-nalpha)*enrgy_*0.5*fract*(1.0-fract);
            else scorr=shift*(nbeta_open-nbeta)*enrgy_*0.5*fract*(1.0-fract);
        }
    } else if(bshift!=0.0) scorr=shift*(nopen-nclose)*enrgy_*0.25*fract*(2.0-fract);
    escf=(ee+enuclr)*enrgy_+atheat+scorr;
	std::fprintf(stderr, "CXXIT %d %.16f %.16f %.16f\n", niter, escf, pl, shift);
	// Divergence guard: a non-finite energy (atoms collapsed/flew apart) cannot
	// recover; abort immediately. A runaway magnitude is only trusted after the
	// early iterations (which legitimately oscillate) have settled.
	if (!std::isfinite(escf)) {
	  iscf = 2;
	  if (md_warm) { md_scf_restart = true; return; }   // MD: reject + retry smaller dt
	  md_stop_set();
	  writmo(); mopend("SCF DIVERGED (NON-FINITE ENERGY)"); return;
	}
	if (niter > 15 && std::abs(escf) > 1.0e6) {
	  iscf = 2;
	  if (md_warm) { md_scf_restart = true; return; }   // MD: reject + retry smaller dt
	  md_stop_set();
	  writmo(); mopend("SCF DIVERGED (RUNAWAY ENERGY)"); return;
	}
    getout=false;

    // L410: 收敛判断：escf 与 eold 的差 diff、level-shift 步长 ten 的更新，
    // 以及是否满足 pl < pltest 且 ready 的收敛条件。

L410:
    if(incitr){
        if(getout) goto L470;
        diff=escf-eold;
        if(diff>0) ten-=1.0; else ten=ten*0.975+0.05;
        sellim=std::max(selcon,1e-15*std::max(std::abs(ee),1.0));
    if (md_esellim > sellim) sellim = md_esellim;   // XL-BOMD-lite relaxed step
        bool conv_nw = (niter>4 && (pl==0.0 || (pl<pltest && std::abs(diff)<sellim)) && ready
                        && (!uhf_fix || !uhf || plb<pltest));
        if(conv_nw){ goto L470; }
        goto L490;

    // L470: 收敛后若仍带 level shift，则清零 shift 并回到 L320 重算一次 F，
    // 用无平移的 F 做最终能量/密度。

L470:
        if(std::abs(shift)<1e-10) goto L600;
        shift=0; shiftb=0;
        for(int ii=1;ii<=mpack;++ii) f[ii]=h[ii];
        makea=true; makeb=true; goto L320;

    // L490: 能量下界监控（limscf）：记录最近几次 escf，若单调下降超过阈值
    // 则允许提前结束（不影响 SCF 收敛判据，只是加速）。

L490:
        if(limscf && emin!=0.0 && !(ci||halfe)){
            if(escf<emin){
                iemax=0; iemin=std::min(5,iemin+1);
                for(int ii=1;ii<iemin;++ii) escf0[ii]=escf0[ii+1];
                escf0[iemin]=escf;
                if(iemin>3){
                    for(int ii=2;ii<=iemin;++ii)
                        if(std::abs(escf0[ii]-escf0[ii-1])>0.05*(emin-escf)) goto L540;
                    incitr=true; getout=true; goto L410;
                }
            } else {
                iemin=0; iemax=std::min(5,iemax+1);
                for(int ii=1;ii<iemax;++ii) escf0[ii]=escf0[ii+1];
                escf0[iemax]=escf;
                if(iemax>3){
                    for(int ii=2;ii<=iemax;++ii)
                        if(std::abs(escf0[ii]-escf0[ii-1])>0.05*(escf-emin)) goto L540;
                    incitr=true; getout=true; goto L410;
                }
            }
        }

    // L540: 更新收敛状态标志 ready/iredy，决定下一步是否切换对角化路径。

L540:
        ready = iredy>0 && (std::abs(diff)<sellim*10.0 || pl==0.0);
        ++iredy;
    }
    if(incitr) eold=escf;
    if(niter>2 && camkin && makea){
        if(vec_ai.empty()){
            vec_ai.assign((norbs+1)*(norbs+1),0.0); fock_ai.assign((norbs+1)*(norbs+1),0.0);
            p_ai.assign((norbs+1)*(norbs+1),0.0); h_ai.assign(norbs*norbs+1,0.0); vecl_ai.assign(norbs*norbs+1,0.0);
        }
        interp(na1el,norbs-na1el,modea,escf/enrgy_,f.data(),cflat.data(),theta_.data(),vec_ai.data(),fock_ai.data(),p_ai.data(),h_ai.data(),vecl_ai.data(),eold_alpha_);
    }
    makeb=false;
    if(modea!=3){
        makeb=true;
        if(nscf==2){}
        if(newdg){
            if(okpuly && makea && iredy>1)
                pulay(f,pa,norbs,pold,pold2,pold3,jalp,ialp,6*mpack,frst,pl);
            if((halfe||camkin||getenv("MOPAC_FULL_DIAG")!=nullptr||keywrd.find(" FULLDIAG")!=std::string::npos) && keywrd.find(" HYBRID")==std::string::npos) eigenvectors_LAPACK(cflat,f,eigs,norbs);
            else { auto _b2 = std::chrono::steady_clock::now();
            diag_for_GPU(f,cflat,na1el,eigs,norbs,mpack);
            _tdiag += std::chrono::duration_cast<std::chrono::microseconds>(
                          std::chrono::steady_clock::now() - _b2).count();
            ++_n_pseudo;
            _tpseudo += std::chrono::duration_cast<std::chrono::microseconds>(
                          std::chrono::steady_clock::now() - _b2).count();
            }
        } else {
            auto _b3 = std::chrono::steady_clock::now();
            eigenvectors_LAPACK(cflat,f,eigs,norbs);
            _tdiag += std::chrono::duration_cast<std::chrono::microseconds>(
                          std::chrono::steady_clock::now() - _b3).count();
            ++_n_full;
            _tfull += std::chrono::duration_cast<std::chrono::microseconds>(
                          std::chrono::steady_clock::now() - _b3).count();
        }
        if(prtvec){ j=uhf?2:1; matout(cflat,eigs,norbs,norbs,norbs); }
    }
    if(ifill!=0) swap(cflat,norbs,norbs,na2el,ifill);
    if(uhf){
        density_for_GPU(cflat,fract,nalpha,nalpha_open,1.0,mpack,norbs,1,pa,iopc_calcp);
        if(modea!=3 && !(newdg && okpuly)){ i=niter; if(camkin) i=7; cnvg(pa,pold,pold2,i,pl); }
    } else {
        auto _b4 = std::chrono::steady_clock::now();
        if(halfe) densit(cflat,norbs,norbs,na2el,2.0,na1el,fract,p,1);
        else density_for_GPU(cflat,fract,na2el,na1el,2.0,mpack,norbs,1,p,iopc_calcp);
        _tdens += std::chrono::duration_cast<std::chrono::microseconds>(
                      std::chrono::steady_clock::now() - _b4).count();
        if(modea!=3 && !(newdg && okpuly)) cnvg(p,pold,pold2,niter,pl);
    }
    if(uhf){
        if(niter>2 && camkin && makeb){
            if(vec_bi.empty()){
                vec_bi.assign((norbs+1)*(norbs+1),0.0); fock_bi.assign((norbs+1)*(norbs+1),0.0);
                p_bi.assign((norbs+1)*(norbs+1),0.0); h_bi.assign(norbs*norbs+1,0.0); vecl_bi.assign(norbs*norbs+1,0.0);
            }
            interp(nb1el,norbs-nb1el,modeb,escf/enrgy_,fb.data(),cbflat.data(),theta_.data(),vec_bi.data(),fock_bi.data(),p_bi.data(),h_bi.data(),vecl_bi.data(),eold_beta_);
        }
        makea=false;
        if(modeb!=3){
            makea=true;
            if(newdg){
                if(okpuly && makeb && iredy>1)
                    pulay(fb,pb,norbs,pbold,pbold2,pbold3,jbet,ibet,6*mpack,bfrst,plb);
                if(halfe||camkin||(uhf_fix && (std::getenv("MOPAC_FULL_DIAG")!=nullptr||keywrd.find(" FULLDIAG")!=std::string::npos))) eigenvectors_LAPACK(cbflat,fb,eigb,norbs);
                else diag_for_GPU(fb,cbflat,nb1el,eigb,norbs,mpack);
            } else eigenvectors_LAPACK(cbflat,fb,eigb,norbs);
            if(prtvec) matout(cbflat,eigb,norbs,norbs,norbs);
        }
        density_for_GPU(cbflat,fract,nbeta,nbeta_open,1.0,mpack,norbs,1,pb,iopc_calcp);
        if(!(newdg && okpuly)){ i=niter; if(camkin) i=7; cnvg(pb,pbold,pbold2,i,plb); }
    }
    if(uhf){ for(int ii=1;ii<=mpack;++ii) p[ii]=pa[ii]+pb[ii]; }
    else { for(int ii=1;ii<=mpack;++ii){ pa[ii]=p[ii]*0.5; pb[ii]=pa[ii]; } }
    if(itrmax<3) return;
    oknewd = pl<sellim || oknewd;
    newdg = (pl<trans && oknewd) || newdg;
    if(pl<trans*0.3333) oknewd=true;
    goto L250;

    // L600: SCF 收尾：再做一次精确对角化，按需调用 meci()（CI）及 HYBRID
    // 精修，最后累加能量并更新 emin。

L600:
    ee=helect(norbs,pa,h,f);
    if(uhf) ee+=helect(norbs,pb,h,fb); else ee*=2.0;
    if(capps) ee+=capcor(nat,nfirst,nlast,p,h);
    if(nscf==0 || last==1 || ci || halfe){
        for(int ii=1;ii<=mpack;++ii) pold[ii]=f.data()[ii];;
        auto _b5 = std::chrono::steady_clock::now();
        eigenvectors_LAPACK(cflat,pold,eigs,norbs);
        _tdiag += std::chrono::duration_cast<std::chrono::microseconds>(
                      std::chrono::steady_clock::now() - _b5).count();
        // Sync flat column-major c (0-based physical) into common 2-D c
        // for meci/halfe, which read c[row][col] per official Fortran.
        if ((int)common_arrays_C::c.size() < norbs + 1)
            common_arrays_C::c.assign(norbs + 1,
                                      std::vector<double>(norbs + 1, 0.0));
        for (int col = 1; col <= norbs; ++col)
            for (int row = 1; row <= norbs; ++row)
                common_arrays_C::c[row][col] = cflat[(col - 1) * norbs + (row - 1)];
        if(last==1) phase_lock(cflat,norbs);
        if(uhf){
            for(int ii=1;ii<=mpack;++ii) pold[ii]=fb.data()[ii];; eigenvectors_LAPACK(cbflat,pold,eigb,norbs);
            if(last==1) phase_lock(cbflat,norbs);
            for(int ii=1;ii<=mpack;++ii) pold[ii]=pa.data()[ii];;
        } else for(int ii=1;ii<=mpack;++ii) pold[ii]=p.data()[ii];;
        // Opt-in: dump the converged UHF alpha/beta MO coefficients and orbital
        // energies (text) for offline analysis (e.g. per-spin LMO localisation).
        if (uhf) {
            if (const char* _dump = std::getenv("MOPAC_DUMP_UHF")) {
                if (FILE* fp = std::fopen(_dump, "w")) {
                    // Self-check: is cflat an orthonormal column-major MO matrix?
                    double _dev = 0.0, _pdev = 0.0;
                    for (int s = 0; s < norbs; ++s)
                        for (int t = 0; t < norbs; ++t) {
                            double d = 0.0;
                            for (int i = 0; i < norbs; ++i)
                                d += cflat[i + s*norbs] * cflat[i + t*norbs];
                            _dev = std::max(_dev, std::abs(d - (s==t?1.0:0.0)));
                        }
                    for (int i = 1; i <= norbs; ++i)
                        for (int j = 1; j <= norbs; ++j) {
                            double d = 0.0;
                            for (int s = 0; s < na1el; ++s)
                                d += cflat[(i-1) + s*norbs] * cflat[(j-1) + s*norbs];
                            _pdev = std::max(_pdev, std::abs(d - pa[i*(i-1)/2 + (j<=i?j:i)]));
                        }
                    std::fprintf(stderr, "DUMPUHF: |C^T C-I|max=%.3e |Cocc Cocc^T-Pa|max=%.3e norbs=%d na=%d\n", _dev, _pdev, norbs, na1el);
                    std::fprintf(fp, "%d %d %d\n", norbs, na1el, nb1el);
                    for (int j = 1; j <= norbs; ++j)
                        for (int i = 1; i <= norbs; ++i)
                            std::fprintf(fp, "%.17g\n", cflat[(j-1)*norbs+(i-1)]);
                    for (int j = 1; j <= norbs; ++j)
                        for (int i = 1; i <= norbs; ++i)
                            std::fprintf(fp, "%.17g\n", cbflat[(j-1)*norbs+(i-1)]);
                    for (int i = 1; i <= norbs; ++i) std::fprintf(fp, "%.17g\n", eigs[i]);
                    for (int i = 1; i <= norbs; ++i) std::fprintf(fp, "%.17g\n", eigb[i]);
                    // packed lower-triangle densities (1-based, index i(i-1)/2+j)
                    for (int i = 1; i <= norbs; ++i)
                        for (int j = 1; j <= i; ++j)
                            std::fprintf(fp, "%.17g\n", pa[i*(i-1)/2 + j]);
                    for (int i = 1; i <= norbs; ++i)
                        for (int j = 1; j <= i; ++j)
                            std::fprintf(fp, "%.17g\n", pb[i*(i-1)/2 + j]);
                    std::fclose(fp);
                }
            }
        }
        if(ci||halfe){
            sum=meci();
            if(moperr) return;
            ee+=sum;
        }
        // HYBRID option: exact-refine the converged state (closed shell).
        // The SCF main loop stays on the serial pseudo-diagonalization path;
        // a single exact diagonalization of the converged Fock rebuilds the
        // density and energy at the cost of one dsyevd call.
        if(keywrd.find(" HYBRID")!=std::string::npos){
            if(uhf){
                fprintf(stdout, " HYBRID: skipped for UHF (closed-shell refinement only)\n");
            } else {
                auto _bh = std::chrono::steady_clock::now();
                std::vector<double> c_hyb(norbs*norbs+1,0.0), e_hyb(norbs+1,0.0);
                eigenvectors_LAPACK(c_hyb, f, e_hyb, norbs);
                density_for_GPU(c_hyb,fract,na2el,na1el,2.0,mpack,norbs,1,p,iopc_calcp);
                for(int ii=1;ii<=mpack;++ii){ pa.data()[ii]=0.5*p.data()[ii]; pb.data()[ii]=pa.data()[ii]; }
                ee=helect(norbs,p,h,f);
                if(capps) ee+=capcor(nat,nfirst,nlast,p,h);
                double _th = std::chrono::duration<double,std::milli>(
                             std::chrono::steady_clock::now()-_bh).count();
                fprintf(stdout, "\n HYBRID: full-refined E(elec)=%.6f au  HOF=%.6f kcal/mol  (exact-refine %.2f ms)\n",
                        ee, (ee+enuclr)*enrgy_+atheat, _th);
                fflush(stdout);
            }
        }
    }
    if (md_warm) {
        warm_pa.assign(pa.begin(), pa.end());
        warm_pb.assign(pb.begin(), pb.end());
        warm_ready = true;
    }
    ++nscf;
    if(allcon && std::abs(bshift-4.44)<1e-7){
        camkin=false; allcon=false; newdg=false; bshift=-10; okpuly=false;
    }
    shift=1.0;
    escf=(ee+enuclr)*enrgy_+atheat;
    if(emin==0.0) emin=escf; else emin=std::min(emin,escf);

    // Phase-3: per-SCF-call profiling (opt-in, stderr).  Shows where the time
    // goes between the Fock builds, (pseudo-)diagonalisations and density
    // assemblies, which is what decides whether XL-BOMD or SCF tuning matters.
    if (getenv("MOPAC_ITERPROF") != nullptr) {
        std::fprintf(stderr,
                     "ITPROF niter=%d fock2=%lld diag=%lld dens=%lld pseudo=%lld full=%lld"
                     " n_pseudo=%d n_full=%d norbs=%d\n",
                     niter, _tf2, _tdiag, _tdens, _tpseudo, _tfull,
                     _n_pseudo, _n_full, norbs);
    }
}

// delete_iter_arrays: F90 deallocates scratch arrays; C++ RAII makes this a no-op.
void delete_iter_arrays() {}
