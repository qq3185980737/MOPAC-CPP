// ============================================================================
// 【中文导读】common_arrays_C.cpp —— 公共数组存储（对应 common_arrays_C.F90）
// ----------------------------------------------------------------------------
// 存放 MOPAC 的全局数组：nat/nbonds/na/nb/nc/nfirst/nlast/labels（连接性），
// h/f/p/pold/w/eigs/eigb（Fock、密度、本征值），uspd/coord 等。
// 全部 1-based（下标 0 为填充）；维度约定见 common_arrays_C.h。
// ============================================================================

// ============================================================================
// 【中文导读】common_arrays_C.cpp —— 公共数组存储（对应 common_arrays_C.F90）
// ----------------------------------------------------------------------------
// 存放 MOPAC 的全局数组：nat/nbonds/na/nb/nc/nfirst/nlast/labels（连接性），
// h/f/p/pold/w/eigs/eigb（Fock、密度、本征值），uspd/coord 等。
// 全部 1-based（下标 0 为填充）；维度约定见 common_arrays_C.h。
// ============================================================================

// common_arrays_C.cpp — storage for the module-level data of Common_arrays_C.
#include "common_arrays_C.h"

namespace common_arrays_C {
std::vector<int> na_store;  // stored NA connectivity (getgeo IRC/DRC)
std::vector<double> fmatrx; // force matrix, packed lower triangle (force.F90)

std::vector<double> f;
std::vector<double> eigs; std::vector<double> eigb;

std::vector<int> nat;
std::vector<int> nbonds;
std::vector<int> labels;
std::vector<int> na;
std::vector<int> nb, nc;
std::vector<int> nfirst;
std::vector<double> uspd; // one-electron integrals (hcore.F90)
std::vector<int> nlast;
std::vector<int> breaks(401, 0);   // 【修复10】Fortran breaks(400)，1-based，见下方 break_coords 说明
std::vector<std::vector<int>> ibonds;
std::vector<std::vector<int>> lopt;
std::vector<std::vector<int>> loc;
std::vector<double> atmass;
std::vector<double> xparam;
std::vector<std::vector<double>> coord;
std::vector<std::vector<double>> geo;
std::vector<std::vector<double>> coorda;
std::vector<std::vector<double>> geoa;
std::vector<std::vector<double>> fcint;
// 【修复10】Fortran 里 breaks(400) 与 break_coords(3,400) 是静态 common 块，
// 由加载器零初始化、始终存在。移植成 vector 后全项目没有任何分配点，
// 于是 reset_breaks / geochk / getpdb 对它们的每次读写都是空 vector 越界：
// 读 -> 解引用空 _Myfirst 直接 0xC0000005（ADD-H 崩溃即此处），
// 写 -> 静默堆破坏。这里按 Fortran 尺寸在定义处一次性分配（1-based，留 0 槽）。
std::vector<std::vector<double>> break_coords(3, std::vector<double>(401, 0.0));
std::vector<char> l_atom;
std::vector<double> hesinv;
std::vector<double> profil;
int time_start[8] = {};
std::vector<double> ch;
std::vector<std::string> txtatm;
std::vector<std::string> txtatm1;
std::vector<std::string> all_comments;
std::vector<std::vector<double>> tvec(4, std::vector<double>(4, 0.0));
std::string chains;
std::vector<double> Vab;
std::vector<int> cell_ijk;
std::vector<int> acceptor_a, acceptor_b;
std::vector<int> bonding_a_h, bonding_b_h;
std::vector<std::string> H_txt;      // hydrogen-bond diagnostic text (prt_hbonds)
std::vector<double> H_energy;        // hydrogen-bond energies (prt_hbonds)

std::vector<double> p;
std::vector<double> pdiag;
std::vector<std::vector<double>> c;
std::vector<double> pa;
std::vector<double> pb;
std::vector<std::vector<double>> cb;
std::vector<double> bondab;
std::vector<double> h;
std::vector<double> w;
std::vector<std::vector<double>> po(11, std::vector<double>(110, 0.0));
std::vector<double> wk;
std::vector<std::vector<int>> pibonds;
std::vector<double> dxyz;
std::vector<int> hblist;
std::vector<double> grad;
std::vector<double> gnext1, gmin1, aicorr;
std::vector<std::string> simbol;
std::vector<double> errfn, fb;
std::vector<double> T_range, HOF_tot, H_tot, Cp_tot, S_tot;
std::vector<std::string> pibonds_txt;
std::vector<double> q;
std::vector<int> ifact;
std::vector<int> i1fact;
std::vector<double> xparef;
std::vector<double> ptot2;
std::vector<int> nw;
}  // namespace common_arrays_C
