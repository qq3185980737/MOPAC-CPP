// ============================================================================
// 【中文导读】run_mopac_deps_stubs.cpp —— 主驱动/运行控制
// ----------------------------------------------------------------------------
// 对应 MOPAC 2016 run_mopac_deps_stubs.F90 的 C++ 移植（或同源子程序）。
// 约定：保持 Fortran 1-based 索引、打包下三角/列主序布局；具体实现与
// 关键字分支见文件内函数及原有英文注释；缺失/占位处已记录在
// docs/TRANSLATION_GAPS.md。
// ============================================================================

// run_mopac_deps_stubs.cpp — legacy linkage data + platform stand-ins for
// run_mopac and old-style ports.
//
// The routines declared in run_mopac_deps_stubs.h all resolve to real
// translations (2026-09-28):
//   update_txtatm / write_sequence   -> geochk_txtatm.cpp
//   delete_MOZYME_arrays             -> set_up_MOZYME_arrays.cpp
//   write_path_html / add_path       -> pathk.cpp / pdbout.cpp
//   Locate/Refine_TS_for_Proteins    -> big_swap.cpp
//   check_h / check_CVS              -> lewis.cpp
//   set_up_rapid / set_up_dentate    -> set_up_RAPID.cpp / set_up_dentate.cpp
//   hcore_for_MOZYME / picopt / pinout / symtrz -> their own translation files
//   setcup / setup_nhco              -> moldat_helpers.cpp
// CPU_0 / CPU_1 / wall_clock_0 / wall_clock_1 are defined by timer.cpp.
//
// This file keeps only:
//   * MKL thread-control stand-ins (the real MOPAC links against MKL),
//   * legacy bare globals used by old-style ports (symtrz/symtry/tidy/thermo/
//     timout), which coexist with the namespaced module globals.
#include "run_mopac_deps_stubs.h"

#include <string>
#include <thread>
#include <vector>

// MKL thread control is handled by setting MKL_NUM_THREADS in the process
// environment before MKL initialises (see run_mopac.cpp).  Calling the real
// mkl_set_num_threads here crashes because the Intel OpenMP runtime
// (libiomp5md) and the MSVC /openmp runtime (vcomp140) cannot coexist in one
// process.  mkl_get_max_threads() only serves as the physical core-count cap
// for the THREADS= keyword, so it reports the real core count.
int mkl_get_max_threads() {
    unsigned n = std::thread::hardware_concurrency();
    return n ? static_cast<int>(n) : 1;
}
void mkl_set_num_threads(int /*n*/) {}

int msdel = 0;

// --- legacy bare globals used by symtrz.cpp / symtry.cpp / tidy.cpp /
//     thermo.cpp / timout.cpp (old-style ports) ---
int numat = 0, norbs = 0, maxci = 0, lab = 0, ndep = 0, nclass = 0, iw = 0;
bool moperr = false;
std::vector<int> nfirst, nlast, jndex;
std::vector<double> coord[4];
int nat[1024] = {0}, atmass[1024] = {0};
int idepfn[1024] = {0}, locpar[1024] = {0}, locdep[1024] = {0}, na[1024] = {0};
double depmul[1024] = {0}, geo[1024] = {0};
double elem[4][4][21] = {{{0}}};
std::vector<std::vector<int>> jelem;
std::vector<std::string> namo;
const char* keywrd = "";
