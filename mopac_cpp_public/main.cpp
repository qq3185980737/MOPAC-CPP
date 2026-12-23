// main.cpp — C++ translation of "MOPAC for Windows.F90" (program MOPAC_win).
// The original uses Intel QuickWin (IFQWIN/DFLIB) for a windowed menu GUI.
// That platform glue is dropped; this provides a console entry point that
// performs the same core initialization and runs MOPAC.

//
// ============================================================================
// 【中文导读】main() —— 控制台入口（原版为 QuickWin 窗口程序 MOPAC_win）
// ----------------------------------------------------------------------------
// 1) 调用链：main() -> run_mopac() -> getdat() 读取 <job>.mop -> 按关键字分派
//    计算（iter/ef/lbfgs/drc/...）-> writmo() 输出结果。
// 2) 输入文件来自命令行：main() 把 run 置为 1；getdat() 用 __argv[run] 即
//    argv[1] 作为数据卡文件名，并据此拼出 .out/.arc 等文件名。
// 3) gui=false 表示控制台模式；iw0 是 GUI 用的“摘要输出”通道（原版默认 -1，
//    表示不用），这里置 0。真正的输出走 stdout，会被 run_mopac() 重定向到
//    <input>.out。
// 4) 许可证：原版通过 password() 校验并设置 ijulian/site_no；本归档的
//    mopac.F90 中该调用已被注释掉。本移植直接赋固定值（ijulian=123,
//    site_no=88），等价于跳过校验，
//    仅供研究与本地验证，不要用于对外分发。
// 5) 注意：argv 形参本身没有被使用，取文件名发生在 getdat() 内部（见上）。
// ============================================================================

#include <cstdio>
#include <cstdlib>
#include <string>

#ifdef MOPAC_USE_MKL
#include <mkl.h>
#endif

#include "chanel_C.h"
#include "molkst_C.h"

// Forward declarations of the computational entry points.
void GetDateStamp(std::string& line, std::string& verson);
void run_mopac();

using namespace chanel_C;
using namespace molkst_C;

int main(int argc, char** argv) {
    // ----------------------------------------------------------------
    // MKL threading default.
    // A single thread is the only setting that reproduces the official
    // mkl_sequential Fortran build bit for bit, so it is the default.
    // The user may opt into parallelism through MKL_NUM_THREADS,
    // OMP_NUM_THREADS or the THREADS= keyword (resolved in run_mopac,
    // which re-exports this variable before the first MKL call).
    // mkl_set_num_threads() itself cannot be used: libiomp5md clashes with
    // the MSVC /openmp (vcomp140) runtime already loaded in this process,
    // and calling into it crashes with an access violation.
    // ----------------------------------------------------------------
    if (std::getenv("MKL_NUM_THREADS") == nullptr &&
        std::getenv("OMP_NUM_THREADS") == nullptr) {
        _putenv_s("MKL_NUM_THREADS", "1");
    }
#ifdef MOPAC_USE_MKL
    // ----------------------------------------------------------------
    // MKL CPU dispatch must be pinned to the "compatible" kernel set.
    // The ifx-built 2016 reference resolves MKL's dispatch to the baseline
    // (SSE2) kernels, while a separately linked MSVC build resolves to the
    // AVX-512 kernels.  Both are correct, but they reduce in a different
    // order, so dense products differ in their last bit: inside prjfc the
    // second dgemm (P*(F*P), n=114) produced f(2,2)=0x4077c355c29107b5 with
    // the AVX-512 kernel and 0x4077c355c29107b6 with the reference kernel.
    // Forcing CBWR to COMPATIBLE reproduces the reference dispatch exactly
    // and removes that 1 ULP seed from the EF Hessian.
    // Must run before the first MKL call.
    // ----------------------------------------------------------------
    // 【结论 2026-12-23】"方案 C（只锁 prjfc 的 dgemm + dsyevd）"在 MKL 上不可行：
    // mkl_cbwr_set 必须在任何 MKL 调用之前设定，运行期再次调用会直接崩
    // 0xC0000005（三次实测，.out 截断在坐标块）。MKL 的 kernel dispatch 是
    // 进程级的，无法按调用点分别选择，只能全局二选一。
    if (std::getenv("MKL_CBWR") == nullptr) {
        mkl_cbwr_set(MKL_CBWR_COMPATIBLE);
    }
#endif
    gui = false;
    iw0 = 0;

    // 许可证字段：原版由 password() 设置；这里给固定值以跳过校验（见文件头说明）。

    ijulian = 123;
    site_no = 999;              // match reference build banner ("Site#:  999")
    run = 1;                    // argv[1] = data-set filename
    program_name = "Standalone MOPAC ";

    if (argc <= 1) {
        std::printf("\n");
        std::printf("  MOPAC: supply a data-set filename as the first argument.\n");
        return EXIT_SUCCESS;
    }

    GetDateStamp(line, verson);
    run_mopac();
    return EXIT_SUCCESS;
}
