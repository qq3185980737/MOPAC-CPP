// ============================================================================
// 【中文导读】MOZYME_C.cpp —— MOZYME 局域轨道/成键
// ----------------------------------------------------------------------------
// 对应 MOPAC 2016 MOZYME_C.F90 的 C++ 移植（或同源子程序）。
// 约定：保持 Fortran 1-based 索引、打包下三角/列主序布局；具体实现与
// 关键字分支见文件内函数及原有英文注释；缺失/占位处已记录在
// docs/TRANSLATION_GAPS.md。
// ============================================================================

// MOZYME_C.cpp — storage for MOZYME_C (subset).
#include "MOZYME_C.h"
namespace MOZYME_C {
// 【修复12】Fortran 里 afn(20)/atomname(20,14)/n_add(20) 是带 data 语句的模块
// 静态表（20 种氨基酸的 3 字母名、原子名与加氢数）。移植后三个都是空 vector，
// ADD-H 走到 add_hydrogen_atoms.cpp:307 `afn[j] == ...` 即空 vector 越界，
// 在 std::string 比较里解引用空 _Myfirst 崩溃。这里按 Fortran data 语句补全。
std::vector<std::string> afn = {
    "",    "GLY", "ALA", "SER", "CYS", "VAL", "THR", "ILE", "PRO", "MET",
    "ASP", "ASN", "LEU", "LYS", "GLU", "GLN", "ARG", "HIS", "PHE", "TYR", "TRP"};
std::vector<std::vector<std::string>> atomname(21, std::vector<std::string>(15, "    "));
std::vector<int> n_add = {0, 4, 5, 6, 6, 7, 7, 8, 7, 8, 8, 8, 8, 9, 9, 9, 11, 10, 11, 12, 14};

// atomname 的内容（Fortran data），行=氨基酸序号，列=该残基第几个重原子
static const char* const kAtomName[21][15] = {
    {""},
    {"", "N  ", "CA ", "C  ", "O  "},                                                     // GLY
    {"", "N  ", "CA ", "C  ", "O  ", "CB "},                                              // ALA
    {"", "N  ", "CA ", "C  ", "O  ", "CB ", "OG "},                                       // SER
    {"", "N  ", "CA ", "C  ", "O  ", "CB ", "SG "},                                       // CYS
    {"", "N  ", "CA ", "C  ", "O  ", "CB ", "CG1", "CG2"},                                // VAL
    {"", "N  ", "CA ", "C  ", "O  ", "CB ", "OG1", "CG2"},                                // THR
    {"", "N  ", "CA ", "C  ", "O  ", "CB ", "CG1", "CG2", "CD1"},                         // ILE
    {"", "N  ", "CA ", "C  ", "O  ", "CB ", "CG ", "CD "},                                // PRO
    {"", "N  ", "CA ", "C  ", "O  ", "CB ", "CG ", "SD ", "CE "},                         // MET
    {"", "N  ", "CA ", "C  ", "O  ", "CB ", "CG ", "OD1", "OD2"},                         // ASP
    {"", "N  ", "CA ", "C  ", "O  ", "CB ", "CG ", "OD1", "ND2"},                         // ASN
    {"", "N  ", "CA ", "C  ", "O  ", "CB ", "CG ", "CD1", "CD2"},                         // LEU
    {"", "N  ", "CA ", "C  ", "O  ", "CB ", "CG ", "CD ", "CE ", "NZ "},                  // LYS
    {"", "N  ", "CA ", "C  ", "O  ", "CB ", "CG ", "CD ", "OE1", "OE2"},                  // GLU
    {"", "N  ", "CA ", "C  ", "O  ", "CB ", "CG ", "CD ", "OE1", "NE2"},                  // GLN
    {"", "N  ", "CA ", "C  ", "O  ", "CB ", "CG ", "CD ", "NE ", "CZ ", "NH1", "NH2"},    // ARG
    {"", "N  ", "CA ", "C  ", "O  ", "CB ", "CG ", "ND1", "CD2", "CE1", "NE2"},           // HIS
    {"", "N  ", "CA ", "C  ", "O  ", "CB ", "CG ", "CD1", "CD2", "CE1", "CE2", "CZ "},    // PHE
    {"", "N  ", "CA ", "C  ", "O  ", "CB ", "CG ", "CD1", "CD2", "CE1", "CE2", "CZ ", "OH "},              // TYR
    {"", "N  ", "CA ", "C  ", "O  ", "CB ", "CG ", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"} // TRP
};

namespace {
// 用上面的 data 表填 atomname（进程启动时一次）。
struct AtomNameInit {
    AtomNameInit() {
        for (int i = 1; i <= 20; ++i)
            for (int k = 1; k <= n_add[i] && k <= 14; ++k)
                atomname[i][k] = kAtomName[i][k];
    }
} g_atomname_init;
}  // namespace
bool lijbo = false;
std::vector<std::vector<int>> nijbo;
bool direct = false;
bool semidr = false;
bool rapid = false;
double thresh = 0.0;
double scfref = 0.0;
std::vector<double> partp;
std::vector<double> parth;
std::vector<double> partf;
std::vector<int> nbackb(5, 0);
int jatom = 0;
int iatom = 0;
int loop = 1;
int mxeno = 0;
// 【修复12】残基相关的这些数组在 Fortran 里是模块静态量（固定尺寸，加载器
// 零初始化），移植成 vector 后全项目没有任何分配点。ADD-H 会强制走
// geochk 的残基识别分支（lres），第一条语句 `angles[i].assign(4,0)` 就
// 命中空 vector 的 _Myfirst=nullptr，直接 0xC0000005。这里按 Fortran 尺寸
// 在定义处一次性分配（1-based，预留 0 槽）：
//   txeno(11)*40, nxeno(4,11), allres(-999:9999)*4, maxres=9999,
//   bbone(3,-20:9999), angles(3,9999)【移植为转置：angles[res][1..3]】,
//   allr(-999:9999), res_start(9999), start_res(100), tyres(23)*3, tyr(23)
std::vector<std::string> txeno(12, std::string(40, ' '));
std::vector<std::vector<int>> nxeno(5, std::vector<int>(12, 0));
std::vector<std::string> allres(10000, "    ");
int maxres = 9999;
std::vector<std::vector<int>> bbone(4, std::vector<int>(10001, 0));
std::vector<std::vector<double>> angles(10000, std::vector<double>(4, 0.0));
std::vector<std::string> allr(10000, " ");
std::vector<int> ions;
std::vector<int> res_start(10000, 0);
std::vector<int> start_res(101, 0);
std::vector<int> at_res;
std::vector<std::string> tyres(24, "   ");
std::vector<std::string> tyr(24, " ");
int size_mres = 23;
bool odd_h = false;
std::vector<int> iorbs;
std::vector<double> ws;
int Lewis_tot=0;
std::vector<std::vector<int>> Lewis_elem;
std::vector<int> iz;
std::vector<int> ib;
int icharges=0;
std::vector<int> iij, numij, ijall, iijj;
int nres = 0;
int k = 0;
int nvirtual=0, noccupied=0;

double pmax = 0.0;
bool use_three_point_extrap = false;

std::vector<int> isort, nce, ncf, ncocc, ncvir, nnce, nncf, icocc, icvir;
std::vector<double> cocc, cvir;
int cocc_dim=0, cvir_dim=0, icocc_dim=0, icvir_dim=0;
double tiny=0.0, sumt=0.0, ovmax=0.0, energy_diff=0.0; int ijc=0;
double sumb=0.0; std::vector<double> fmo;
std::vector<std::vector<int>> ifmo;
std::vector<int> jopt;
int numred=0;
int norred=0, nelred=0;
int mode=0;
std::vector<int> kopt;
std::vector<double> part_dxyz, p1, p2, p3;
std::vector<int> idiag, nfmo;
int fmo_dim=0;
double refnuc=0.0;   // reference nuclear energy (hcore_for_MOZYME); global per MOZYME_C.h


double shift=0.0; double cutofs=49.0; int ij_dim=0; int morb=4; std::vector<double> tvec; int ipad2=1000000; int ipad4=1000000;
std::vector<std::vector<double>> geo_1, geo_2;
std::vector<double> dxyz_1, dxyz_2;
std::vector<double> xparam_1, xparam_2;
std::vector<double> partf_1, partp_1, parth_1;
std::vector<double> partf_2, partp_2, parth_2;
std::vector<double> f_1, p_1, f_2, p_2;
std::vector<int> nbonds_1, nbonds_2;
std::vector<std::vector<int>> ibonds_1, ibonds_2;
std::vector<int> icocc_1, icvir_1, ncocc_1, ncvir_1;
std::vector<int> nncf_1, nnce_1, ncf_1, nce_1;
std::vector<int> iij_1, iijj_1, ijall_1, numij_1, iorbs_1;
std::vector<std::vector<int>> nijbo_1;
std::vector<double> cocc_1, cvir_1;
std::vector<int> icocc_2, icvir_2, ncocc_2, ncvir_2;
std::vector<int> nncf_2, nnce_2, ncf_2, nce_2;
std::vector<int> iij_2, iijj_2, ijall_2, numij_2, iorbs_2;
std::vector<std::vector<int>> nijbo_2;
std::vector<double> cocc_2, cvir_2;
}  // namespace MOZYME_C
