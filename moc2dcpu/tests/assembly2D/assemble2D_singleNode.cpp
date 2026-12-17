#include <array>
#include <iostream>

#include <openmoc/CPULSSolver.h>
#include <openmoc/CPUSolver.h>
#include "moc2dcpu/MOC2DSolver_CP.h"
#include "moc2dcpu/GPUMOC2DSolver_CP.h"
#include "moc2dcpu/MOC2DSolver_RTBA.h"
#include "moc2dcpu/MOC2DSolver_Atomic.h"
// #include "moc2dcpu/GPUMOC2DSolver_Atomic.h"
#include "moc2dcpu/MOC2DSolver_TLS.h"
#include "moc2dcpu/MOC2DSolver_RaceFree.h"
#include "moc2dcpu/MOC2DLSSolver_CP.h"
#include "moc2dcpu/MOC2DLSSolver_RTBA.h"
#include "moc2dcpu/MOC2DLSSolver_Atomic.h"
#include "moc2dcpu/MOC2DLSSolver_TLS.h"
#include "moc2dcpu/MOC2DLSSolver_RaceFree.h"
#include "../getopts/option.h"

using namespace moc2dcpu;
using namespace openmoc;

// 将7x7矩阵扩展成nxn矩阵
std::vector<FP_PRECISION> expand_matrix(FP_PRECISION *A, int n)
{
  std::vector<FP_PRECISION> A_exp;
  A_exp.resize(n * n, 0.0);
  std::fill(A_exp.begin(), A_exp.end(), 0.0);
  for (int i = 0; i < n; i++)
  {
    for (int j = 0; j < n; j++)
    {
      A_exp[i * n + j] = A[(i % 7) * 7 + (j % 7)];
    }
  }
  return A_exp;
}

// 将7数组扩展成n数组
std::vector<FP_PRECISION> expand_vector(FP_PRECISION *x, int n)
{
  std::vector<FP_PRECISION> x_exp;
  x_exp.resize(n, 0.0);
  for (int i = 0; i < n; i++)
  {
    x_exp[i] = x[i % 7];
  }
  return x_exp;
}

int main(int argc, char *argv[])
{

  /* Domain decomposition / modular ray tracing */
  int nx = 1;
  int ny = 1;
  bool is_padding = false;
  std::string algo = "cp";
  std::string assum = "FSR";
  std::string bc = "reflective";

  Options opts;
  try
  {
    opts.set_help_message("Supported options:\n"
                          "-nx: number of assembles in the x-direction\n"
                          "-ny: number of assembles in the y-direction\n"
                          "-azim_spacing: azimuthal spacing\n"
                          "-groups: number of energy groups\n"
                          "-bc: boundary condition type (default: reflective, vacuum)\n"
                          "-iters: number of iterations (default: 10)\n"
                          "-padding: padding for vectorization (default: false)\n"
                          "-assum: assumption type FSR, LSR (default: FSR)\n"
                          "-algo: techniques cp, rtba, atomic, atomic-gpu-maxthread, atomic-gpu-polargroup, atomic-gpu-persistent, racefree, tls, openmoc (default: cp)\n");

    opts.add_options({{"-nx", 1},
                      {"-ny", 1},
                      {"-azim_spacing", 1},
                      {"-groups", 1},
                      {"-bc", 1},
                      {"-iters", 1},
                      {"-padding", 0},
                      {"-algo", 1},
                      {"-assum", 1}});
    opts.input(argc, argv);

    if (opts.option_exist("-nx"))
      nx = from_string<int>(opts.option_value("-nx", 0));
    if (opts.option_exist("-ny"))
      ny = from_string<int>(opts.option_value("-ny", 0));

    is_padding = opts.option_exist("-padding");

    if (opts.option_exist("-assum"))
    {
      assum = opts.option_value("-assum", 0);
    }

    if (opts.option_exist("-bc"))
    {
      bc = opts.option_value("-bc", 0);
    }

    if (opts.option_exist("-algo"))
    {
      algo = opts.option_value("-algo", 0);
    }
  }
  catch (const std::exception &e)
  {
    std::cerr << e.what() << std::endl;
    return EXIT_FAILURE;
  }

  /* Define simulation parameters */
#ifdef _OPENMP
  int num_threads = omp_get_max_threads();
#else
  int num_threads = 1;
#endif
  FP_PRECISION azim_spacing = 0.02;
  int num_azim = 64;
  int num_polar = 6;
  FP_PRECISION tolerance = 1e-15;
  int max_iters = 10;
  constexpr int axial_refines = 1;

  if (opts.option_exist("-azim_spacing"))
    azim_spacing = from_string<FP_PRECISION>(opts.option_value("-azim_spacing", 0));

  if (opts.option_exist("-iters"))
    max_iters = from_string<int>(opts.option_value("-iters", 0));

  /* Set logging information */
  set_log_level("NORMAL");
  log_printf(TITLE, "Simulating the OECD's C5G7 Benchmark Problem...");

  /* Define material properties */
  log_printf(NORMAL, "Defining material properties...");

  const size_t num_groups = 7;
  std::map<std::string, std::array<FP_PRECISION, num_groups>> sigma_a;
  std::map<std::string, std::array<FP_PRECISION, num_groups>> nu_sigma_f;
  std::map<std::string, std::array<FP_PRECISION, num_groups>> sigma_f;
  std::map<std::string, std::array<FP_PRECISION, num_groups * num_groups>> sigma_s;
  std::map<std::string, std::array<FP_PRECISION, num_groups>> chi;
  std::map<std::string, std::array<FP_PRECISION, num_groups>> sigma_t;

  /* Define water cross-sections */
  sigma_a["Water"] = std::array<FP_PRECISION, num_groups>{6.0105E-4, 1.5793E-5,
                                                    3.3716E-4, 0.0019406, 0.0057416, 0.015001, 0.037239};
  nu_sigma_f["Water"] = std::array<FP_PRECISION, num_groups>{0, 0, 0, 0, 0, 0, 0};
  sigma_f["Water"] = std::array<FP_PRECISION, num_groups>{0, 0, 0, 0, 0, 0, 0};
  sigma_s["Water"] = std::array<FP_PRECISION, num_groups * num_groups>{0.0444777, 0.1134, 7.2347E-4, 3.7499E-6, 5.3184E-8, 0.0, 0.0,
                                                                 0.0, 0.282334, 0.12994, 6.234E-4, 4.8002E-5, 7.4486E-6, 1.0455E-6,
                                                                 0.0, 0.0, 0.345256, 0.22457, 0.016999, 0.0026443, 5.0344E-4,
                                                                 0.0, 0.0, 0.0, 0.0910284, 0.41551, 0.063732, 0.012139,
                                                                 0.0, 0.0, 0.0, 7.1437E-5, 0.139138, 0.51182, 0.061229,
                                                                 0.0, 0.0, 0.0, 0.0, 0.0022157, 0.699913, 0.53732,
                                                                 0.0, 0.0, 0.0, 0.0, 0.0, 0.13244, 2.4807};
  chi["Water"] = std::array<FP_PRECISION, num_groups>{0, 0, 0, 0, 0, 0, 0};
  sigma_t["Water"] = std::array<FP_PRECISION, num_groups>{0.159206, 0.41297,
                                                    0.59031, 0.58435, 0.718, 1.25445, 2.65038};

  /* Define UO2 cross-sections */
  sigma_a["UO2"] = std::array<FP_PRECISION, num_groups>{0.0080248, 0.0037174,
                                                  0.026769, 0.096236, 0.03002, 0.11126, 0.28278};
  nu_sigma_f["UO2"] = std::array<FP_PRECISION, num_groups>{0.02005998, 0.002027303,
                                                     0.01570599, 0.04518301, 0.04334208, 0.2020901, 0.5257105};
  sigma_f["UO2"] = std::array<FP_PRECISION, num_groups>{0.00721206, 8.19301E-4,
                                                  0.0064532, 0.0185648, 0.0178084, 0.0830348, 0.216004};
  sigma_s["UO2"] = std::array<FP_PRECISION, num_groups * num_groups>{0.127537, 0.042378, 9.4374E-6, 5.5163E-9, 0.0, 0.0, 0.0,
                                                               0.0, 0.324456, 0.0016314, 3.1427E-9, 0.0, 0.0, 0.0,
                                                               0.0, 0.0, 0.45094, 0.0026792, 0.0, 0.0, 0.0,
                                                               0.0, 0.0, 0.0, 0.452565, 0.0055664, 0.0, 0.0,
                                                               0.0, 0.0, 0.0, 1.2525E-4, 0.271401, 0.010255, 1.0021E-8,
                                                               0.0, 0.0, 0.0, 0.0, 0.0012968, 0.265802, 0.016809,
                                                               0.0, 0.0, 0.0, 0.0, 0.0, 0.0085458, 0.27308};
  chi["UO2"] = std::array<FP_PRECISION, num_groups>{0.58791, 0.41176, 3.3906E-4,
                                              1.1761E-7, 0.0, 0.0, 0.0};
  sigma_t["UO2"] = std::array<FP_PRECISION, num_groups>{0.177949, 0.329805,
                                                  0.480388, 0.554367, 0.311801, 0.395168, 0.564406};

  /* Define MOX-4.3% cross-sections */
  sigma_a["MOX-4.3%%"] = std::array<FP_PRECISION, num_groups>{0.0084339, 0.0037577,
                                                        0.02797, 0.10421, 0.13994, 0.40918, 0.40935};
  nu_sigma_f["MOX-4.3%%"] = std::array<FP_PRECISION, num_groups>{0.021753,
                                                           0.002535103, 0.01626799, 0.0654741, 0.03072409, 0.666651, 0.7139904};
  sigma_f["MOX-4.3%%"] = std::array<FP_PRECISION, num_groups>{0.00762704,
                                                        8.76898E-4, 0.00569835, 0.0228872, 0.0107635, 0.232757, 0.248968};
  sigma_s["MOX-4.3%%"] = std::array<FP_PRECISION, num_groups * num_groups>{0.128876, 0.041413, 8.229E-6, 5.0405E-9, 0.0, 0.0, 0.0,
                                                                     0.0, 0.325452, 0.0016395, 1.5982E-9, 0.0, 0.0, 0.0,
                                                                     0.0, 0.0, 0.453188, 0.0026142, 0.0, 0.0, 0.0,
                                                                     0.0, 0.0, 0.0, 0.457173, 0.0055394, 0.0, 0.0,
                                                                     0.0, 0.0, 0.0, 1.6046E-4, 0.276814, 0.0093127, 9.1656E-9,
                                                                     0.0, 0.0, 0.0, 0.0, 0.0020051, 0.252962, 0.01485,
                                                                     0.0, 0.0, 0.0, 0.0, 0.0, 0.0084948, 0.265007};
  chi["MOX-4.3%%"] = std::array<FP_PRECISION, num_groups>{0.58791, 0.41176,
                                                    3.3906E-4, 1.1761E-7, 0.0, 0.0, 0.0};
  sigma_t["MOX-4.3%%"] = std::array<FP_PRECISION, num_groups>{0.178731, 0.330849,
                                                        0.483772, 0.566922, 0.426227, 0.678997, 0.68285};

  /* Define MOX-7% cross-sections */
  sigma_a["MOX-7%%"] = std::array<FP_PRECISION, num_groups>{0.0090657, 0.0042967,
                                                      0.032881, 0.12203, 0.18298, 0.56846, 0.58521};
  nu_sigma_f["MOX-7%%"] = std::array<FP_PRECISION, num_groups>{0.02381395,
                                                         0.003858689, 0.024134, 0.09436622, 0.04576988, 0.9281814, 1.0432};
  sigma_f["MOX-7%%"] = std::array<FP_PRECISION, num_groups>{0.00825446, 0.00132565,
                                                      0.00842156, 0.032873, 0.0159636, 0.323794, 0.362803};
  sigma_s["MOX-7%%"] = std::array<FP_PRECISION, num_groups * num_groups>{0.130457, 0.041792, 8.5105E-6, 5.1329E-9, 0.0, 0.0, 0.0,
                                                                   0.0, 0.328428, 0.0016436, 2.2017E-9, 0.0, 0.0, 0.0,
                                                                   0.0, 0.0, 0.458371, 0.0025331, 0.0, 0.0, 0.0,
                                                                   0.0, 0.0, 0.0, 0.463709, 0.0054766, 0.0, 0.0,
                                                                   0.0, 0.0, 0.0, 1.7619E-4, 0.282313, 0.0087289, 9.0016E-9,
                                                                   0.0, 0.0, 0.0, 0.0, 0.002276, 0.249751, 0.013114,
                                                                   0.0, 0.0, 0.0, 0.0, 0.0, 0.0088645, 0.259529};
  chi["MOX-7%%"] = std::array<FP_PRECISION, num_groups>{0.58791, 0.41176, 3.3906E-4,
                                                  1.1761E-7, 0.0, 0.0, 0.0};
  sigma_t["MOX-7%%"] = std::array<FP_PRECISION, num_groups>{0.181323, 0.334368,
                                                      0.493785, 0.591216, 0.474198, 0.833601, 0.853603};

  /* Define MOX-8.7% cross-sections */
  sigma_a["MOX-8.7%%"] = std::array<FP_PRECISION, num_groups>{0.0094862, 0.0046556,
                                                        0.03624, 0.13272, 0.2084, 0.6587, 0.69017};
  nu_sigma_f["MOX-8.7%%"] = std::array<FP_PRECISION, num_groups>{0.025186,
                                                           0.004739509, 0.02947805, 0.11225, 0.05530301, 1.074999, 1.239298};
  sigma_f["MOX-8.7%%"] = std::array<FP_PRECISION, num_groups>{0.00867209,
                                                        0.00162426, 0.0102716, 0.0390447, 0.0192576, 0.374888, 0.430599};
  sigma_s["MOX-8.7%%"] = std::array<FP_PRECISION, num_groups * num_groups>{0.131504, 0.042046, 8.6972E-6, 5.1938E-9, 0.0, 0.0, 0.0,
                                                                     0.0, 0.330403, 0.0016463, 2.6006E-9, 0.0, 0.0, 0.0,
                                                                     0.0, 0.0, 0.461792, 0.0024749, 0.0, 0.0, 0.0,
                                                                     0.0, 0.0, 0.0, 0.468021, 0.005433, 0.0, 0.0,
                                                                     0.0, 0.0, 0.0, 1.8597E-4, 0.285771, 0.0083973, 8.928E-9,
                                                                     0.0, 0.0, 0.0, 0.0, 0.0023916, 0.247614, 0.012322,
                                                                     0.0, 0.0, 0.0, 0.0, 0.0, 0.0089681, 0.256093};
  chi["MOX-8.7%%"] = std::array<FP_PRECISION, num_groups>{0.58791, 0.41176,
                                                    3.3906E-4, 1.1761E-7, 0.0, 0.0, 0.0};
  sigma_t["MOX-8.7%%"] = std::array<FP_PRECISION, num_groups>{0.183045, 0.336705,
                                                        0.500507, 0.606174, 0.502754, 0.921028, 0.955231};

  /* Define fission chamber cross-sections */
  sigma_a["Fission Chamber"] = std::array<FP_PRECISION, num_groups>{5.1132E-4,
                                                              7.5813E-5, 3.1643E-4, 0.0011675, 0.0033977, 0.0091886, 0.023244};
  nu_sigma_f["Fission Chamber"] = std::array<FP_PRECISION, num_groups>{1.323401E-8,
                                                                 1.4345E-8, 1.128599E-6, 1.276299E-5, 3.538502E-7, 1.740099E-6,
                                                                 5.063302E-6};
  sigma_f["Fission Chamber"] = std::array<FP_PRECISION, num_groups>{4.79002E-9,
                                                              5.82564E-9, 4.63719E-7, 5.24406E-6, 1.4539E-7, 7.14972E-7, 2.08041E-6};
  sigma_s["Fission Chamber"] = std::array<FP_PRECISION, num_groups * num_groups>{0.0661659, 0.05907, 2.8334E-4, 1.4622E-6, 2.0642E-8, 0.0, 0.0,
                                                                           0.0, 0.240377, 0.052435, 2.499E-4, 1.9239E-5, 2.9875E-6, 4.214E-7,
                                                                           0.0, 0.0, 0.183425, 0.092288, 0.0069365, 0.001079, 2.0543E-4,
                                                                           0.0, 0.0, 0.0, 0.0790769, 0.16999, 0.02586, 0.0049256,
                                                                           0.0, 0.0, 0.0, 3.734E-5, 0.099757, 0.20679, 0.024478,
                                                                           0.0, 0.0, 0.0, 0.0, 9.1742E-4, 0.316774, 0.23876,
                                                                           0.0, 0.0, 0.0, 0.0, 0.0, 0.049793, 1.0991};
  chi["Fission Chamber"] = std::array<FP_PRECISION, num_groups>{0.58791, 0.41176,
                                                          3.3906E-4, 1.1761E-7, 0.0, 0.0, 0.0};
  sigma_t["Fission Chamber"] = std::array<FP_PRECISION, num_groups>{0.126032,
                                                              0.29316, 0.28425, 0.28102, 0.33446, 0.56564, 1.17214};

  /* Define guide tube cross-sections */
  sigma_a["Guide Tube"] = std::array<FP_PRECISION, num_groups>{5.1132E-4, 7.5801E-5,
                                                         3.1572E-4, 0.0011582, 0.0033975, 0.0091878, 0.023242};
  nu_sigma_f["Guide Tube"] = std::array<FP_PRECISION, num_groups>{0, 0, 0, 0, 0,
                                                            0, 0};
  sigma_f["Guide Tube"] = std::array<FP_PRECISION, num_groups>{0, 0, 0, 0, 0, 0, 0};
  sigma_s["Guide Tube"] = std::array<FP_PRECISION, num_groups * num_groups>{0.0661659, 0.05907, 2.8334E-4, 1.4622E-6, 2.0642E-8, 0.0, 0.0,
                                                                      0.0, 0.240377, 0.052435, 2.499E-4, 1.9239E-5, 2.9875E-6, 4.214E-7,
                                                                      0.0, 0.0, 0.183297, 0.092397, 0.0069446, 0.0010803, 2.0567E-4,
                                                                      0.0, 0.0, 0.0, 0.0788511, 0.17014, 0.025881, 0.0049297,
                                                                      0.0, 0.0, 0.0, 3.7333E-5, 0.0997372, 0.20679, 0.024478,
                                                                      0.0, 0.0, 0.0, 0.0, 9.1726E-4, 0.316765, 0.23877,
                                                                      0.0, 0.0, 0.0, 0.0, 0.0, 0.049792, 1.09912};
  chi["Guide Tube"] = std::array<FP_PRECISION, num_groups>{0, 0, 0, 0, 0, 0, 0};
  sigma_t["Guide Tube"] = std::array<FP_PRECISION, num_groups>{0.126032, 0.29316,
                                                         0.28424, 0.28096, 0.33444, 0.56564, 1.17215};

  /* Create materials */
  log_printf(NORMAL, "Creating materials...");
  std::map<std::string, Material *> materials;
  int number_groups = 7;
  if (opts.option_exist("-groups"))
    number_groups = from_string<int>(opts.option_value("-groups", 0));

  int id_num = 0;

  for (auto it = sigma_t.begin(); it != sigma_t.end(); it++)
  {

    std::string name = it->first;
    materials[name] = new Material(id_num, name.c_str());
    materials[name]->setNumEnergyGroups(number_groups);
    id_num++;

    auto data = expand_vector(sigma_f[name].data(), number_groups);
    materials[name]->setSigmaF(data.data(), number_groups);
    data = expand_vector(nu_sigma_f[name].data(), number_groups);
    materials[name]->setNuSigmaF(data.data(), number_groups);
    data = expand_matrix(sigma_s[name].data(), number_groups);
    materials[name]->setSigmaS(data.data(), number_groups * number_groups);
    data = expand_vector(chi[name].data(), number_groups);
    materials[name]->setChi(data.data(), number_groups);
    data = expand_vector(sigma_t[name].data(), number_groups);
    materials[name]->setSigmaT(data.data(), number_groups);

    // materials[name]->alignData();
  }

  log_printf(NORMAL, "Number of assembles: %d x %d", nx, ny);

  /* Create surfaces */
  XPlane xmin(-10.71 * nx);
  XPlane xmax(10.71 * nx);
  YPlane ymin(-10.71 * ny);
  YPlane ymax(10.71 * ny);

#ifdef ONLYVACUUMBC
  log_printf(HEADER, "Only vacuum boundary condition is supported");
  if (bc != "vacuum")
  {
    log_printf(ERROR, "Only vacuum boundary condition is supported");
  }
#endif

  if (bc == "vacuum")
  {
    xmin.setBoundaryType(VACUUM);
    xmax.setBoundaryType(VACUUM);
    ymin.setBoundaryType(VACUUM);
    ymax.setBoundaryType(VACUUM);
  }
  else if (bc == "reflective")
  {
    xmin.setBoundaryType(REFLECTIVE);
    xmax.setBoundaryType(REFLECTIVE);
    ymin.setBoundaryType(REFLECTIVE);
    ymax.setBoundaryType(REFLECTIVE);
  }
  else
  {
    log_printf(ERROR, "Unsupported boundary condition type");
  }

  /* Create z-cylinders for the fuel as well as to discretize the moderator
   * into rings */
  ZCylinder fuel_radius(0.0, 0.0, 0.54);
  ZCylinder moderator_inner_radius(0.0, 0.0, 0.58);
  ZCylinder moderator_outer_radius(0.0, 0.0, 0.62);

  /* Create cells and universes */
  log_printf(NORMAL, "Creating cells...");

  /* Moderator rings */
  Cell *moderator = new Cell();
  moderator->setFill(materials["Water"]);
  moderator->addSurface(+1, &fuel_radius);
  moderator->setNumRings(1);
  moderator->setNumSectors(8);

  /* UO2 pin cell */
  Cell *uo2_cell = new Cell(3, "uo2");
  uo2_cell->setNumRings(4);
  uo2_cell->setNumSectors(8);
  uo2_cell->setFill(materials["UO2"]);
  uo2_cell->addSurface(-1, &fuel_radius);

  Universe *uo2 = new Universe();
  uo2->addCell(uo2_cell);
  uo2->addCell(moderator);

  /* 4.3% MOX pin cell */
  Cell *mox43_cell = new Cell(4, "mox43");
  mox43_cell->setNumRings(4);
  mox43_cell->setNumSectors(8);
  mox43_cell->setFill(materials["MOX-4.3%%"]);
  mox43_cell->addSurface(-1, &fuel_radius);

  Universe *mox43 = new Universe();
  mox43->addCell(mox43_cell);
  mox43->addCell(moderator);

  /* 7% MOX pin cell */
  Cell *mox7_cell = new Cell(5, "mox7");
  mox7_cell->setNumRings(4);
  mox7_cell->setNumSectors(8);
  mox7_cell->setFill(materials["MOX-7%%"]);
  mox7_cell->addSurface(-1, &fuel_radius);

  Universe *mox7 = new Universe();
  mox7->addCell(mox7_cell);
  mox7->addCell(moderator);

  /* 8.7% MOX pin cell */
  Cell *mox87_cell = new Cell(6, "mox87");
  mox87_cell->setNumRings(4);
  mox87_cell->setNumSectors(8);
  mox87_cell->setFill(materials["MOX-8.7%%"]);
  mox87_cell->addSurface(-1, &fuel_radius);

  Universe *mox87 = new Universe();
  mox87->addCell(mox87_cell);
  mox87->addCell(moderator);

  /* Fission chamber pin cell */
  Cell *fission_chamber_cell = new Cell(7, "fc");
  fission_chamber_cell->setNumRings(4);
  fission_chamber_cell->setNumSectors(8);
  fission_chamber_cell->setFill(materials["Fission Chamber"]);
  fission_chamber_cell->addSurface(-1, &fuel_radius);

  Universe *fission_chamber = new Universe();
  fission_chamber->addCell(fission_chamber_cell);
  fission_chamber->addCell(moderator);

  /* Guide tube pin cell */
  Cell *guide_tube_cell = new Cell(8, "gtc");
  guide_tube_cell->setNumRings(4);
  guide_tube_cell->setNumSectors(8);
  guide_tube_cell->setFill(materials["Guide Tube"]);
  guide_tube_cell->addSurface(-1, &fuel_radius);

  Universe *guide_tube = new Universe();
  guide_tube->addCell(guide_tube_cell);
  guide_tube->addCell(moderator);

  /* Reflector */
  Cell *reflector_cell = new Cell(9, "rc");
  reflector_cell->setFill(materials["Water"]);

  Universe *reflector = new Universe();
  reflector->addCell(reflector_cell);

  /* Cells */
  Cell *assembly1_cell = new Cell(10, "ac1");

  Universe *assembly1 = new Universe();

  assembly1->addCell(assembly1_cell);

  /* Root Cell* */
  Cell *root_cell = new Cell(16, "root");
  root_cell->addSurface(+1, &xmin);
  root_cell->addSurface(-1, &xmax);
  root_cell->addSurface(+1, &ymin);
  root_cell->addSurface(-1, &ymax);

  Universe *root_universe = new Universe();
  root_universe->addCell(root_cell);

  /* Create lattices */
  log_printf(NORMAL, "Creating lattices...");

  /* Top left, bottom right 17 x 17 assemblies */
  Lattice *assembly1_lattice = new Lattice();
  assembly1_lattice->setWidth(1.26, 1.26);
  Universe *matrix1[17 * 17 * axial_refines];
  {
    int mold[17 * 17] = {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
                         1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
                         1, 1, 1, 1, 1, 2, 1, 1, 2, 1, 1, 2, 1, 1, 1, 1, 1,
                         1, 1, 1, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 1, 1, 1,
                         1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
                         1, 1, 2, 1, 1, 2, 1, 1, 2, 1, 1, 2, 1, 1, 2, 1, 1,
                         1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
                         1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
                         1, 1, 2, 1, 1, 2, 1, 1, 3, 1, 1, 2, 1, 1, 2, 1, 1,
                         1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
                         1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
                         1, 1, 2, 1, 1, 2, 1, 1, 2, 1, 1, 2, 1, 1, 2, 1, 1,
                         1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
                         1, 1, 1, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 1, 1, 1,
                         1, 1, 1, 1, 1, 2, 1, 1, 2, 1, 1, 2, 1, 1, 1, 1, 1,
                         1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
                         1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1};

    std::map<int, Universe *> names = {{1, uo2}, {2, guide_tube}, {3, fission_chamber}};
    for (int z = 0; z < axial_refines; z++)
      for (int n = 0; n < 17 * 17; n++)
        matrix1[z * 17 * 17 + n] = names[mold[n]];

    assembly1_lattice->setUniverses(axial_refines, 17, 17, matrix1);
  }
  assembly1_cell->setFill(assembly1_lattice);

  /* 3 x 3 x 9 core to represent two bundles and water */
  Lattice *full_geometry = new Lattice();
  full_geometry->setWidth(21.42, 21.42);

  std::vector<Universe *> universes(nx * ny, assembly1);
  full_geometry->setUniverses(1, ny, nx, universes.data());

  /* Fill root cell with lattice */
  root_cell->setFill(full_geometry);

  /* Create CMFD mesh */
  log_printf(NORMAL, "Creating CMFD mesh...");

  /* Create the geometry */
  log_printf(NORMAL, "Creating geometry...");
  Geometry geometry;
  geometry.setRootUniverse(root_universe);
  geometry.setNumDomainModules(1, 1, 1);
  geometry.initializeFlatSourceRegions();

  /* Generate tracks */
  log_printf(NORMAL, "Initializing the track generator...");
  Quadrature *quad = new EqualAnglePolarQuad();
  quad->setNumPolarAngles(num_polar);
  quad->setNumAzimAngles(num_azim);
  TrackGenerator track_generator(&geometry, num_azim, azim_spacing);
  track_generator.setNumThreads(num_threads);
  track_generator.setQuadrature(quad);
  track_generator.generateTracks();

  /* Run simulation */
  if (assum == "FSR")
  {
    /* Run simulation */
    if (algo == "cp")
    {
      MOC2DSolverCP solver(&track_generator, is_padding);
      solver.setNumThreads(num_threads);
      solver.setConvergenceThreshold(tolerance);
      solver.computeEigenvalue(max_iters);
      solver.printTimerReport();
      solver.printOptiReport();
    }
    // Migration to GPU -- yuhuan -- start
    // else if (algo == "cp-gpu")
    // {
    //   GPUMOC2DSolverCP solver(&track_generator, is_padding);
    //   solver.setNumThreads(num_threads);
    //   solver.setConvergenceThreshold(tolerance);
    //   solver.computeEigenvalue(max_iters);
    //   solver.printTimerReport();
    //   solver.printOptiReport();
    // }
    // Migration to GPU -- yuhuan -- end
    else if (algo == "rtba")
    {
      MOC2DSolverRTBA solver(&track_generator, is_padding);
      solver.setNumThreads(num_threads);
      solver.setConvergenceThreshold(tolerance);
      solver.computeEigenvalue(max_iters);
      solver.printTimerReport();
      solver.printOptiReport();
    }
    else if (algo == "atomic")
    {
      MOC2DSolverAtomic solver(&track_generator, is_padding);
      solver.setNumThreads(num_threads);
      solver.setConvergenceThreshold(tolerance);
      solver.computeEigenvalue(max_iters);
      solver.printTimerReport();
      solver.printOptiReport();
    }
    // Migration to GPU -- yuhuan -- start , atomic-gpu-persistent, atomic-gpu-maxthread, atomic-gpu-polargroup
    // else if (algo == "atomic-gpu-persistent")
    // {
    //   GPUMOC2DSolverAtomic solver(&track_generator, is_padding, moc2dcpu::KernelPersistentShedule);
    //   solver.setNumThreads(num_threads);
    //   solver.setConvergenceThreshold(tolerance);
    //   solver.computeEigenvalue(max_iters);
    //   solver.printTimerReport();
    //   solver.printOptiReport();
    // }
    // else if (algo == "atomic-gpu-maxthread")
    // {
    //   GPUMOC2DSolverAtomic solver(&track_generator, is_padding, moc2dcpu::KernelMaxThreadsPerBlock);
    //   solver.setNumThreads(num_threads);
    //   solver.setConvergenceThreshold(tolerance);
    //   solver.computeEigenvalue(max_iters);
    //   solver.printTimerReport();
    //   solver.printOptiReport();
    // }
    // else if (algo == "atomic-gpu-polargroup")
    // {
    //   GPUMOC2DSolverAtomic solver(&track_generator, is_padding, moc2dcpu::KernelPolarGroupThread);
    //   solver.setNumThreads(num_threads);
    //   solver.setConvergenceThreshold(tolerance);
    //   solver.computeEigenvalue(max_iters);
    //   solver.printTimerReport();
    //   solver.printOptiReport();
    // }
    // Migration to GPU -- yuhuan -- end
    else if (algo == "tls")
    {
      MOC2DSolverTLS solver(&track_generator, is_padding);
      solver.setNumThreads(num_threads);
      solver.setConvergenceThreshold(tolerance);
      solver.computeEigenvalue(max_iters);
      solver.printTimerReport();
      solver.printOptiReport();
    }
    else if (algo == "racefree")
    {
      MOC2DSolverRaceFree solver(&track_generator, is_padding);
      solver.setNumThreads(num_threads);
      solver.setConvergenceThreshold(tolerance);
      solver.computeEigenvalue(max_iters);
      solver.printTimerReport();
      solver.printOptiReport();
    }
    else if (algo == "openmoc")
    {
      CPUSolver solver(&track_generator);
      solver.setNumThreads(num_threads);
      solver.setConvergenceThreshold(tolerance);
      solver.computeEigenvalue(max_iters);
      solver.printTimerReport();
    }
    else
      openmoc::log_printf(openmoc::ERROR, "Unknown solver type");
  }
  else if (assum == "LSR")
  {
    /* Run simulation */
    if (algo == "cp")
    {
      MOC2DLSSolverCP solver(&track_generator, is_padding);
      solver.setNumThreads(num_threads);
      solver.setConvergenceThreshold(tolerance);
      solver.computeEigenvalue(max_iters);
      solver.printTimerReport();
      solver.printOptiReport();
    }
    else if (algo == "cp-report")
    {
      MOC2DLSSolverCP solver(&track_generator, is_padding);
      solver.setNumThreads(num_threads);
      solver.setConvergenceThreshold(tolerance);
      solver.initialize();
    }
    else if (algo == "rtba")
    {
      MOC2DLSSolverRTBA solver(&track_generator, is_padding);
      solver.setNumThreads(num_threads);
      solver.setConvergenceThreshold(tolerance);
      solver.computeEigenvalue(max_iters);
      solver.printTimerReport();
      solver.printOptiReport();
    }
    else if (algo == "atomic")
    {
      MOC2DLSSolverAtomic solver(&track_generator, is_padding);
      solver.setNumThreads(num_threads);
      solver.setConvergenceThreshold(tolerance);
      solver.computeEigenvalue(max_iters);
      solver.printTimerReport();
      solver.printOptiReport();
    }
    else if (algo == "tls")
    {
      MOC2DLSSolverTLS solver(&track_generator, is_padding);
      solver.setNumThreads(num_threads);
      solver.setConvergenceThreshold(tolerance);
      solver.computeEigenvalue(max_iters);
      solver.printTimerReport();
      solver.printOptiReport();
    }
    else if (algo == "racefree")
    {
      MOC2DLSSolverRaceFree solver(&track_generator, is_padding);
      solver.setNumThreads(num_threads);
      solver.setConvergenceThreshold(tolerance);
      solver.computeEigenvalue(max_iters);
      solver.printTimerReport();
      solver.printOptiReport();
    }
    else if (algo == "openmoc")
    {
      CPULSSolver solver(&track_generator);
      solver.setNumThreads(num_threads);
      solver.setConvergenceThreshold(tolerance);
      solver.computeEigenvalue(max_iters);
      solver.printTimerReport();
    }
    else
      openmoc::log_printf(openmoc::ERROR, "Unknown solver type");
  }
  else
    openmoc::log_printf(openmoc::ERROR, "Unknown assumption type");

  log_printf(TITLE, "Finished");
  return 0;
}
