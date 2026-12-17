#ifndef MATERIAL_H_
#define MATERIAL_H_

#ifdef __cplusplus
#ifdef SWIG
#include "openmoc/Python.h"
#endif
#include "openmoc/constants.h"
#include "openmoc/log.h"
#include "openmoc/linalg.h"
#include <sstream>
#include <string.h>
#include <stdlib.h>
#include <math.h>
#include <cstdlib>
#endif
namespace openmoc {

#define MM_MALLOC(size,alignment) aligned_alloc(alignment, size)
#define MM_FREE(array) std::free(array)


int material_id();
void reset_material_id();
void maximize_material_id(int material_id);


/**
 * @class Material Material.h "src/Material.h"
 * @brief The Material class represents a unique material and its relevant
 *        nuclear data (i.e., multigroup cross-sections) for neutron transport.
 */
class Material {

private:

  /** A user-defined ID for each Material created */
  int _id;

  /** A user-defined name for the Material */
  char* _name;

  /** The volume / area of the Material computed from overlapping segments */
  double _volume;

  /** The total number of instances of this Material in the Geometry */
  int _num_instances;

  /** The number of energy groups */
  int _num_groups;

  /** An array of the total cross-sections for each energy group */
  FP_PRECISION* _sigma_t;

  /** Max total cross section */
  FP_PRECISION _max_sigma_t;

  /** A 2D array of the scattering cross-section matrix from/into each group */
  FP_PRECISION* _sigma_s;

  /** An array of the absorption cross-sections for each energy group */
  FP_PRECISION* _sigma_a;

  /** An array of the fission cross-sections for each energy group */
  FP_PRECISION* _sigma_f;

  /** An array of the fission cross-sections multiplied by nu \f$ \nu \f$
   *  for each energy group */
  FP_PRECISION* _nu_sigma_f;

  /** An array of the chi \f$ \chi \f$ values for each energy group */
  FP_PRECISION* _chi;

  /** A 2D array of the fission matrix from/into each group */
  FP_PRECISION* _fiss_matrix;

  /** A boolean representing whether or not this Material contains a non-zero
   *  fission cross-section and is fissionable */
  bool _fissionable;

  /** A boolean to indicate whether or not the data has been
   * allocated to be vector aligned for SIMD instructions */
  bool _data_aligned;

  /** The number of vector widths needed to fit all energy groups */
  int _num_vector_groups;

public:
  Material(int id=0, const char* name="");
  virtual ~Material();

  int getId() const;
  char* getName() const;
  double getVolume();
  int getNumInstances();
  int getNumEnergyGroups() const;
  FP_PRECISION* getSigmaT();
  FP_PRECISION getMaxSigmaT();
  FP_PRECISION* getSigmaS();
  FP_PRECISION* getSigmaA();
  FP_PRECISION* getSigmaF();
  FP_PRECISION* getNuSigmaF();
  FP_PRECISION* getChi();
  FP_PRECISION* getFissionMatrix();
  FP_PRECISION getSigmaTByGroup(int group);
  FP_PRECISION getSigmaSByGroup(int origin, int destination);
  FP_PRECISION getSigmaAByGroup(int group);
  FP_PRECISION getSigmaFByGroup(int group);
  FP_PRECISION getNuSigmaFByGroup(int group);
  FP_PRECISION getChiByGroup(int group);
  FP_PRECISION getFissionMatrixByGroup(int origin, int destination);
  bool isFissionable();
  bool isDataAligned();
  int getNumVectorGroups();

  void setName(const char* name);
  void setVolume(double volume);
  void incrementVolume(double volume);
  void setNumInstances(int num_instances);
  void incrementNumInstances();
  void setNumEnergyGroups(const int num_groups);

  void setSigmaT(FP_PRECISION* xs, int num_groups);
  void setSigmaS(FP_PRECISION* xs, int num_groups);
  void setSigmaF(FP_PRECISION* xs, int num_groups);
  void setNuSigmaF(FP_PRECISION* xs, int num_groups);
  void setChi(FP_PRECISION* xs, int num_groups);

  void setSigmaTByGroup(FP_PRECISION xs, int group);
  void setSigmaFByGroup(FP_PRECISION xs, int group);
  void setNuSigmaFByGroup(FP_PRECISION xs, int group);
  void setSigmaSByGroup(FP_PRECISION xs, int origin, int destination);
  void setChiByGroup(FP_PRECISION xs, int group);
  void setSigmaAByGroup(FP_PRECISION xs, int group);

  void buildFissionMatrix();
  void transposeProductionMatrices();
  void alignData();
  Material* clone();

  std::string toString();
  void printString();
};


} /* namespace openmoc */
#endif /* MATERIAL_H_ */
