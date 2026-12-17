#ifndef BOUNDARY_TYPE_H_
#define BOUNDARY_TYPE_H_

namespace openmoc {

/**
 * @enum boundaryType
 * @brief The types of boundary conditions supported by OpenMOC for Surfaces.
 */
enum boundaryType {
  /** A vacuum boundary condition */
  VACUUM,

  /** A reflective boundary condition */
  REFLECTIVE,

  /** A periodic boundary condition */
  PERIODIC,

  /* Boundary between two domains (only in domain-decomposed geometry) */
  INTERFACE,

  /** No boundary type (typically an interface between flat source regions) */
  BOUNDARY_NONE
};

} /* namespace openmoc */

#endif /* BOUNDARY_TYPE_H_ */
