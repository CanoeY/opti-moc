#ifndef SEGMENTATION_TYPE_H_
#define SEGMENTATION_TYPE_H_
namespace openmoc {

/**
 * @enum segmentationType
 * @brief The types of Track segmentation supported by OpenMOC.
 */
enum segmentationType {

  /** Explicit 2D segments (required for 2D simulations) */
  EXPLICIT_2D,

  /** Explicit 3D segments */
  EXPLICIT_3D,

  /** Axial on-the-fly 3D segment formation by 3D track */
  OTF_TRACKS,

  /** Axial on-the-fly 3D segment formation by z-stack */
  OTF_STACKS
};

} /* namespace openmoc */
#endif /* SEGMENTATION_TYPE_H_ */
