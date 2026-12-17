#ifndef MOCTLS_TRACK_H
 #define MOCTLS_TRACK_H
 
 #include <stdbool.h>
 #include <stdint.h>
 #include <openmoc/Point.h>
 
 namespace moctls
 {
 
   /**
    * @struct dev_segment
    * @brief A dev_segment represents a line segment within a single flat source
    *        region along a track.
    * @details The dev_segment is intended for use on the GPU.
    */
 
   struct segment_3D
   {
     segment_3D() = default;
     template <typename T>
     segment_3D(T &&seg)
     {
       _track_idx = seg._track_idx;
       _region_id = seg._region_id;
       _length = seg._length;
       polar = seg.polar;
     }
     /** The length of the segment (cm) */
     FP_PRECISION _length{0};
 
     /** The ID of the track */
     long _track_idx{0};
 
     /** The ID for flat source region in which this segment resides */
     unsigned _region_id{0};
 
     short polar{-1};
   };
 
   struct segment_2D
   {
     segment_2D()
     {
       _region_id = 0;
     }
     template <typename T>
     segment_2D(T &&seg)
     {
       _region_id = seg._region_id;
       _length = seg._length;
     }
     /** The length of the segment (cm) */
     FP_PRECISION _length;
 
     /** The ID for flat source region in which this segment resides */
     unsigned _region_id;
   };
   struct segment_3D_linear : public segment_3D
   {
     segment_3D_linear() = default;
     template <typename T>
     segment_3D_linear(T &&seg) : segment_3D(seg)
     {
       _starting_position[0] = seg._starting_position[0];
       _starting_position[1] = seg._starting_position[1];
       _starting_position[2] = seg._starting_position[2];
     }
     /** The starting point of the segment relative to the FSR centroid */
     FP_PRECISION _starting_position[3];
   };
 
   struct segment_2D_linear : public segment_2D
   {
     segment_2D_linear() = default;
     template <typename T>
     segment_2D_linear(T &&seg) : segment_2D(seg)
     {
       _starting_position[0] = seg._starting_position[0];
       _starting_position[1] = seg._starting_position[1];
     }
     /** The starting point of the segment relative to the FSR centroid */
     FP_PRECISION _starting_position[2];
   };
   
   /**
    * @struct dev_track
    * @brief A dev_track represents a characteristic line across the geometry.
    * @details A dev_track has particular starting and ending points on the
    *          boundaries of the geometry and an azimuthal angle. The dev_track
    *          is intended for use on the GPU.
    */
 
   struct track_flat
   {
     /** The azimuthal angle index into the global 2D ragged array of Tracks */
     long _azim_index;
 
     long track_id;
 
     /** The number of segments making up this Track */
     long _num_segments;
 
     /** The Track's start point */
     // FP_PRECISION startX;
     FP_PRECISION length_2D;
     /** The azimuthal angle for the Track */
     FP_PRECISION inv_cos_phi;
 
     FP_PRECISION cos_phi;
     FP_PRECISION sin_phi;
 
     // /** The Track's start point */
     openmoc::Point _start;
   };
 }
 
 #endif // MT3KTRACK_H
 