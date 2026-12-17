#ifndef MOC2DCPU_TRACKINFO_H
#define MOC2DCPU_TRACKINFO_H

#include <openmoc/Point.h>

namespace moc2dcpu
{
    struct segment_3D {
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

        /** The length of the segment (cm) */
        unsigned slotIndex{std::numeric_limits<unsigned>::max()};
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

    struct segment_3D_CMFD : public segment_3D
    {
        segment_3D_CMFD()
        {
            _cmfd_surface_fwd = -1;
            _cmfd_surface_bwd = -1;
            _cmfd_cell = -1;
        }
        template <typename T>
        segment_3D_CMFD(T &&seg) : segment_3D(seg)
        {
            _cmfd_surface_fwd = seg._cmfd_surface_fwd;
            _cmfd_surface_bwd = seg._cmfd_surface_bwd;
            _cmfd_cell = seg._cmfd_cell;
        }
        /** The ID for the mesh surface crossed by the Track end point */
        int16_t _cmfd_surface_fwd;

        /** The ID for the mesh surface crossed by the Track start point */
        int16_t _cmfd_surface_bwd;

        /** The ID for the mesh cell crossed by the Track */
        int32_t _cmfd_cell;
    };

    struct segment_2D_CMFD : public segment_2D
    {
        segment_2D_CMFD()
        {
            _cmfd_surface_fwd = -1;
            _cmfd_surface_bwd = -1;
            _cmfd_cell = -1;
        }
        template <typename T>
        segment_2D_CMFD(T &&seg) : segment_2D(seg)
        {
            _cmfd_surface_fwd = seg._cmfd_surface_fwd;
            _cmfd_surface_bwd = seg._cmfd_surface_bwd;
            _cmfd_cell = seg._cmfd_cell;
        }
        /** The ID for the mesh surface crossed by the Track end point */
        int16_t _cmfd_surface_fwd;

        /** The ID for the mesh surface crossed by the Track start point */
        int16_t _cmfd_surface_bwd;

        /** The ID for the mesh cell crossed by the Track */
        int32_t _cmfd_cell;
    };

    struct segment_3D_CMFD_linear : public segment_3D_CMFD
    {
        segment_3D_CMFD_linear() = default;

        segment_3D_CMFD_linear(const segment_3D_CMFD &seg) : segment_3D_CMFD(seg)
        {
        }
        segment_3D_CMFD_linear(const segment_3D_linear &seg)
        {
            _track_idx = seg._track_idx;
            _region_id = seg._region_id;
            _length = seg._length;
            polar = seg.polar;
            _starting_position[0] = seg._starting_position[0];
            _starting_position[1] = seg._starting_position[1];
            _starting_position[2] = seg._starting_position[2];
        }
        segment_3D_CMFD_linear(const segment_3D &seg)
        {
            _track_idx = seg._track_idx;
            _region_id = seg._region_id;
            _length = seg._length;
            polar = seg.polar;
        }
        /** The starting point of the segment relative to the FSR centroid */
        FP_PRECISION _starting_position[3];
    };

    struct segment_2D_CMFD_linear : public segment_2D_CMFD
    {
        segment_2D_CMFD_linear() = default;

        segment_2D_CMFD_linear(const segment_2D_CMFD &seg) : segment_2D_CMFD(seg)
        {
        }
        segment_2D_CMFD_linear(const segment_2D_linear &seg)
        {
            _region_id = seg._region_id;
            _length = seg._length;
            _starting_position[0] = seg._starting_position[0];
            _starting_position[1] = seg._starting_position[1];
        }
        segment_2D_CMFD_linear(const segment_2D &seg)
        {
            _region_id = seg._region_id;
            _length = seg._length;
        }
        /** The starting point of the segment relative to the FSR centroid */
        FP_PRECISION _starting_position[2];
    };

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

    struct first_track_3D
    {
        FP_PRECISION cos_theta;
        FP_PRECISION sin_theta;
        FP_PRECISION inv_cos_theta;
        FP_PRECISION inv_sin_theta;
        FP_PRECISION startX;
        FP_PRECISION startZ;

        long _uid;
        long num_z_stack;

        unsigned _track_next_fwd[3];
        unsigned _track_next_bwd[3];

        int _domain_fwd[3];
        int _domain_bwd[3];

        short split_fwd[2];
        short split_bwd[2];

        /** Booleans to indicate wheter the reflective Tracks in the forward and
         *  and backward direction enter into Tracks pointed in the forward
         *  direction. */
        bool _next_fwd_fwd[3];
        bool _next_bwd_fwd[3];

        int8_t inc_ref_fwd[2];
        int8_t inc_ref_bwd[2];

        int8_t _bc_fwd[3];
        int8_t _bc_bwd[3];
    };

    // MID
    constexpr int SF_Z_MIN = 0;
    constexpr int SF_Z_MAX = 1;

    constexpr int SF_X_MIN = 2;
    constexpr int SF_Y_MIN = 3;
    constexpr int SF_X_MAX = 4;
    constexpr int SF_Y_MAX = 5;
    constexpr int SF_X_MIN_Y_MIN = 6;
    constexpr int SF_X_MAX_Y_MIN = 7;
    constexpr int SF_X_MIN_Y_MAX = 8;
    constexpr int SF_X_MAX_Y_MAX = 9;

    // Z_MIN
    constexpr int SF_X_MIN_Z_MIN = 10;
    constexpr int SF_Y_MIN_Z_MIN = 11;
    constexpr int SF_X_MAX_Z_MIN = 12;
    constexpr int SF_Y_MAX_Z_MIN = 13;
    constexpr int SF_X_MIN_Y_MIN_Z_MIN = 14;
    constexpr int SF_X_MAX_Y_MIN_Z_MIN = 15;
    constexpr int SF_X_MIN_Y_MAX_Z_MIN = 16;
    constexpr int SF_X_MAX_Y_MAX_Z_MIN = 17;

    // Z_MAX
    constexpr int SF_X_MIN_Z_MAX = 18;
    constexpr int SF_Y_MIN_Z_MAX = 19;
    constexpr int SF_X_MAX_Z_MAX = 20;
    constexpr int SF_Y_MAX_Z_MAX = 21;
    constexpr int SF_X_MIN_Y_MIN_Z_MAX = 22;
    constexpr int SF_X_MAX_Y_MIN_Z_MAX = 23;
    constexpr int SF_X_MIN_Y_MAX_Z_MAX = 24;
    constexpr int SF_X_MAX_Y_MAX_Z_MAX = 25;

}

#endif // MOC2DCPU_TRACKINFO_H