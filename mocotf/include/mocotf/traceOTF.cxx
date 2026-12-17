#include "mocotf/traceOTF.h"

namespace mocotf
{
  template <typename track_flat, typename segment_2D_CMFD, typename first_track_3D>
  template <bool forward, bool hasCMFD, bool linear, typename Fun, typename PreFun, typename PostFun>
  inline __attribute__((always_inline)) void Trace_OTF<track_flat, segment_2D_CMFD, first_track_3D>::compute(int ext_id, Fun &&fun, PreFun prefun, PostFun postfun) const
  {
    if (linear)
      assert(_geometry->containsFSRCentroids());
    assert(_axial_mesh_index.size() == 2);
    if (hasCMFD)
      assert(_cmfd != nullptr);

    const int num_polar = _track_generator_3D->getNumPolar();
    int num_x = 0;
    int num_y = 0;
    if constexpr (hasCMFD)
    {
      num_x = _cmfd->getLocalNumX();
      num_y = _cmfd->getLocalNumY();
    }

    /* Loop over 2D segments */
    const int num_fsrs = _axial_mesh_index[1] - _axial_mesh_index[0] - 1;

    /* Extract indices of 3D tracks associated with the flattened track */
    const track_flat *flattened_track = &track_2ds[ext_id];

    const segment_2D_CMFD *segments_2D = _mt3k_segments[ext_id].data();
    auto &_FSRs_to_centroids = _geometry->getFSRsToCentroids();
    Point start;
    start.setX(flattened_track->_start.getX());
    start.setY(flattened_track->_start.getY());
    start.setZ(flattened_track->_start.getZ());
    FP_PRECISION cos_phi = flattened_track->cos_phi;
    FP_PRECISION sin_phi = flattened_track->sin_phi;
    FP_PRECISION start_dist_2D = forward ? 0 : flattened_track->length_2D;
    FP_PRECISION x_curr = forward ? start.getX() : start.getX() + flattened_track->length_2D * cos_phi;
    FP_PRECISION y_curr = forward ? start.getY() : start.getY() + flattened_track->length_2D * sin_phi;
    const openmoc::Quadrature *quad = _track_generator_3D->getQuadrature();

    FP_PRECISION inv_cos_phi = flattened_track->inv_cos_phi;
    for (int s = forward ? 0 : flattened_track->_num_segments - 1;
         forward ? (s < flattened_track->_num_segments) : (s > -1);
         forward ? s++ : s--)
    {
      /* Get segment length and extruded FSR */
      FP_PRECISION seg_length_2D = segments_2D[s]._length;
      if (!forward)
        start_dist_2D -= seg_length_2D;

      if (linear && !forward)
      {
        x_curr -= seg_length_2D * cos_phi;
        y_curr -= seg_length_2D * sin_phi;
      }

      prefun(segments_2D[s]);
      /* Loop over polar angles */
      for (int p = forward ? 0 : num_polar - 1;
           forward ? (p < num_polar) : (p > -1);
           forward ? p++ : p--)
      {

        // const FP_PRECISION &sin_theta = quad->getSinTheta(flattened_track->_azim_index, p);
        const FP_PRECISION &weight = quad->getWeightInline(flattened_track->_azim_index, p);

        /* Trace all segments in the z-stack */

        const first_track_3D *first = &first_tracks[ext_id * num_polar + p];
        FP_PRECISION z_spacing = _track_generator_3D->getZSpacing(flattened_track->_azim_index, p);

        int num_z_stack = first->num_z_stack;

        /* Create unit vector */
        FP_PRECISION cos_theta = first->cos_theta;
        FP_PRECISION sin_theta = first->sin_theta;
        FP_PRECISION tan_theta = sin_theta / cos_theta;
        FP_PRECISION track_spacing_3D = z_spacing / std::abs(cos_theta);
        /* Find 2D distance from 2D edge to start of track */

        const FP_PRECISION start_dist_2D0 = (first->startX - flattened_track->_start.getX()) * inv_cos_phi;

        FP_PRECISION first_start_z = first->startZ + (start_dist_2D - start_dist_2D0) / tan_theta;
        FP_PRECISION first_end_z = first_start_z + seg_length_2D / tan_theta;

        /* Extract the polar index and quadrature weight if a 3D track */
        /* Calculate the end z coordinate of the first track */

        /* Find the upper and lower z coordinates of the first track */
        FP_PRECISION first_track_lower_z = cos_theta > 0 ? first_start_z : first_end_z;
        FP_PRECISION first_track_upper_z = cos_theta > 0 ? first_end_z : first_start_z;

        /* Loop over all 3D FSRs in the Extruded FSR to find intersections */
        for (int z_iter = forward ? 0 : num_fsrs - 1;
             forward ? (z_iter < num_fsrs) : (z_iter > -1);
             forward ? z_iter++ : z_iter--)
        {

          /* If traveling in negative-z direction, loop through FSRs from top */
          int z_ind = cos_theta < 0 ? num_fsrs - z_iter - 1 : z_iter;

          /* Extract the FSR ID and Material ID of this 3D FSR */
          long fsr_id = segments_2D[s]._region_id + z_ind;

          /* Get boundaries of the current mesh cell */
          FP_PRECISION z_min = _axial_mesh.at(z_ind);
          FP_PRECISION z_max = _axial_mesh.at(z_ind + 1);

          FP_PRECISION z_min_c;
          FP_PRECISION z_max_c;
          int cmfd_cell;
          if constexpr (hasCMFD)
          {
            int z_ind_c = _axial_mesh_c_index.at(z_ind);
            z_min_c = _axial_mesh_c.at(z_ind_c);
            z_max_c = _axial_mesh_c.at(z_ind_c + 1);
            cmfd_cell = segments_2D[s]._cmfd_cell + z_ind_c * num_x * num_y;
          }

          /* Calculate the local x and y centroid of the Extruded FSR */
          FP_PRECISION fsr_x_start = 0;
          FP_PRECISION fsr_y_start = 0;
          FP_PRECISION z_cent = 0.0;
          if (linear)
          {
            auto *centroid = _FSRs_to_centroids[fsr_id];
            fsr_x_start = x_curr - centroid->getX();
            fsr_y_start = y_curr - centroid->getY();
            z_cent = centroid->getZ();
          }

          /* Calculate z-stack track indexes that cross the 3D FSR */
          int start_track = std::ceil((z_min - first_track_upper_z) / z_spacing);
          int start_full = std::ceil((z_min - first_track_lower_z) / z_spacing);
          int end_full = std::ceil((z_max - first_track_upper_z) / z_spacing);
          int end_track = std::ceil((z_max - first_track_lower_z) / z_spacing);

          /* Check track bounds */
          start_track = std::max(start_track, 0);
          end_track = std::min(end_track, num_z_stack);
          int min_lower = std::min(start_full, end_full);
          int min_upper = std::max(start_full, end_full);
          FP_PRECISION seg_len_3D0;
          if (end_full > start_full)
            seg_len_3D0 = seg_length_2D / sin_theta;
          else if (start_full > end_full)
            seg_len_3D0 = (z_max - z_min) / std::abs(cos_theta);

          // start_track, min_lower <= min_upper, end_track;
          // for (long i = start_track; i < end_track; i++)
          for (int i = forward ? start_track : end_track - 1;
               forward ? (i < end_track) : (i > start_track - 1);
               forward ? i++ : i--)
          {
            /* Calculate distance traveled in 3D FSR */
            FP_PRECISION seg_len_3D = seg_len_3D0;
            if (i < min_lower)
            {
              FP_PRECISION first_seg_len_3D = (first_track_upper_z - z_min) / std::abs(cos_theta);
              seg_len_3D = first_seg_len_3D + i * track_spacing_3D;
            }
            else if (i >= min_upper)
            {
              FP_PRECISION first_seg_len_3D = (z_max - first_track_lower_z) / std::abs(cos_theta);
              seg_len_3D = first_seg_len_3D - i * track_spacing_3D;
            }

            /* Initialize CMFD surfaces to 2D CMFD surfaces */
            long cmfd_sf_fwd;
            if constexpr (hasCMFD)
              cmfd_sf_fwd = forward ? segments_2D[s]._cmfd_surface_fwd : segments_2D[s]._cmfd_surface_bwd;
            FP_PRECISION _start_position[3];

            if (i < min_lower)
            {

              /* Get CMFD surface if necessary */
              FP_PRECISION lower_z = first_track_lower_z + i * z_spacing;
              FP_PRECISION upper_z = first_track_upper_z + i * z_spacing;
              FP_PRECISION dist_to_corner = std::abs((z_min - lower_z) / cos_theta);
              if constexpr (hasCMFD)
              {
                if (cos_theta > 0 && forward || cos_theta < 0 && !forward)
                {
                  /* Check max z boundary for crossing */
                  if (fabs(z_max_c - upper_z) < TINY_MOVE) // 可以注释掉
                  {
                    if (cmfd_sf_fwd != -1)
                      cmfd_sf_fwd += 8 * 2; // 上升到第三层
                    else
                      cmfd_sf_fwd = SF_Z_MAX;
                  }
                }
                else
                {
                  if (dist_to_corner > TINY_MOVE)
                  {
                    cmfd_sf_fwd = -1;
                  }
                  /* Check min z boundary for crossing */
                  if (fabs(z_min_c - z_min) < TINY_MOVE)
                  {
                    if (cmfd_sf_fwd != -1)
                      cmfd_sf_fwd += 8; // 下降到第一层
                    else
                      cmfd_sf_fwd = SF_Z_MIN; // 下降到Z面
                  }
                }
              }

              if (linear)
              {
                /* Calculate the entry point of the segment into the FSR */
                _start_position[0] = fsr_x_start;
                _start_position[1] = fsr_y_start;
                if (cos_theta > 0)
                {
                  FP_PRECISION partial_2D = dist_to_corner * sin_theta;
                  _start_position[0] += partial_2D * cos_phi;
                  _start_position[1] += partial_2D * sin_phi;
                  _start_position[2] = z_min - z_cent;
                }
                else
                {
                  _start_position[2] = upper_z - z_cent;
                }
              }
            }
            else if (i >= min_upper)
            {

              /* Get CMFD surface if necessary */
              FP_PRECISION lower_z = first_track_lower_z + i * z_spacing;
              FP_PRECISION upper_z = first_track_upper_z + i * z_spacing;
              FP_PRECISION dist_to_corner = (upper_z - z_max) / std::abs(cos_theta);
              // assert(dist_to_corner > -TINY_MOVE);
              if constexpr (hasCMFD)
              {
                if (cos_theta > 0 && forward || cos_theta < 0 && !forward)
                {
                  if (dist_to_corner > TINY_MOVE)
                  {
                    cmfd_sf_fwd = -1;
                  }

                  if (fabs(z_max_c - z_max) < TINY_MOVE)
                  {
                    if (cmfd_sf_fwd != -1)
                      cmfd_sf_fwd += 8 * 2; // 上升到第三层
                    else
                      cmfd_sf_fwd = SF_Z_MAX; // 上升到Z面
                  }
                }
                else
                {
                  if (fabs(z_min_c - lower_z) < TINY_MOVE)
                  {
                    if (cmfd_sf_fwd != -1)
                      cmfd_sf_fwd += 8; // 下降到第一层
                    else
                      cmfd_sf_fwd = SF_Z_MIN; // 下降到Z面
                  }
                }
              }

              if (linear)
              {

                /* Calculate the entry point of the segment into the FSR */
                _start_position[0] = fsr_x_start;
                _start_position[1] = fsr_y_start;
                if (!(cos_theta > 0))
                {
                  FP_PRECISION partial_2D = dist_to_corner * sin_theta;
                  _start_position[0] += partial_2D * cos_phi;
                  _start_position[1] += partial_2D * sin_phi;
                  _start_position[2] = z_max - z_cent;
                }
                else
                {
                  _start_position[2] = lower_z - z_cent;
                }
              }
            }
            else if (end_full > start_full) // 待在第二层
            {
              /* Get CMFD surfaces if necessary */
              FP_PRECISION start_z = first_start_z + i * z_spacing;
              FP_PRECISION end_z = first_end_z + i * z_spacing;

              if constexpr (hasCMFD)
              {
                if ((cos_theta < 0 && fabs(z_max_c - start_z) < TINY_MOVE && !forward) ||
                    (cos_theta > 0 && fabs(z_max_c - end_z) < TINY_MOVE && forward))
                {
                  if (cmfd_sf_fwd != -1)
                    cmfd_sf_fwd += 8 * 2; // 上升到第三层
                  else
                    cmfd_sf_fwd = SF_Z_MAX;
                }
                if ((cos_theta > 0 && fabs(z_min_c - start_z) < TINY_MOVE && !forward) ||
                    (cos_theta < 0 && fabs(z_min_c - end_z) < TINY_MOVE && forward))
                {
                  if (cmfd_sf_fwd != -1)
                    cmfd_sf_fwd += 8; // 下降到第一层
                  else
                    cmfd_sf_fwd = SF_Z_MIN;
                }
              }

              if (linear)
              {
                /* Calculate the entry point of the segment into the FSR */
                _start_position[0] = fsr_x_start;
                _start_position[1] = fsr_y_start;
                _start_position[2] = start_z - z_cent;
              }
            }
            else if (start_full > end_full)
            {
              /* Determine start and end z */
              FP_PRECISION enter_z = cos_theta > 0 ? z_min : z_max;

              /* Get CMFD surfaces if necessary */
              FP_PRECISION track_start_z = first_start_z + i * z_spacing;
              FP_PRECISION dist_to_corner_bwd = (enter_z - track_start_z) / cos_theta;
              FP_PRECISION exit_z = cos_theta > 0 ? z_max : z_min;

              /* Get CMFD surfaces if necessary */
              FP_PRECISION track_end_z = first_end_z + i * z_spacing;
              FP_PRECISION dist_to_corner_fwd = (track_end_z - exit_z) / cos_theta;

              if constexpr (hasCMFD)
              {
                if ((dist_to_corner_bwd > TINY_MOVE && !forward) || (dist_to_corner_fwd > TINY_MOVE && forward))
                  cmfd_sf_fwd = -1;

                if ((cos_theta < 0 && fabs(z_max_c - enter_z) < TINY_MOVE && !forward) ||
                    (cos_theta > 0 && fabs(z_max_c - exit_z) < TINY_MOVE && forward))
                {
                  if (cmfd_sf_fwd != -1)
                    cmfd_sf_fwd += 8 * 2; // 上升到第三层
                  else
                    cmfd_sf_fwd = SF_Z_MAX; // 上升到Z面
                }

                if ((cos_theta > 0 && fabs(z_min_c - enter_z) < TINY_MOVE && !forward) ||
                    (cos_theta < 0 && fabs(z_min_c - exit_z) < TINY_MOVE && forward))
                {
                  if (cmfd_sf_fwd != -1)
                    cmfd_sf_fwd += 8; // 下降到第一层
                  else
                    cmfd_sf_fwd = SF_Z_MIN; // 下降到Z面
                }
              }

              if (linear)
              {
                /* Calculate the entry point of the segment into the FSR */
                FP_PRECISION partial_2D = dist_to_corner_bwd * sin_theta;
                _start_position[0] = fsr_x_start + partial_2D * cos_phi;
                _start_position[1] = fsr_y_start + partial_2D * sin_phi;
                _start_position[2] = enter_z - z_cent;
              }
            }
            /* Determine if segment length is large enough to operate on */
            if (seg_len_3D > TINY_MOVE)
            {
              long curr_track_id = first->_uid + i;
              segment_3D_CMFD_linear seg;

              seg._length = seg_len_3D;
              seg._region_id = fsr_id;
              seg._track_idx = curr_track_id;
              seg.polar = p;
              if (forward)
              {
                seg._cmfd_surface_fwd = cmfd_sf_fwd;
                seg._cmfd_cell = cmfd_cell;
              }
              else
              {
                seg._cmfd_surface_bwd = cmfd_sf_fwd;
                seg._cmfd_cell = cmfd_cell;
              }
              seg._starting_position[0] = _start_position[0];
              seg._starting_position[1] = _start_position[1];
              seg._starting_position[2] = _start_position[2];

              fun(seg, segments_2D[s]._region_id, sin_theta, weight);
            }
          }
        }
      }

      postfun(segments_2D[s]);

      if (linear && forward)
      {
        x_curr += seg_length_2D * cos_phi;
        y_curr += seg_length_2D * sin_phi;
      }

      /* Traverse segment on first track */
      if (forward)
        start_dist_2D += seg_length_2D;
    }
  }

  template <typename track_flat, typename segment_2D_CMFD, typename first_track_3D>
  void Trace_OTF<track_flat, segment_2D_CMFD, first_track_3D>::initialize()
  {
    size_t num_extruded_FSRs = _geometry->getExtrudedFSRLookup().size();
    _axial_mesh_index.clear();
    _axial_mesh_index.push_back(0);
    _axial_mesh.clear();
    _axial_mesh_lookup.clear();
    for (unsigned n = 0; n < num_extruded_FSRs; ++n)
    {
      openmoc::ExtrudedFSR *fsr = _geometry->getExtrudedFSR(n);

      // 查找相同的序列
      auto it = std::search(_axial_mesh.begin(),
                            _axial_mesh.end(),
                            fsr->_mesh,
                            fsr->_mesh + fsr->_num_fsrs + 1);

      if (it == _axial_mesh.end())
      {
        _axial_mesh.insert(_axial_mesh.end(),
                           fsr->_mesh,
                           fsr->_mesh + fsr->_num_fsrs + 1);
        _axial_mesh_lookup.push_back(_axial_mesh_index.size() - 1);
        _axial_mesh_index.push_back(_axial_mesh_index.back() + fsr->_num_fsrs + 1);
      }
      else
      {
        auto index = std::distance(_axial_mesh.begin(), it);
        auto it2 = std::find(_axial_mesh_index.begin(), _axial_mesh_index.end(), index);
        assert(it2 != _axial_mesh_index.end());
        _axial_mesh_lookup.push_back(std::distance(_axial_mesh_index.begin(), it2));
      }
    }
    num_z = _axial_mesh_index[1] - _axial_mesh_index[0] - 1;

    if (_cmfd != nullptr)
    {
      openmoc::Lattice *lattice = _cmfd->getLattice();
      int z_start = 0;
      if (_geometry->isDomainDecomposed())
        z_start = _cmfd->getLocalStartZ();
      int z_end = z_start + _cmfd->getLocalNumZ();
      _axial_mesh_c.resize(_cmfd->getLocalNumZ() + 1);

      memcpy(_axial_mesh_c.data(), &(lattice->getAccumulateZ()[z_start]), _axial_mesh_c.size() * sizeof(FP_PRECISION));
      for (auto &it : _axial_mesh_c)
        it += _geometry->getRootUniverse()->getMinZ();

      const int _num_moc_groups = _cmfd->getNumMOCGroups();
      const int cmesh_size = _cmfd->getLocalNumCells();

      assert(_axial_mesh_index.size() == 2);
      int num_fsrs = _axial_mesh_index[1] - _axial_mesh_index[0] - 1;
      _axial_mesh_c_index.resize(num_fsrs);
      for (int z_iter = 0, z_ind_c = 0; z_iter < num_fsrs; z_iter++)
      {
        _axial_mesh_c_index.at(z_iter) = z_ind_c;
        const FP_PRECISION z_max = _axial_mesh.at(z_iter + 1);
        const FP_PRECISION z_max_c = _axial_mesh_c.at(z_ind_c + 1);
        if (fabs(z_max - z_max_c) < TINY_MOVE)
          ++z_ind_c;
      }
    }
  }
}

