#include <omp.h>
#include <memory.h>
#include <numeric>
#include <cassert>
#include <omp.h>
#include "moc2dcpu/MOC2DLSSolver.h"

namespace moc2dcpu
{

  template <typename segment_2D, typename track_flat>
  MOC2DLSSolver<segment_2D, track_flat>::MOC2DLSSolver(openmoc::TrackGenerator *track_generator, bool is_padded)
      : openmoc::CPULSSolver(track_generator), is_padded(is_padded)
  {
    static_assert(VEC_ALIGNMENT == CacheLineByte, "VEC_ALIGNMENT and CacheLineByte not equal");
    static_assert(VEC_BYTE == VPUByte, "VEC_BYTE and VPUByte not equal");
    static_assert(sizeof(unsigned) == sizeof(uint32_t), "unsigned != uint32_t");
    if (is_padded)
    {
      constexpr int vec_length = VPUByte / sizeof(FP_PRECISION);
      int num_group_padding = ((_num_groups + vec_length - 1) / vec_length) * vec_length;
      _fluxes_per_track = num_group_padding * _num_polar / 2;
    }
  }

  template<typename segment_2D, typename track_flat>
  void MOC2DLSSolver<segment_2D, track_flat>::initializeFSRs()
  {
    CPULSSolver::initializeFSRs();

    if (is_padded)
    {
      constexpr int vec_length = VPUByte / sizeof(FP_PRECISION);
      int num_group_padding = ((_num_groups + vec_length - 1) / vec_length) * vec_length;
      _fluxes_per_track = num_group_padding * _num_polar / 2;
    }
  }

  template<typename segment_2D, typename track_flat>
  void MOC2DLSSolver<segment_2D, track_flat>::initialize()
  {
    openmoc::log_printf(openmoc::INFO, "Initializing tracks on the MT3K...");

    /* Allocate memory for all Tracks and Track offset indices on the device */

    openmoc::Track **_tracks = _track_generator->get2DTracksArray();
    int _num_2D_tracks = _track_generator->getNum2DTracks();

    const openmoc::Quadrature *quad = _track_generator->getQuadrature();
    int _num_azim = _track_generator->getNumAzim();
    weights.resize({(size_t)_num_azim / 2, (size_t)_num_polar});
    inv_sin_thetas.resize({(size_t)_num_azim / 2, (size_t)_num_polar});
    for (int azim = 0; azim < _num_azim / 2; ++azim)
      for (int polar = 0; polar < _num_polar; polar++)
      {
        weights(azim, polar) = quad->getWeightInline(azim, polar);
        inv_sin_thetas(azim, polar) = quad->getInvSinThetaInline(azim, polar);
      }
    cos_phis.resize(_num_azim / 2);
    sin_phis.resize(_num_azim / 2);
    for (int azim = 0; azim < _num_azim / 2; ++azim)
    {
      cos_phis[azim] = std::cos(quad->getPhi(azim));
      sin_phis[azim] = std::sin(quad->getPhi(azim));
    }
    _mt3k_segments.resize(_num_2D_tracks);
    track_2ds.resize(_num_2D_tracks);
    /* Iterate through all Tracks and clone them as dev_tracks on the device */
#pragma omp parallel for schedule(static)
    for (int i = 0; i < _num_2D_tracks; i++)
    {
      std::vector<segment_2D> tmp;
      clone_track(_tracks[i], &track_2ds[i], tmp);
      _mt3k_segments[i] = std::move(tmp);
    }

    std::map<int, openmoc::Material *> host_materials = _geometry->getAllMaterials();
    std::map<int, openmoc::Material *>::iterator iter;
    /* Iterate through all Materials and clone them as dev_material structs
     * on the device */
    unsigned _num_groups = _geometry->getNumEnergyGroups();
    auto &fsrsToMaterialIDs = _geometry->getFSRsToMaterialIDs();
    _sigma_t.resize({fsrsToMaterialIDs.size(), _num_groups});
#pragma omp parallel for schedule(static)
    for (unsigned l = 0; l < fsrsToMaterialIDs.size(); ++l)
    {
      auto it = host_materials.find(fsrsToMaterialIDs[l]);
      assert(it != host_materials.end());

      openmoc::Material *material_h = it->second;

      /* Copy over the Material's ID */
      int num_groups = material_h->getNumEnergyGroups();

      /* Copy Material data from host to arrays on the device */
      memcpy((void *)(&_sigma_t(l, 0)), (void *)material_h->getSigmaT(),
             num_groups * sizeof(FP_PRECISION));
    }

  }

  template<typename segment_2D, typename track_flat>
  void MOC2DLSSolver<segment_2D, track_flat>::clone_track(openmoc::Track *track_h, track_flat *track_d, std::vector<segment_2D> &segment_buffer)
  {
    track_d->_num_segments = track_h->getNumSegments();
    track_d->_azim_index = track_h->getAzimIndex();
    track_d->inv_cos_phi = 1.0 / std::cos(track_h->getPhi());
    track_d->track_id = track_h->getUid();
    track_d->_start = *track_h->getStart();
    auto &_start = *track_h->getStart();
    auto &_end = *track_h->getEnd();
    assert(_start.getZ() == 0 && _end.getZ() == 0);
    track_d->length_2D = _start.distanceToPoint(&_end);
    track_d->cos_phi = std::cos(track_h->getPhi());
    track_d->sin_phi = std::sin(track_h->getPhi());  
    for (int s = 0; s < track_h->getNumSegments(); s++)
    {
      segment_2D host_segments;
      auto curr = track_h->getSegment(s);
      host_segments._length = curr->_length;
      host_segments._region_id = curr->_region_id;
      host_segments._starting_position[0] = curr->_starting_position[0];
      host_segments._starting_position[1] = curr->_starting_position[1];
      segment_buffer.push_back(host_segments);
    }
  }

  template<typename segment_2D, typename track_flat>
  std::vector<int> MOC2DLSSolver<segment_2D, track_flat>::gen_partition_info(int num_2D_tracks, long total_num_seg, int _num_threads, unsigned *num_seg_per_track2d)
  {
    // partition
    const long num_seg_avg = total_num_seg / _num_threads;
    std::vector<int> ext_id_index(_num_threads + 1);
    auto beg_it = ext_id_index.begin();
    long pre_bias = 0;
    long num_seg = 0;
    for (int ext_id = 0; ext_id < num_2D_tracks; ext_id++)
    {
      num_seg += num_seg_per_track2d[ext_id];
      long bias = std::abs(num_seg - num_seg_avg);
      if (bias >= pre_bias)
      {
        *(beg_it++) = ext_id;
        num_seg = num_seg_per_track2d[ext_id];
        bias = std::abs(num_seg - num_seg_avg);
      }
      pre_bias = bias;
    }
    assert(std::distance(ext_id_index.begin(), beg_it) == _num_threads || std::distance(ext_id_index.begin(), beg_it) == _num_threads + 1);
    ext_id_index[_num_threads] = num_2D_tracks;
    for (int c = 0; c < _num_threads; c++)
      assert((ext_id_index[c + 1] - ext_id_index[c]) > 2);

    return ext_id_index;
  }

  template <typename segment_2D, typename track_flat>
  std::vector<int> MOC2DLSSolver<segment_2D, track_flat>::handle_partition(FP_PRECISION *partition_efficiency, FP_PRECISION *load_imbalance)
  {
    const int num_2D_tracks = _track_generator->getNum2DTracks();
    std::vector<unsigned> num_seg_per_track2d(num_2D_tracks, 0);
    openmoc::Track **_tracks = _track_generator->get2DTracksArray();
    for (unsigned i = 0; i < num_2D_tracks; ++i)
      num_seg_per_track2d[i] = _tracks[i]->getNumSegments();
    const long total_num_seg = std::accumulate(num_seg_per_track2d.begin(), num_seg_per_track2d.end(), 0L);
    auto ext_id_index = gen_partition_info(num_2D_tracks, total_num_seg, _num_threads, num_seg_per_track2d.data());

    { // 统计各核的线段数目
      long max_num_seg = 0;
      long min_num_seg = total_num_seg;
      for (int c = 0; c < _num_threads; c++)
      {
        long num_seg = std::accumulate(num_seg_per_track2d.begin() + ext_id_index[c], num_seg_per_track2d.begin() + ext_id_index[c + 1], 0L);
        max_num_seg = std::max(max_num_seg, num_seg);
        min_num_seg = std::min(min_num_seg, num_seg);
      }
      if (partition_efficiency != nullptr)
        *partition_efficiency = (FP_PRECISION)(total_num_seg) / (FP_PRECISION)(max_num_seg * _num_threads);
      if (load_imbalance != nullptr)
        *load_imbalance = 1 - (FP_PRECISION)(min_num_seg) / (FP_PRECISION)(max_num_seg);
    }
    return ext_id_index;
  }

  template<typename segment_2D, typename track_flat>
  std::vector<std::vector<int>> MOC2DLSSolver<segment_2D, track_flat>::handle_noatomic_partition(FP_PRECISION *partition_efficiency)
  {
    const int num_2D_tracks = _track_generator->getNum2DTracks();
    std::vector<unsigned> num_seg_per_track2d(num_2D_tracks, 0);
    openmoc::Track **_tracks = _track_generator->get2DTracksArray();
    for (unsigned i = 0; i < num_2D_tracks; ++i)
      num_seg_per_track2d[i] = _tracks[i]->getNumSegments();
    const long total_num_seg = std::accumulate(num_seg_per_track2d.begin(), num_seg_per_track2d.end(), 0L);

    int _num_azim = _track_generator->getNumAzim();
    int azim_num_2D_tracks = 0;
    long azim_num_seg = 0;
    const track_flat *flattened_track = &track_2ds[0];
    long azim_beg = flattened_track->_azim_index;
    int ext_id_beg = 0;

    std::vector<std::vector<int>> ext_id_indexes;
    for (int ext_id = 0; ext_id < num_2D_tracks; ext_id++)
    {
      const track_flat *flattened_track = &track_2ds[ext_id];
      const long azim = flattened_track->_azim_index;

      if (azim_beg != azim)
      {
        std::vector<int> partition_info = gen_partition_info(azim_num_2D_tracks, azim_num_seg, _num_threads, &num_seg_per_track2d[ext_id_beg]);
        for (auto &it : partition_info)
          it += ext_id_beg;
        ext_id_indexes.push_back(partition_info);
        azim_beg = azim;
        ext_id_beg = ext_id;
        azim_num_2D_tracks = 0;
        azim_num_seg = 0;
      }

      ++azim_num_2D_tracks;
      azim_num_seg += num_seg_per_track2d[ext_id];
    }
    assert(azim_num_2D_tracks > 0 && azim_num_seg > 0);
    std::vector<int> partition_info = gen_partition_info(azim_num_2D_tracks, azim_num_seg, _num_threads, &num_seg_per_track2d[ext_id_beg]);
    for (auto &it : partition_info)
      it += ext_id_beg;
    ext_id_indexes.push_back(partition_info);

    assert(*std::max_element(partition_info.begin(), partition_info.end()) == num_2D_tracks);
    assert(ext_id_indexes.size() == _num_azim / 2);

    {
      // 统计各核的线段数目
      long t_max_num_seg = 0;
      long azim_num_segs[_num_threads];
      for (int c = 0; c < _num_threads; c++)
        azim_num_segs[c] = 0;

      for (int azim = 0; azim < _num_azim / 2; ++azim)
      {
        const auto &ext_id_index = ext_id_indexes.at(azim);
        long max_num_seg = 0;
        long min_num_seg = total_num_seg;
        for (int c = 0; c < _num_threads; c++)
        {
          long num_seg = std::accumulate(num_seg_per_track2d.begin() + ext_id_index[c], num_seg_per_track2d.begin() + ext_id_index[c + 1], 0L);
          max_num_seg = std::max(max_num_seg, num_seg);
          min_num_seg = std::min(min_num_seg, num_seg);
          azim_num_segs[c] += num_seg;
        }
        t_max_num_seg += max_num_seg;
      }

      if (partition_efficiency != nullptr)
        *partition_efficiency = (FP_PRECISION)(total_num_seg) / (FP_PRECISION)(t_max_num_seg * _num_threads);
    }
    return ext_id_indexes;
  }

  template <typename segment_2D, typename track_flat>
  void MOC2DLSSolver<segment_2D, track_flat>::printOptiReport()
  {
  /* Time per segment */
  long num_segments = _track_generator->getNum2DSegments();
  /* Reduce number of Tracks and segments if necessary */
#ifdef MPIx
  if (_geometry->isDomainDecomposed())
  {
    MPI_Comm MPI_cart = _geometry->getMPICart();
    MPI_Allreduce(MPI_IN_PLACE, &num_segments, 1, MPI_LONG,
                  MPI_SUM, MPI_cart);
  }
#endif

    const FP_PRECISION transport_sweep = _timer->getSplit("Transport Sweep");
    const FP_PRECISION segment_count = num_segments * 2 * (_num_polar / 2) * _num_groups;
    FP_PRECISION time_per_intersection = transport_sweep / (getNumIterations() * segment_count);
    constexpr FP_PRECISION ops = 63; // 2D Linear
    FP_PRECISION FLOPS_per_iteration = ops / time_per_intersection;
    openmoc::log_printf(openmoc::HEADER, "PERFORMANCE ETSTIMATES");
    double is_double = std::is_same<FP_PRECISION, double>();
    openmoc::log_printf(openmoc::RESULT,
                        "Using %s precision arithmetic.",
                        is_double ? "double" : "single");
    openmoc::log_printf(openmoc::RESULT, "Number of energy groups: %d", _num_groups);
    openmoc::log_printf(openmoc::RESULT, "time per intersection: %.3f ns", time_per_intersection * 1.0e9);
    openmoc::log_printf(openmoc::RESULT, "GFLOPS: %.2f", FLOPS_per_iteration / 1.0e9);
#ifdef PAPI_PROFILE
    openmoc::log_printf(openmoc::HEADER, "PAPI PROFILE");
    // PAPI profile report
#endif
    openmoc::log_printf(openmoc::HEADER, "Capacity");
    openmoc::log_printf(openmoc::RESULT, "Total memory allocated: %.3f GB", getCapacityBytes() / 1.0e9);
  }

  template <typename segment_2D, typename track_flat>
  long MOC2DLSSolver<segment_2D, track_flat>::getCapacityBytes()
  {
    long result = 0;
    // Max boundary angular flux storage per domain
    {
      long size = 2 * _tot_num_tracks * _fluxes_per_track;
#ifdef MPIX
      if (_geometry->isDomainDecomposed())
        MPI_Allreduce(MPI_IN_PLACE, &size, 1, MPI_LONG, MPI_MAX, _geometry->getMPICart());
#endif
#ifdef ONLYVACUUMBC
      result += (size * sizeof(float));
#else
      result += (2 * size * sizeof(float));
#endif
    }
    // Max source storage per domain
    {
      long size = _num_FSRs * _num_groups;
#ifdef MPIX
      if (_geometry->isDomainDecomposed())
        MPI_Allreduce(MPI_IN_PLACE, &size, 1, MPI_LONG, MPI_MAX,
                      _geometry->getMPICart());
#endif
      if (_fixed_sources_on)
        size *= 2;
      result += size * sizeof(FP_PRECISION);
    }

    // Max linear source storage per domain
    {
      long size = _num_FSRs * _num_groups * 3;
#ifdef MPIX
      if (_geometry->isDomainDecomposed())
        MPI_Allreduce(MPI_IN_PLACE, &size, 1, MPI_LONG, MPI_MAX, _geometry->getMPICart());
#endif
      if (_fixed_source_moments_on)
        size *= 3;
      result += size * sizeof(FP_PRECISION);
    }

    // 2D segments size
    {
      long bytes = 0;
      for (auto &vec : _mt3k_segments)
      {
        bytes += vec.size() * sizeof(vec.front());
      }
      result += bytes;    
    }

    // Max scalar flux storage per domain
    {
      long size = _num_FSRs * _num_groups;
#ifdef MPIx
      if (_geometry->isDomainDecomposed())
        MPI_Allreduce(MPI_IN_PLACE, &size, 1, MPI_LONG, MPI_MAX,
                      _geometry->getMPICart());
#endif

      /* Determine the amount of memory allocated */
      int num_flux_arrays = 2;
      if (_stabilize_transport)
        num_flux_arrays++;

      result += num_flux_arrays * size * sizeof(FP_PRECISION);
    }

    // Max linear scalar flux storage per domain
    {
      long size = _num_FSRs * _num_groups * 3;
#ifdef MPIx
      if (_geometry->isDomainDecomposed())
        MPI_Allreduce(MPI_IN_PLACE, &size, 1, MPI_LONG, MPI_MAX,
                      _geometry->getMPICart());
#endif

      /* Determine the amount of memory allocated */
      if (_stabilize_transport && _stabilize_moments)
        size *= 2;

      result += size * sizeof(FP_PRECISION);
    }

    {
      // track 2D info
      result += track_2ds.size() * sizeof(track_flat);
      // weights info
      result += weights.size() * sizeof(FP_PRECISION);

      result += inv_sin_thetas.size() * sizeof(FP_PRECISION);

      // simga_t size
      result += _sigma_t.size() * sizeof(FP_PRECISION);
    }
    return result;
  }

  template <typename segment_2D, typename track_flat>
  void MOC2DLSSolver<segment_2D, track_flat>::handle_reflective_periodic_bc()
  {
    openmoc::Track **tracks_array = _track_generator->get2DTracksArray();
    const int num_2D_tracks = _track_generator->getNum2DTracks();
#pragma omp parallel for
    for (long ext_id = 0; ext_id < num_2D_tracks; ++ext_id)
    {
      openmoc::Track *track = tracks_array[ext_id];
      int azim_index = track->getAzimIndex();
      long track_id = track->getUid();

      float *track_flux = getBoundaryFlux(track_id, true);
      transferBoundaryFlux(track, azim_index, 0,
                           true, track_flux);

      track_flux = getBoundaryFlux(track_id, false);
      transferBoundaryFlux(track, azim_index, 0,
                           false, track_flux);
    }
  }
}
