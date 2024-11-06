/* -*- c++ -*- ----------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories
   LAMMPS development team: developers@lammps.org

   Copyright (2003) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This software is distributed under
   the GNU General Public License.

   See the README file in the top-level LAMMPS directory.
------------------------------------------------------------------------- */

/* ----------------------------------------------------------------------
   Contributing authors: Lars Dammann (TUHH)
------------------------------------------------------------------------- */

#ifdef FIX_CLASS
// clang-format off
FixStyle(maxentrdf,FixMaxentRdf);
// clang-format on
#else

#ifndef LMP_FIX_Maxent_Rdf_H
#define LMP_FIX_Maxent_Rdf_H

#include "fix.h"

#include <map>

namespace LAMMPS_NS {

class FixMaxentRdf : public Fix {

 public:
  FixMaxentRdf(class LAMMPS *, int, char **);
  ~FixMaxentRdf() override;
  int setmask() override;
  void init() override;
  void setup(int) override;
  void post_force(int) override;
  void setup_pre_reverse(int, int) override;
  void pre_reverse(int, int) override;
  double compute_scalar() override;
  void init_list(int, class NeighList *) override;

  // void *extract(const char *, int &) override;

 private:
  char *compute_id, *format, *write_coupling_file;
  FILE *fp, *cfp;
  bigint filepos;
  double min_range, max_range, range, inv_range, bin_size, inv_bin_size, inv_half_bin_size,
      half_bin_size, average_scattering_factor, mycutneigh, normalization, means_count, mae,
      window_normalization, normalized_mae, integrated_mae, distribution_bias_energy,
      distribution_absolute_bias_energy, average_bias_energy, sigma, sigma_sqrd, inv_sigma_sqrd,
      width, means_norm, average_bias_virial, average_bias_force, average_boxvolume,
      old_average_boxvolume, boxvolume, volume_scaling_factor;
  int me, nvalues, nrepeat, nfreq, nequilibration, irepeat, noutput, header, icount, jcount,
      duplicates, nbin, cutflag, elements_flag, read_coupling_flag, volume_flag,
      read_learning_rate_flag, write_coupling_flag, equilibration_flag, npairs, nmax, outfreq,
      ngridpoints, eflag, varflag, ilo, ihi, jlo, jhi, bin_range, eflag_caller;
  std::string targets_file, read_coupling_file, read_learning_rate_file, scaling_mode;
  std::vector<double> learning_rate, means, old_means, means_sqrd, window_means, old_window_means,
      window_means_sqrd, average_energy_hist, old_average_energy_hist, average_virial_hist,
      old_average_virial_hist, average_force_hist, old_average_force_hist, standdev,
      window_standdev, target, grid_target, normalized_target, weighted_normalization, invbinvolume,
      bin_positions, bin_lower_end, bin_upper_end, weighted_scattering_factors,
      atomic_structure_factors, grid_positions, coupling, average_gradient_target,
      weighted_gaussian_integral, hist, histall, virial_hist, virial_histall, force_hist,
      force_histall, window_hist, window_histall;
  std::vector<int> typecount, ztype;
  std::vector<std::vector<int>> nrdfpair, grid_bin_mapping;
  std::vector<std::vector<std::vector<int>>> rdfpair;

  bigint naverage, nupdate, natoms_old;

  std::map<std::string, int> key2col;
  std::vector<std::string> keyword;

  double ebias, ebias_all;

  class NeighList *list;    // half neighbor list

  inline int sbmask(int j) const { return j >> SBBITS & 3; }

  // void set_acceleration();
  void read_file(const std::string &file, std::vector<double> &value_vector);
  void init_norm();
  void bias(int vflag);
  void update_coupling();
  void update_means();
  void options(int, int, char **);
  void write_restart(FILE *) override;
  void restart(char *buf) override;

  template <typename T> int sgn(T val);
};

}    // namespace LAMMPS_NS

#endif
#endif
