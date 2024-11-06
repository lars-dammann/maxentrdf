// clang-format off
/* ----------------------------------------------------------------------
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
#include "fix_maxent_rdf.h"
#include "xrd_consts.h"

#include "atom.h"
#include "arg_info.h"
#include "comm.h"
#include "domain.h"
#include "error.h"
#include "force.h"
#include "group.h"
#include "input.h"
#include "neigh_list.h"
#include "neigh_request.h"
#include "neighbor.h"
#include "math_const.h"
#include "modify.h"
#include "memory.h"
#include "pair.h"
#include "text_file_reader.h"
#include "update.h"
#include "variable.h"

#include <cmath>
#include <cstring>

using namespace LAMMPS_NS;
using namespace FixConst;
using namespace MathConst;

enum{AVERAGING,BIASING,EQUILIBRATING};

/* ---------------------------------------------------------------------- */

FixMaxentRdf::FixMaxentRdf(LAMMPS *lmp, int narg, char **arg) :
  Fix(lmp, narg, arg),
  nvalues(0), fp(nullptr), cfp(nullptr), format(nullptr),
  nbin(0), header(1), means_norm(0.0), elements_flag(0), read_coupling_flag(0), read_learning_rate_flag(0),
  write_coupling_flag(0), volume_flag(0), naverage(0), nupdate(0), noutput(0)
{
  //Necessary arguments: equilibration_steps, average_steps, average_frequency, learning rate, targets_file, sourcecomputes
  //Optinal arguments: error_model, error_values
  if (narg < 5) error->all(FLERR,"Illegal fix Maxent command");

  time_depend = 1;
  dynamic_group_allow = 1;
  scalar_flag = 1;
  global_freq = 1;
  extscalar = 1;
  respa_level_support = 0;
  restart_global = 1;
  thermo_energy = 1;
  thermo_virial = 1;
  energy_global_flag = 1;
  virial_global_flag = virial_peratom_flag = 1;

  MPI_Comm_rank(world,&me);

  min_range = utils::numeric(FLERR,arg[3],false,lmp);
  if (min_range < 0.0) error->all(FLERR,"Minimum radial range has to be larger than zero");

  max_range = utils::numeric(FLERR,arg[4],false,lmp);
  if (max_range <= min_range) error->all(FLERR,"Maximum radial range has to be larger than minimum radial range");

  bin_size = utils::numeric(FLERR,arg[5],false,lmp);
  if (bin_size < 0.0) error->all(FLERR,"Bin size has to be larger than zero");
  if (-std::numeric_limits<double>::epsilon() > (max_range - min_range) - bin_size) error->all(FLERR,"Bin size has to be smaller or equal than radial range");
  inv_bin_size = 1/bin_size;
  inv_half_bin_size = 0.5*inv_bin_size;
  window_normalization = inv_bin_size / 0.5;
  half_bin_size = bin_size/2;
  nbin = static_cast<int>(((max_range - min_range + std::numeric_limits<double>::epsilon()) / bin_size));

  nevery = utils::inumeric(FLERR,arg[6],false,lmp);
  nrepeat = utils::inumeric(FLERR,arg[7],false,lmp);
  nfreq = utils::inumeric(FLERR,arg[8],false,lmp);
  nequilibration = utils::inumeric(FLERR,arg[9],false,lmp);
  // Add equilibration time to output
  outfreq = nfreq + nequilibration;
  // Fill a vector with the provided learning rate
  double lr = utils::numeric(FLERR,arg[10],false,lmp);
  targets_file = arg[11];

  options(12,narg,arg);

  int ntypes = atom->ntypes;
  ilo = 1;
  jlo = 1;
  ihi = ntypes;
  jhi = ntypes;

  if (nevery <= 0 || nrepeat <= 0 || nfreq <= 0)
    error->all(FLERR,"Illegal fix ave/time command");
  if (nfreq % nevery || nrepeat*nevery > nfreq)
    error->all(FLERR,"Illegal fix ave/time command");

  // Create atom pair mapping
  nrdfpair = std::vector<std::vector<int>>(ntypes+1, std::vector<int>(ntypes+1, 0));
  for (int i = ilo; i <= ihi; i++)
  {
    for (int j = jlo; j <= jhi; j++)
    {
      nrdfpair[i][j]++;
    }
  }

  //create a list containing the bin positions
  bin_positions = std::vector<double> (nbin, 0.0);
  bin_lower_end = std::vector<double> (nbin, 0.0);
  bin_upper_end = std::vector<double> (nbin, 0.0);
  for (int ibin = 0; ibin < nbin; ibin++)
  {
    bin_lower_end[ibin] = min_range + ibin * bin_size;
    bin_positions[ibin] = min_range + (ibin+0.5) * bin_size;
    bin_upper_end[ibin] = min_range + (ibin+1.0) * bin_size;
  }

  //read the file containing the target values
  target = std::vector<double>(nbin, 0.0);
  read_file(targets_file, target);

  if (fp && me == 0 && header) {
    clearerr(fp);
    fprintf(fp,"# TimeStep Number-of-rows Mean-absolute-error AverageBiasEnergy AverageBiasVirial AverageBiasForce\n");
    fprintf(fp,"# Row ");
    fprintf(fp,"BinPostitions ");
    fprintf(fp,"Coupling ");
    fprintf(fp,"AverageRDF ");
    fprintf(fp,"StandardDevRDF ");
    fprintf(fp,"KernelAverageRDF ");
    fprintf(fp,"KernelStandardDevRDF ");
    fprintf(fp,"AverageBiasEnergyPerBin ");
    fprintf(fp,"AverageBiasVirialPerBin ");
    fprintf(fp,"AverageBiasForcePerBin ");
    fprintf(fp,"\n");
    if (ferror(fp)) error->one(FLERR,"Error writing file header: {}", utils::getsyserror());
    filepos = platform::ftell(fp);
    fflush(fp);
  }

  // initializations

  natoms_old = 0;
  eflag = 0;
  average_bias_energy = 0.0;

  learning_rate = std::vector<double> (nbin, lr);
  coupling = std::vector<double> (nbin, 0.0);
  means = std::vector<double> (nbin, 0.0);
  old_means = std::vector<double> (nbin, 0.0);
  means_sqrd = std::vector<double> (nbin, 0.0);
  standdev = std::vector<double> (nbin, 0.0);
  window_means = std::vector<double> (nbin, 0.0);
  old_window_means = std::vector<double> (nbin, 0.0);
  window_means_sqrd = std::vector<double> (nbin, 0.0);
  window_standdev = std::vector<double> (nbin, 0.0);
  average_energy_hist = std::vector<double> (nbin, 0.0);
  old_average_energy_hist = std::vector<double> (nbin, 0.0);
  average_virial_hist = std::vector<double> (nbin, 0.0);
  old_average_virial_hist = std::vector<double> (nbin, 0.0);
  average_force_hist = std::vector<double> (nbin, 0.0);
  old_average_force_hist = std::vector<double> (nbin, 0.0);
  typecount = std::vector<int> (ntypes, 0);
  hist = std::vector<double>(nbin, 0.0);
  histall = std::vector<double>(nbin);
  virial_hist = std::vector<double>(nbin, 0.0);
  virial_histall = std::vector<double>(nbin);
  force_hist = std::vector<double>(nbin, 0.0);
  force_histall = std::vector<double>(nbin);
  window_hist = std::vector<double>(nbin, 0.0);
  window_histall = std::vector<double>(nbin);
  average_boxvolume = 0.0;
  old_average_boxvolume = 0.0;

  // Determine the timesteps at which things should happen
  naverage = update->ntimestep + nfreq + nequilibration - static_cast<bigint>(nrepeat-1)*nevery;
  nupdate = update->ntimestep + nfreq + nequilibration;
  noutput = update->ntimestep+outfreq;
}

/* ---------------------------------------------------------------------- */

void FixMaxentRdf::read_file(const std::string& file, std::vector<double>& value_vector)
{
  if (comm->me == 0) {
    TextFileReader reader(file, "data");
    reader.set_bufsize(nbin * 100 + 4);
    bool row_error = true;
    bool value_error = true;

    try {
      auto values = reader.next_values(nbin);
      for (int ibin = 0; ibin < nbin; ibin++)
      {
        double val = values.next_double();
        value_vector[ibin] = val;
      }
    } catch (std::exception &e) {
      error->one(FLERR, "Not enough numbers in file {}:\n{}", file, e.what());
    }

    // Ensure that there not more rows than expected
    try {
      auto values = reader.next_values(nbin);
      values.next_double();
    } catch (std::exception &e) {row_error = false;}
    if (row_error) {
      throw std::invalid_argument(fmt::format("To many rows in file {}", file));
    }

    // Ensure that there are not more values in the row than expected
    try {
      TextFileReader reader(file, "data");
      reader.set_bufsize(nbin * 100 + 4);
      auto values = reader.next_values(nbin+1);
    } catch (std::exception &e) {value_error = false;}
    if (value_error)
    {
      throw std::invalid_argument(fmt::format("To many values in row in file {}", file));
    }
  }

  MPI_Bcast(&value_vector.front(), nbin, MPI_DOUBLE, 0, world);
  MPI_Barrier(world);
}

/* ---------------------------------------------------------------------- */

void FixMaxentRdf::options(int iarg, int narg, char **arg)
{
  // option defaults

  fp = nullptr;
  write_coupling_file = nullptr;
  format = (char *) " %g";

  // optional args

  while (iarg < narg) {
    if (strcmp(arg[iarg],"file") == 0 || strcmp(arg[iarg],"append") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal MaxEntRDF command");
      if (me == 0) {
        if (strcmp(arg[iarg],"file") == 0) fp = fopen(arg[iarg+1],"w");
        else fp = fopen(arg[iarg+1],"a");
        if (fp == nullptr)
          error->one(FLERR,"Cannot open fix print file {}: {}",
                     arg[iarg+1], utils::getsyserror());
      }
      iarg += 2;
    } else if (strcmp(arg[iarg],"outfreq") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal fix maxent command");
      outfreq *= utils::inumeric(FLERR,arg[iarg+1],false,lmp);
      iarg += 2;
    } else if (strcmp(arg[iarg],"noheader") == 0) {
      if (iarg+1 > narg) error->all(FLERR,"Illegal fix maxent command");
      header = 0;
      iarg += 1;
    } else if (strcmp(arg[iarg],"readcoupling") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal fix maxent command");
      read_coupling_file = arg[iarg+1];
      read_coupling_flag = 1;
      iarg += 2;
    } else if (strcmp(arg[iarg],"volumescaling") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal fix maxent command");
      volume_flag = 1;
      scaling_mode = utils::strdup(arg[iarg+1]);
      if (!((scaling_mode == "expand") | (scaling_mode == "contract")))
      {
        error->all(FLERR,"Illegal scaling mode");
      }
      volume_scaling_factor = utils::numeric(FLERR,arg[iarg+2],false,lmp);
      if ((volume_scaling_factor > 1.0) | (volume_scaling_factor < 0.0))
      {
        error->all(FLERR,"Illegal volume scaling factor. Should be between 0 and 1.");
      }
      iarg += 3;
    } else if (strcmp(arg[iarg],"readlr") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal fix maxent command");
      read_learning_rate_file = arg[iarg+1];
      read_learning_rate_flag = 1;
      iarg += 2;
    } else if (strcmp(arg[iarg],"writecoupling") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal fix maxent command");
      delete[] write_coupling_file;
      write_coupling_file = utils::strdup(arg[iarg+1]);
      write_coupling_flag = 1;
      iarg += 2;
    } else if (strcmp(arg[iarg],"elements") == 0) {
      elements_flag = 1;
      const int ntypes = atom->ntypes;
      iarg++;
      if (iarg+ntypes > narg) error->all(FLERR,"Illegal fix maxent command");

      ztype = std::vector<int>(ntypes, XRDmaxType + 1);

      for (int itypes = 0; itypes < ntypes; itypes++) {
        for (int jtypes = 0; jtypes < XRDmaxType; jtypes++) {
          if (utils::lowercase(arg[iarg]) == utils::lowercase(XRDtypeList[jtypes])) {
            ztype[itypes] = jtypes;
            break;
          }
        }
        if (ztype[itypes] == XRDmaxType + 1)
            error->all(FLERR,"Compute XRD: Invalid ASF atom type");
        iarg++;
      }
    } else error->all(FLERR,"Illegal fix maxent command");
  }
}

/* ---------------------------------------------------------------------- */

FixMaxentRdf::~FixMaxentRdf()
{
  delete[] write_coupling_file;
}

/* ---------------------------------------------------------------------- */

int FixMaxentRdf::setmask()
{
  int mask = 0;
  mask |= POST_FORCE;
  mask |= PRE_REVERSE;
  return mask;
}

/* ---------------------------------------------------------------------- */

void FixMaxentRdf::init_norm()
{
  int i,j, itypes;

  // count atoms of each type that are also in group

  const int nlocal = atom->nlocal;
  const int ntypes (atom->ntypes);
  // const int natoms = atom->natoms;
  const int * const mask = atom->mask;
  const int * const type = atom->type;

  for (i = 0; i < ntypes; i++) typecount[i] = 0;
  for (i = 0; i < nlocal; i++)
    if (mask[i] & groupbit) typecount[type[i]-1]++;

  // icount = # of I atoms participating in I,J pairs for each histogram
  // jcount = # of J atoms participating in I,J pairs for each histogram
  // duplicates = # of atoms in both groups I and J for each histogram
  icount = 0;
  for (i = ilo; i <= ihi; i++) icount += typecount[i-1];
  jcount = 0;
  for (j = jlo; j <= jhi; j++) jcount += typecount[j-1];
  duplicates = 0;
  for (i = ilo; i <= ihi; i++)
    for (j = jlo; j <= jhi; j++)
      if (i == j) duplicates += typecount[i-1];

  MPI_Allreduce(MPI_IN_PLACE,&icount,1,MPI_INT,MPI_SUM,world);
  MPI_Allreduce(MPI_IN_PLACE,&jcount,1,MPI_INT,MPI_SUM,world);
  MPI_Allreduce(MPI_IN_PLACE,&duplicates,1,MPI_INT,MPI_SUM,world);

  MPI_Allreduce(MPI_IN_PLACE, &typecount.front(), ntypes, MPI_INT, MPI_MAX, world);

  // if the rdf is to be weighted by scattering elements
  if (elements_flag) {
    //calculate the partial composition for each element
    std::vector<double>partials = std::vector<double>(ntypes, 0.0);

    int atomsum = 0;
    for (itypes = 0; itypes < ntypes; itypes++)
    {
      atomsum += typecount[itypes];
    }

    for (itypes = 0; itypes < ntypes; itypes++)
    {
      partials[itypes] = static_cast<double>(typecount[itypes])/static_cast<double>(atomsum);
    }

    atomic_structure_factors = std::vector<double>(ntypes, 0.0);

    // Use the WKM approximation and set theta or respectively q to zero, this leads to the atomic structure factor just being the number of
    // electrons in the respective element
    double q = 0.0;
    // Calculate the atomic structure factor by type
    for (int ii = 0; ii < ntypes; ii++) {
      atomic_structure_factors[ii] = 0;
      for (int C = 0; C < 8 ; C+=2) {
        atomic_structure_factors[ii] += ASFXRD[ztype[ii]][C] * exp(-1 * ASFXRD[ztype[ii]][C+1] * q * q / 4 );
      }
      atomic_structure_factors[ii] += ASFXRD[ztype[ii]][8];
    }

    weighted_scattering_factors = std::vector<double>(ntypes, 0.0);
    for (itypes = 0; itypes < ntypes; itypes++)
    {
      weighted_scattering_factors[itypes] = partials[itypes] * atomic_structure_factors[itypes];
    }

    average_scattering_factor = 0.0;
    for(double factor : weighted_scattering_factors)
    {
      average_scattering_factor += factor;
    }

    average_scattering_factor = average_scattering_factor * average_scattering_factor;
  }

  double ndistancesamples = (icount > 0) ? static_cast<double>(jcount) - static_cast<double>(duplicates)/icount : 0.0;
  if (ndistancesamples != 0.0)
  {
    normalization = 1 / (ndistancesamples * icount);
  } else {
    normalization = 0.0;
  }

  for (int ibin = 0; ibin < nbin; ibin++) {
    double rlower = min_range + ibin * bin_size;
    double rupper = min_range + (ibin + 1) * bin_size;

    invbinvolume[ibin] = 1 / (MY_4PI3 * (rupper*rupper*rupper - rlower*rlower*rlower));
  }
}

void FixMaxentRdf::init()
{
  normalization = 0.0;
  invbinvolume = std::vector<double> (nbin, 0.0);
  weighted_normalization = std::vector<double>(nbin, 0.0);
  mae = 0.0;
  average_bias_energy = 0.0;

  // If there are gaussian weights set read it into the vector
  if (read_coupling_flag)
  {
    read_file(read_coupling_file, coupling);
  }

  // If there is are individual learning rates provided set read them into the vector
  if (read_learning_rate_flag)
  {
    read_file(read_learning_rate_file, learning_rate);
  }

  double skin = neighbor->skin;
  mycutneigh = max_range + skin;

  double cutghost;            // as computed by Neighbor and Comm
  if (force->pair)
    cutghost = MAX(force->pair->cutforce+skin,comm->cutghostuser);
  else
    cutghost = comm->cutghostuser;

  if (mycutneigh > cutghost)
    error->all(FLERR,"Compute rdf maximal range {} + skin {} = {} exceeds ghost atom range of {} - "
                "use comm_modify cutoff command", max_range, skin, mycutneigh, cutghost);

  natoms_old = atom->natoms;
  dynamic = group->dynamic[igroup];
  init_norm();

  // need an occasional half neighbor list
  // if user specified, request a cutoff = cutoff_user + skin
  // skin is included b/c Neighbor uses this value similar
  //   to its cutneighmax = force cutoff + skin
  // also, this NeighList may be used by this compute for multiple steps
  //   (until next reneighbor), so it needs to contain atoms further
  //   than cutoff_user apart, just like a normal neighbor list does

  auto req = neighbor->add_request(this, NeighConst::REQ_OCCASIONAL);
  if (cutflag) req->set_cutoff(mycutneigh);

  nmax = atom->nlocal;
}

/* ---------------------------------------------------------------------- */

void FixMaxentRdf::init_list(int /*id*/, NeighList *ptr)
{
  list = ptr;
}

/* ---------------------------------------------------------------------- */

void FixMaxentRdf::setup(int vflag)
{
  post_force(vflag);
}

/* ---------------------------------------------------------------------- */

void FixMaxentRdf::setup_pre_reverse(int eflag, int vflag)
{
  pre_reverse(eflag,vflag);
}

/* ----------------------------------------------------------------------
   store eflag, so can use it in post_force to tally per-atom energies
------------------------------------------------------------------------- */

void FixMaxentRdf::pre_reverse(int eflag, int vflag)
{
  int i,j,ii,jj,inum,jnum,itype,jtype,ipair,jpair,centerbin,neighborbin,ihisto;
  double xtmp,ytmp,ztmp,delx,dely,delz,r,r_sqrd,radial_bin_position,relative_bin_position,force_factor,scattering_weighting,fx,fy,fz;
  double volcorr_normalization,hist_element,window_hist_element1,window_hist_element2, atom_virial, total_force;
  int *ilist,*jlist,*numneigh,**firstneigh;
  double factor_lj,factor_coul;
  std::vector<double> v = std::vector<double> (6, 0.0);

  ev_init(eflag,vflag);
  eflag = 0;
  ebias = 0.0;

  if (natoms_old != atom->natoms) {
    dynamic = 1;
    natoms_old = atom->natoms;
  }

  // if the number of atoms has changed or we have a dynamic group
  // or dynamic updates are requested (e.g. when changing atom types)
  // we need to recompute some normalization parameters

  if (dynamic) init_norm();

  // invoke half neighbor list (will copy or build if necessary)

  neighbor->build_one(list);

  inum = list->inum;
  ilist = list->ilist;
  numneigh = list->numneigh;
  firstneigh = list->firstneigh;


  // zero the histogram counts
  for (int ibin = 0; ibin < nbin; ibin++)
  {
    hist[ibin] = 0.0;
    virial_hist[ibin] = 0.0;
    force_hist[ibin] = 0.0;
    window_hist[ibin] = 0.0;
  }

  // tally the RDF
  // both atom i and j must be in fix group
  // itype,jtype must have been specified by user
  // consider I,J as one interaction even if neighbor pair is stored on 2 procs
  // tally I,J pair each time I is central atom, and each time J is central

  double **x = atom->x;
  double **f = atom->f;
  int *type = atom->type;
  int *mask = atom->mask;
  int nlocal = atom->nlocal;
  boxvolume = domain->xprd*domain->yprd*domain->zprd;
  int dimension = domain->dimension;

  // update normaliztion with total box volume
  volcorr_normalization = normalization * boxvolume;

  //calculate the boxvolume weighted normalization factor to use for the RDF histogram
  for (int ibin = 0; ibin < nbin; ibin++) {
    weighted_normalization[ibin] = normalization * boxvolume * invbinvolume[ibin];
  }

  double *special_coul = force->special_coul;
  double *special_lj = force->special_lj;
  //wheter the newton flag is on or off, off means the interactions are computed individually on each processor while on means they are calculated
  // once and then communicated over processors
  int newton_pair = force->newton_pair;

  for (ii = 0; ii < inum; ii++) {
    i = ilist[ii];
    if (!(mask[i] & groupbit)) continue;
    xtmp = x[i][0];
    ytmp = x[i][1];
    ztmp = x[i][2];
    itype = type[i];
    jlist = firstneigh[i];
    jnum = numneigh[i];

    for (jj = 0; jj < jnum; jj++) {
      j = jlist[jj];
      factor_lj = special_lj[sbmask(j)];
      factor_coul = special_coul[sbmask(j)];
      j &= NEIGHMASK;

      // if both weighting factors are 0, skip this pair
      // could be 0 and still be in neigh list for long-range Coulombics
      // want consistency with non-charged pairs which wouldn't be in list

      if (factor_lj == 0.0 && factor_coul == 0.0) continue;

      if (!(mask[j] & groupbit)) continue;
      jtype = type[j];
      ipair = nrdfpair[itype][jtype];
      jpair = nrdfpair[jtype][itype];
      if (!ipair && !jpair) continue;

      delx = xtmp - x[j][0];
      dely = ytmp - x[j][1];
      delz = ztmp - x[j][2];
      r_sqrd = delx*delx + dely*dely + delz*delz;
      r = sqrt(r_sqrd);
      //calculate the the first part of the derivative determining the force on the atom i and if no ghost atom j
      //investigate
      force_factor = window_normalization;

      //calculate the scattering factor weighting
      if (elements_flag) {
        scattering_weighting = atomic_structure_factors[itype - 1] * atomic_structure_factors[jtype - 1] / average_scattering_factor;
        force_factor *= scattering_weighting;
      } else {
        scattering_weighting = 1.0;
      }

      //try a sphere as volume kernel as well
      radial_bin_position = (r-min_range)*inv_bin_size;
      centerbin = static_cast<int> (radial_bin_position);

      //calculate the relative deviation from the bin positions
      relative_bin_position = radial_bin_position - (centerbin + 0.5);

      //calculate the histogram and its forces of the bin the atom is located in
      //if the value to be calculated is not within the required range skip it
      if (!((centerbin >= nbin) | (centerbin < 0)))
      {
        //calculate the values of volume change of atom object of the size of the bin that might overflow to adjacent bins if it is not perfectly centered
        //depending on which side of the bin the atom object is located the derviative switches signs

        if (relative_bin_position < 0.0)
        {
          neighborbin = centerbin - 1;
          if (!(neighborbin < 0))
          {
            force_factor *= (coupling[centerbin]*weighted_normalization[centerbin]) - (coupling[neighborbin]*weighted_normalization[neighborbin]);
            //calculate the window histogram
            //can be 1 + relative_bin_postion because we know that relative_bin_positio is negative from above
            window_hist_element1 = (1 + relative_bin_position) * weighted_normalization[centerbin] * scattering_weighting;
            window_hist_element2 = (fabs(relative_bin_position)) * weighted_normalization[neighborbin] * scattering_weighting;
            window_hist[centerbin] += window_hist_element1;
            window_hist[neighborbin] += window_hist_element2;

            if (eflag_atom) eatom[i] += coupling[centerbin] * window_hist_element1 + coupling[neighborbin] * window_hist_element2;

          } else {
            force_factor *= 0.0;
            //calculate the window histogram
            window_hist_element1 = (1 + relative_bin_position) * weighted_normalization[centerbin] * scattering_weighting;
            window_hist_element2 = 0.0;
            window_hist[centerbin] += window_hist_element1;

            if (eflag_atom) eatom[i] += coupling[centerbin] * window_hist_element1;

          }
        } else {
          neighborbin = centerbin + 1;
          if (!(neighborbin >= nbin))
          {
            force_factor *= (coupling[neighborbin]*weighted_normalization[neighborbin]) - (coupling[centerbin]*weighted_normalization[centerbin]);
            //calculate the window histogram
            window_hist_element1 = (1 - relative_bin_position) * weighted_normalization[centerbin] * scattering_weighting;
            window_hist_element2 = (fabs(relative_bin_position)) * weighted_normalization[neighborbin] * scattering_weighting;
            window_hist[centerbin] += window_hist_element1;
            window_hist[neighborbin] += window_hist_element2;

            if (eflag_atom) eatom[i] += coupling[centerbin] * window_hist_element1 + coupling[neighborbin] * window_hist_element2;

          } else {
            force_factor *= 0.0;
            //calculate the window histogram
            window_hist_element1 = (1 - relative_bin_position) * weighted_normalization[centerbin] * scattering_weighting;
            window_hist_element2 = 0.0;
            window_hist[centerbin] += window_hist_element1;

            if (eflag_atom) eatom[i] += coupling[centerbin] * window_hist_element1;
          }
        }

        double normalized_force_factor = force_factor/r;

        //added the respective forces to the atoms
        fx = normalized_force_factor * delx;
        fy = normalized_force_factor * dely;
        fz = normalized_force_factor * delz;

        f[i][0] += fx;
        f[i][1] += fy;
        f[i][2] += fz;

        atom_virial = force_factor * r;
        total_force = sqrt(fx*fx + fy*fy + fz*fz);
        if (vflag){
          v[0] = 0.5 * fx * delx;
          v[1] = 0.5 * fy * dely;
          v[2] = 0.5 * fz * delz;
          v[3] = 0.5 * fy * delx;
          v[4] = 0.5 * fx * delz;
          v[5] = 0.5 * fy * delz;

          v_tally(0, i, v[0]);
          v_tally(1, i, v[1]);
          v_tally(2, i, v[2]);
          v_tally(3, i, v[3]);
          v_tally(4, i, v[4]);
          v_tally(5, i, v[5]);
        }

        hist_element = scattering_weighting * weighted_normalization[centerbin];

        hist[centerbin] += hist_element;
        virial_hist[centerbin] += atom_virial;
        force_hist[centerbin] += total_force;

        if (newton_pair || j < nlocal) {

          hist[centerbin] += hist_element;
          virial_hist[centerbin] += atom_virial;
          force_hist[centerbin] += total_force;
          window_hist[centerbin] += window_hist_element1;
          if (!(neighborbin >= nbin) && !(neighborbin < 0)) window_hist[neighborbin] += window_hist_element2;

          f[j][0] -= fx;
          f[j][1] -= fy;
          f[j][2] -= fz;

          if (vflag) {
            v_tally(0, j, v[0]);
            v_tally(1, j, v[1]);
            v_tally(2, j, v[2]);
            v_tally(3, j, v[3]);
            v_tally(4, j, v[4]);
            v_tally(5, j, v[5]);
          }
        }


      }
    }
  }

  // sum histograms across procs
  MPI_Allreduce(&hist.front(),&histall.front(),nbin,MPI_DOUBLE,MPI_SUM,world);
  MPI_Allreduce(&window_hist.front(),&window_histall.front(),nbin,MPI_DOUBLE,MPI_SUM,world);
  MPI_Allreduce(&virial_hist.front(),&virial_histall.front(),nbin,MPI_DOUBLE,MPI_SUM,world);
  MPI_Allreduce(&force_hist.front(),&force_histall.front(),nbin,MPI_DOUBLE,MPI_SUM,world);

  for (int ibin = 0; ibin < nbin; ibin++)
  {
    virial_histall[ibin] = virial_histall[ibin] / (dimension * boxvolume);
  }
}

/* ---------------------------------------------------------------------- */

void FixMaxentRdf::update_means()
{
  //update the means from the current force component array
  for (int ibin = 0; ibin < nbin; ibin++)
  {
    means[ibin] += histall[ibin];
    means_sqrd[ibin] += histall[ibin]*histall[ibin];
    window_means[ibin] += window_histall[ibin];
    window_means_sqrd[ibin] += window_histall[ibin] * window_histall[ibin];
    average_energy_hist[ibin] += coupling[ibin] * window_histall[ibin];
    average_virial_hist[ibin] += virial_histall[ibin];
    average_force_hist[ibin] += force_histall[ibin];
  }
  average_boxvolume += boxvolume;

  means_norm++;
  naverage += nevery;
}

/* ---------------------------------------------------------------------- */

void FixMaxentRdf::update_coupling()
{
    std::vector<double> scaling(nbin, 0.0);
    std::vector<double> difference(nbin, 0.0);

    //zero the previous per distribution metrics
    mae = 0.0;
    average_bias_energy = 0.0;
    average_bias_virial = 0.0;
    average_bias_force = 0.0;
    double total_scaling = 0.0;

    average_boxvolume /= means_norm;

    for (int ibin = 0; ibin < nbin; ibin++)
    {
      means[ibin] /= means_norm;
      standdev[ibin] = std::sqrt((means_sqrd[ibin] / means_norm) - (means[ibin]*means[ibin]));
      window_means[ibin] /= means_norm;
      window_standdev[ibin] = std::sqrt((window_means_sqrd[ibin] / means_norm) - (window_means[ibin]*window_means[ibin]));
      average_energy_hist[ibin] /= means_norm;
      average_virial_hist[ibin] /= means_norm;
      average_force_hist[ibin] /= means_norm;

      // Calculate the difference between means and target at that bin
      difference[ibin] = means[ibin] - target[ibin];
      double abs_difference = std::fabs(difference[ibin]);
      mae += abs_difference;

      if (volume_flag)
      {
        if (scaling_mode == "expand") {
          if (average_virial_hist[ibin] < 0.0) {
            scaling[ibin] = difference[ibin] * volume_scaling_factor;
            total_scaling += abs_difference * volume_scaling_factor;
          } else {
            scaling[ibin] = difference[ibin];
            total_scaling += abs_difference;
          }
        } else if (scaling_mode == "contract") {
          if (average_virial_hist[ibin] > 0.0) {
            scaling[ibin] = difference[ibin] * volume_scaling_factor;
            total_scaling += abs_difference * volume_scaling_factor;
          } else {
            scaling[ibin] = difference[ibin];
            total_scaling += abs_difference;
          }
        }
      } else {
        scaling[ibin] = difference[ibin];
        total_scaling += abs_difference;
      }
    }

    for (int ibin = 0; ibin < nbin; ibin++)
    {
      coupling[ibin] -= learning_rate[ibin] * scaling[ibin] / total_scaling;

      //recalculate the bias energy since coupling ibinust changed
      average_bias_energy += average_energy_hist[ibin];
      average_bias_virial += average_virial_hist[ibin];
      average_bias_force += average_force_hist[ibin];
      //copy the current means vector over to the old verison of it
      old_means[ibin] = means[ibin];
      old_window_means[ibin] = window_means[ibin];
      old_average_energy_hist[ibin] = average_energy_hist[ibin];
      old_average_virial_hist[ibin] = average_virial_hist[ibin];
      old_average_force_hist[ibin] = average_force_hist[ibin];
      //zero the means for this element to be filled again
      means[ibin] = 0.0;
      means_sqrd[ibin] = 0.0;
      window_means[ibin] = 0.0;
      window_means_sqrd[ibin] = 0.0;
      average_energy_hist[ibin] = 0.0;
      average_virial_hist[ibin] = 0.0;
      average_force_hist[ibin] = 0.0;
    }

    mae /= static_cast<double>(nbin);

    //set the new dates for the next update and averaging steps
    naverage = update->ntimestep + nfreq + nequilibration - static_cast<bigint>(nrepeat-1)*nevery;
    nupdate = update->ntimestep + nfreq + nequilibration;

    //zero means norm since the averaging starts anew
    means_norm = 0.0;
}

/* ---------------------------------------------------------------------- */

template <typename T> int FixMaxentRdf::sgn(T val) {
    return (T(0) < val) - (val < T(0));
}

/* ---------------------------------------------------------------------- */

void FixMaxentRdf::post_force(int vflag)
{
  if (naverage == update->ntimestep)
  {
    update_means();
  }

  //check if there is no problem at zero timestep, check if all those arrays are actually needed
  if (nupdate == update->ntimestep)
  {
    update_coupling();

    //uncouple the bias data output from the update coupling ()
    //write the new data to the ouput
    if (me == 0 && update->ntimestep == noutput) {
      if (fp) {
        //write the maes and bias energies in the header
        fprintf(fp,"%li ",update->ntimestep);
        fprintf(fp,"%d",nbin);
        fprintf(fp,format,mae);
        fprintf(fp,format,average_bias_energy);
        fprintf(fp,format,average_bias_virial);
        fprintf(fp,format,average_bias_force);
        fmt::print(fp,"\n");

        //write the couplings to file
        for (int ibin = 0; ibin < nbin; ibin++)
        {
          fprintf(fp,"%d",ibin+1);
          fprintf(fp,format,bin_positions[ibin]);
          fprintf(fp,format,coupling[ibin]);
          fprintf(fp,format,old_means[ibin]);
          fprintf(fp,format,standdev[ibin]);
          fprintf(fp,format,old_window_means[ibin]);
          fprintf(fp,format,window_standdev[ibin]);
          fprintf(fp,format,old_average_energy_hist[ibin]);
          fprintf(fp,format,old_average_virial_hist[ibin]);
          fprintf(fp,format,old_average_force_hist[ibin]);
          fprintf(fp,"\n");
        }
        fflush(fp);
      }
      if (write_coupling_flag) {
        cfp = fopen(write_coupling_file,"w");
        if (cfp == nullptr)
          error->one(FLERR,"Cannot open couplings file to write to: {}", write_coupling_file, utils::getsyserror());
                  //write the couplings to file

        for (int ibin = 0; ibin < nbin; ibin++)
        {
          fprintf(cfp,format,coupling[ibin]);
        }
        fprintf(cfp,"\n");

        fflush(cfp);
        fclose(cfp);
      }
      noutput += outfreq;
    }
  }
}

/* ----------------------------------------------------------------------
   potential energy in Maxent field
------------------------------------------------------------------------- */

double FixMaxentRdf::compute_scalar()
{
  // only sum across procs one time
  //calculate the bias energy
  ebias = 0.0;
    for (int ibin = 0; ibin < nbin; ibin++)
    {
        ebias += histall[ibin]*coupling[ibin];
    }

  eflag = 1;
  return ebias;
}

/* ----------------------------------------------------------------------
   write Fix data to restart file
------------------------------------------------------------------------- */

void FixMaxentRdf::write_restart(FILE *fp)
{
  if (comm->me == 0) {
    int size = 8*nbin*sizeof(double)+2*sizeof(double)+3*sizeof(bigint);
    fwrite(&size,sizeof(int),1,fp);

    fwrite(&(coupling)[0],sizeof(double),nbin,fp);
    fwrite(&(means)[0],sizeof(double),nbin,fp);
    fwrite(&(means_sqrd)[0],sizeof(double),nbin,fp);
    fwrite(&(window_means)[0],sizeof(double),nbin,fp);
    fwrite(&(window_means_sqrd)[0],sizeof(double),nbin,fp);
    fwrite(&(average_energy_hist)[0],sizeof(double),nbin,fp);
    fwrite(&(average_virial_hist)[0],sizeof(double),nbin,fp);
    fwrite(&(average_force_hist)[0],sizeof(double),nbin,fp);

    fwrite(&average_boxvolume,sizeof(double),1,fp);
    fwrite(&means_norm,sizeof(double),1,fp);

    fwrite(&naverage,sizeof(bigint),1,fp);
    fwrite(&nupdate,sizeof(bigint),1,fp);
    fwrite(&noutput,sizeof(bigint),1,fp);
  }
}

/* ----------------------------------------------------------------------
   use selected state info from restart file to restart the Fix
------------------------------------------------------------------------- */

void FixMaxentRdf::restart(char *buf)
{
  auto list = (double *) buf;
  for (int ibin=0; ibin < nbin; ibin++)
  {
    coupling[ibin] = list[ibin];
    means[ibin] = list[nbin + ibin];
    means_sqrd[ibin] = list[2*nbin + ibin];
    window_means[ibin] = list[3*nbin + ibin];
    window_means_sqrd[ibin] = list[4*nbin + ibin];
    average_energy_hist[ibin] = list[5*nbin + ibin];
    average_virial_hist[ibin] = list[6*nbin + ibin];
    average_force_hist[ibin] = list[7*nbin + ibin];
  }

  average_boxvolume = list[8*nbin];
  means_norm = list[8*nbin + 1];

  auto intlist = (bigint *) list;
  naverage = intlist[8*nbin + 2];
  nupdate = intlist[8*nbin + 3];
  noutput = intlist[8*nbin + 4];
}
