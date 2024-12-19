.. index:: fix maxentrdf

fix maxentrdf command
=====================

Syntax
""""""

.. parsed-literal::

   fix ID group-ID maxentrdf RDFstart RDFend RDFbin Nevery Nrepeat Nfreq Nequil lr targetRDFfile file output.data keyword values ...

* ID, group-ID are documented in :doc:`fix <fix>` command
* maxentrdf = style name of this fix command
* RDFstart = start value of the RDF range
* RDFend = end value of the RDF range
* RDFbin = bin size of the RDF
* Nevery = use input values every this many timesteps
* Nrepeat = # of times to use input values for calculating averages
* Nfreq = calculate averages every this many timesteps
* Nequil = equilibarate system for this many timesteps before starting the averaging again
* lr = update rate :math:`\gamma`
* targetRDFfile = file containing the target RDF values in space seperated values

  .. parsed-literal::

     keyword = *file* or *append* or *outfreq* or *noheader*
               or *readcoupling* or *scaling* or *volume* or *readlr* or *writecoupling*
               or *elements*
       *file* arg = filename
         filename = filename to write bias data to
       *append* arg = filename
         filename = filename to append bias data to
       *outfreq* arg = Noutfreq
         Noutfreq = Frequency with which output is written
       *noheader* arg = None
         Do not write header to output file
       *readcoupling* arg = couplingfile
         couplingfile = name of the file containing the coupling values
       *volumescaling* args = *expand* or *contract* followed by *kappa*
         *expand* = counteracts a contraction
         *contract* = counteracts an expansion
         *kappa* = :math:`\kappa` scaling value between 0.0 and 1.0
       *readlr* arg = lrfilename
         lrfilename = name of the file containing the learning rates
       *writecoupling* arg = filename
         filename = name of the file the coupling is written to
       *elements* args = type1 type2 ... typeN
         type1 type2 ... typeN = chemical symbol of each atom type (see valid options below)


Examples
""""""""

.. code-block:: LAMMPS

   fix 1 all maxentrdf 0 7.95 0.05 10 100 1000 0 10.0 target-rdf.data file bias.data
   fix 2 all maxentrdf 0 8.00 0.08 10 10 100 0 5.0 rutile-targetrdf.data file bias.data outfreq 10 elements O Ti volumescaling expand 0.25
   fix 3 all maxentrdf 0 8.00 0.08 10 10 100 0 10.0 tip4p2005-rdf.data file bias.data outfreq 10 elements O H
   fix 4 all maxentrdf 0 14.00 0.07 10 100 1000 100 2.5 hexice-targetrdf.data file bias.data outfreq 10 elements O H

Description
"""""""""""

Iteratively bias the system by a target Radial Distribution Function (RDF) through the principle of maximum relative
entropy as described in :ref:`(Dammann) <Dammann>`.
A linear bias of the form

.. math::

  V = \sum_{b=1}^B \lambda_b g_{b}

is added to the potential energy of the system. :math:`g_{b}` can be interpreted
as the instantenous RDF of the MD system at the bin :math:`b`. The coupling parameters
:math:`\lambda_b` are determined iteratively through gradient descent. To determine
the total bias all contributions from all bins :math:`B` are added up.

----------

The radial distribution function (RDF) is determined by the *RDFstart*, *RDFend* and *RDFbin*
arguments. The *RDFstart* argument determines the staring bin position, the *RDFend* argument
determines the end bin position and the *RDFbin* argument determines the size of each bin.
The number of bins :math:`B` is determined by the calculating :math:`B=\rm{integer}((RDFend - RDFstart) / RDFbin)`. The
position of each bin returned as half the extension of the bin.

For example, if RDFstart=2.0, RDFend=10.0 and RDFbin=0.2 than there are 40 bins in the RDF
at the positions 2.1, 2.3, 2.5, ....., 7.9.

The *Nevery*, *Nrepeat*, and *Nfreq* arguments specify on what
timesteps the input values will be used in order to contribute to the
average.  The final averaged quantities are generated on timesteps
that are a multiple of *Nfreq*\ .  The average is over *Nrepeat*
quantities, computed in the preceding portion of the simulation every
*Nevery* timesteps.  *Nfreq* must be a multiple of *Nevery* and
*Nevery* must be non-zero even if *Nrepeat* is 1.
Also, the timesteps
contributing to the average value cannot overlap,
i.e. Nrepeat\*Nevery can not exceed Nfreq.

For example, if Nevery=2, Nrepeat=6, and Nfreq=100, then values on
timesteps 90,92,94,96,98,100 will be used to compute the final average
on timestep 100.  Similarly for timesteps 190,192,194,196,198,200 on
timestep 200, etc.  If Nrepeat=1 and Nfreq = 100, then no time
averaging is done; values are simply generated on timesteps
100,200,etc.

*Nequil* determine the number of time steps between the averaging of RDFs to equilibrate
the system to the new potential energies. For example Nequil=1000 means that after each
update of the bias potential there is an equilibration phase of 1000 times steps before
the averageing of the RDF restarts for the next bias update.

*lr* determines the update rate :math:`\gamma` in the gradient descent algorithm to
iteratively change the :math:`\lambda_b` values.

The *targetRDFfile* is a path to a simple text file containing space seperated values that determine
the target intensity of the RDF at each bin  :math:`\tilde{g}^{\rm target}_{b}`. Note that the number of intensities in the
targetRDFfile are supposed to be at the same position as the bins determined by *RDFstart*,
*RDFend* and *RDFbin*. More so the number of intensities has to be equal to the number of
bins defined by *RDFstart*, *RDFend* and *RDFbin*.

The arguments to the *file* or *append* keywords are a path to a file where the output will be
written or appendended to. Note that these two keywords are exclusive.

----------

Additional optional keywords:

With the keyword *outfreq* the output frequency, with which the output
is written to the output file, can be changed. If the keyword is not provided
the output is written to file with every update of the bias parameter.
The argument *Noutputfreq* acts as a factor to the output frequency. For example
if the parameters update occurs every 100 time steps and *Noutputfreq* equals 10
the output is written to file every 1000 timesteps.

The keyword *noheader* prevents a header to be written to the output file.

The keyword *readcoupling* takes a file path as argument. It is designed to overwrite
the coupling parameters :math:`\lambda_b` with the parameters contained in the file.
The parameters have to have the same number as there are bins in the RDF and have a
simple space seperated format.

The keyword *volumescaling* determines the magnitude of an optional scaling parameter :math:`\kappa_b`
to the to prevent strong changes in virial leading to a extensive contraction or expansion of the
biased system. As argument a string is expected that can either be "expand" or "contract" followed
by a value that should be between 0.0 and 1.0. If the *expand* keyword is provided every bin that contributes on
average negatively to the system virial is scaled by :math:`\kappa_b` reducing the change in bias for every
gradient descent update. This reduces the negative induced virial relative to the positive induced virial
counteracting the contraction. The *contract* keyword causes the opposite behavior.

The keyword *readlr* takes a file path as argument. By providing space seperated values in
the file with the same number of bins in the RDF every bin can be provided with an individual
update rate :math:`\gamma_b`.

The keyword *writecoupling* takes a file path as argument. At every output step the coupling
parameter :math:`\lambda_b` are written to the specified file. These coupling parameters can be used in other
again in simulation through the *readcoupling* keyword.

The *elements* keyword takes a list of chemical symbols which determine
the atomic scattering factors. The atomic scattering factors, :math:`f_\alpha`, accounts
for the reduction in diffraction intensity due to Compton scattering.
The analytical approximation of the atomic scattering factors that vary
for each atom type (type1 type2 ... typeN) and angle of diffraction
are used from from compute xrd. The analytic approximation is computed using
the formula :ref:`(Colliex) <Colliex2>`:

.. math::

   f_j\left ( \frac{sin(\theta)}{\lambda} \right )=\sum_{i}^{4}
   a_i exp\left ( -b_i \frac{sin^{2}(\theta)}{\lambda^{2}} \right )+c

Coefficients parameterized by :ref:`(Peng) <Peng2>` are assigned for each
atom type designating the chemical symbol and charge of each atom
type. Valid chemical symbols for compute xrd are:

+------+------+------+-------+------+
| H    | He1- | He   | Li    | Li1+ |
+------+------+------+-------+------+
| Be   | Be2+ | B    | C     | Cval |
+------+------+------+-------+------+
| N    | O    | O1-  | F     | F1-  |
+------+------+------+-------+------+
| Ne   | Na   | Na1+ | Mg    | Mg2+ |
+------+------+------+-------+------+
| Al   | Al3+ | Si   | Sival | Si4+ |
+------+------+------+-------+------+
| P    | S    | Cl   | Cl1-  | Ar   |
+------+------+------+-------+------+
| K    | Ca   | Ca2+ | Sc    | Sc3+ |
+------+------+------+-------+------+
| Ti   | Ti2+ | Ti3+ | Ti4+  | V    |
+------+------+------+-------+------+
| V2+  | V3+  | V5+  | Cr    | Cr2+ |
+------+------+------+-------+------+
| Cr3+ | Mn   | Mn2+ | Mn3+  | Mn4+ |
+------+------+------+-------+------+
| Fe   | Fe2+ | Fe3+ | Co    | Co2+ |
+------+------+------+-------+------+
| Co   | Ni   | Ni2+ | Ni3+  | Cu   |
+------+------+------+-------+------+
| Cu1+ | Cu2+ | Zn   | Zn2+  | Ga   |
+------+------+------+-------+------+
| Ga3+ | Ge   | Ge4+ | As    | Se   |
+------+------+------+-------+------+
| Br   | Br1- | Kr   | Rb    | Rb1+ |
+------+------+------+-------+------+
| Sr   | Sr2+ | Y    | Y3+   | Zr   |
+------+------+------+-------+------+
| Zr4+ | Nb   | Nb3+ | Nb5+  | Mo   |
+------+------+------+-------+------+
| Mo3+ | Mo5+ | Mo6+ | Tc    | Ru   |
+------+------+------+-------+------+
| Ru3+ | Ru4+ | Rh   | Rh3+  | Rh4+ |
+------+------+------+-------+------+
| Pd   | Pd2+ | Pd4+ | Ag    | Ag1+ |
+------+------+------+-------+------+
| Ag2+ | Cd   | Cd2+ | In    | In3+ |
+------+------+------+-------+------+
| Sn   | Sn2+ | Sn4+ | Sb    | Sb3+ |
+------+------+------+-------+------+
| Sb5+ | Te   | I    | I1-   | Xe   |
+------+------+------+-------+------+
| Cs   | Cs1+ | Ba   | Ba2+  | La   |
+------+------+------+-------+------+
| La3+ | Ce   | Ce3+ | Ce4+  | Pr   |
+------+------+------+-------+------+
| Pr3+ | Pr4+ | Nd   | Nd3+  | Pm   |
+------+------+------+-------+------+
| Pm3+ | Sm   | Sm3+ | Eu    | Eu2+ |
+------+------+------+-------+------+
| Eu3+ | Gd   | Gd3+ | Tb    | Tb3+ |
+------+------+------+-------+------+
| Dy   | Dy3+ | Ho   | Ho3+  | Er   |
+------+------+------+-------+------+
| Er3+ | Tm   | Tm3+ | Yb    | Yb2+ |
+------+------+------+-------+------+
| Yb3+ | Lu   | Lu3+ | Hf    | Hf4+ |
+------+------+------+-------+------+
| Ta   | Ta5+ | W    | W6+   | Re   |
+------+------+------+-------+------+
| Os   | Os4+ | Ir   | Ir3+  | Ir4+ |
+------+------+------+-------+------+
| Pt   | Pt2+ | Pt4+ | Au    | Au1+ |
+------+------+------+-------+------+
| Au3+ | Hg   | Hg1+ | Hg2+  | Tl   |
+------+------+------+-------+------+
| Tl1+ | Tl3+ | Pb   | Pb2+  | Pb4+ |
+------+------+------+-------+------+
| Bi   | Bi3+ | Bi5+ | Po    | At   |
+------+------+------+-------+------+
| Rn   | Fr   | Ra   | Ra2+  | Ac   |
+------+------+------+-------+------+
| Ac3+ | Th   | Th4+ | Pa    | U    |
+------+------+------+-------+------+
| U3+  | U4+  | U6+  | Np    | Np3+ |
+------+------+------+-------+------+
| Np4+ | Np6+ | Pu   | Pu3+  | Pu4+ |
+------+------+------+-------+------+
| Pu6+ | Am   | Cm   | Bk    | Cf   |
+------+------+------+-------+------+

Output info
"""""""""""

The ouput of the maxentrdf fix is written to the specified output file.
It contains a header row with the:

1. Timestep at time of output
2. Number of bins :math:`B`
3. Current mean-absolute-error :math:`MAE = \frac{1}{B} \sum^{B}_{b=1} | \tilde{g}^{\rm target}_{b} - \langle g_{b} \rangle |`
4. Average bias energy :math:`\langle V_b \rangle =\sum^{B}_{b=1} \langle V^b_{\rm bias} \rangle`
5. Average bias virial :math:`\langle T_{\rm bias} \rangle = \sum^{B}_{b=1} \langle T^b_{\rm bias} \rangle`
6. Average bias force :math:`\langle F_{\rm bias} \rangle = \sum_{b=1}^B \langle F^b_{\rm bias} \rangle`

The header row is followed by several columns with :math:`B` rows containing:

1. Row number
2. Bin position associated with the row number :math:`r_b`
3. Coupling parameter associated to the bin :math:`\lambda_b`
4. Average RDF intensity at this bin as calculated with delta distributions
5. Standard deviation of the RDF intensity at this bin as calculated with delta distributions
6. Average RDF intensity of that bin as calculated with rectengular kernel functions :math:`\langle g_{b} \rangle`
7. Standard deviation of the RDF intensity of that bin as calculated with rectengular kernel functions
8. Average bias energy per bin :math:`\langle V^b_{\rm bias} \rangle = \lambda_b \langle g_{b} \rangle`
9. Average bias virial per bin :math:`\langle T^b_{\rm bias} \rangle = \langle \frac{ 1 }{ d n^2(n-1)} \sum^{n}_{i} \sum^{n-1}_{j \neq i} \hat{F}^{b}_{ij} r_{ij} \rangle`
10. Average bias force per bin :math:`\langle F^b_{\rm bias} \rangle = \langle \frac{ 1 }{ d n^2(n-1)} \sum^{n}_{i} \sum^{n-1}_{j \neq i} \hat{F}^{b}_{ij} \rangle`

Restart
"""""""""""""""""""""""""""""""""""""""""""""""""""""""""""

All the relevant infors to continue the fix are written to the :doc:`binary restart files <restart>`.
relevant infos.  None of the :doc:`fix_modify <fix_modify>` options are relevant to this fix.

Restrictions
""""""""""""
Currently the fix only selects atoms from the group-ID. Therefore, it is not possible to only bias
unequal atom type pairs, e.g. for a system with 3 atom types providing the fix with group-ID containing
types 1 and 2 would calculate the RDF from and bias the types 1-1, 1-2, 2-2 collectively. Only biasing
by types 1-2 is currently not possible.

Related commands
""""""""""""""""

Default
"""""""

.. _Dammann:

**(Dammann)**

.. _Colliex2:

**(Colliex)** Colliex et al. International Tables for Crystallography
Volume C: Mathematical and Chemical Tables, 249-429 (2004).

.. _Peng2:

**(Peng)** Peng, Ren, Dudarev, Whelan, Acta Crystallogr. A, 52, 257-76
(1996).
