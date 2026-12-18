# SWIS: Spin Wave and Inelastic Scattering

**SWIS** is a code package for computing **spin-wave dispersion** and **spin-polarized inelastic scattering spectra** of **noncollinear magnetic systems**.  
It was written and developed by **Flaviano José dos Santos**.

---

## Features
- Calculation of spin-wave dispersion for general noncollinear magnetic states.
- Computation of spin-polarized inelastic neutron scattering spectra.
- One-magnon and non-interacting two-magnon neutron cross sections on a common absolute scale, for magnetic supercells.
- Flexible setup for different lattice geometries and interaction parameters.
- Designed for research on frustrated magnets, complex spin textures, and more.

---

## Compilation

### Using the Intel fortran compiler (ifx)

Download SWIS and in the terminal, go inside of the code folder.

#### Option 1 - Using cmake:

```
mkdir build
cd build
cmake ../
make
```

If configurations is needed, you should modify "CMakeLists.txt".

#### Option 2 - Using make:

```
make clean
make
```

The executable will created inside of a "build" folder.

#### Option 3 - Manual compilation:

```
ifx -c mod_global.f90 -qmkl -fopenmp -llapack -lblas
ifx -c bogoliubov_transf.f90 -qmkl -fopenmp -llapack -lblas
ifx -c two_magnon_Szz.f90 -qmkl -fopenmp -llapack -lblas
ifx -c spinwavesNonCol.f90 -qmkl -fopenmp -llapack -lblas
ifx -o main.exe mod_global.o bogoliubov_transf.o two_magnon_Szz.o spinwavesNonCol.o -qmkl -fopenmp
```

---

## One- and two-magnon cross section

With `compute_two_magnon = .true.`, SWIS computes the one-magnon and the non-interacting two-magnon
(longitudinal) terms of the neutron cross section, per spin and on the same absolute scale, including
the polarization factor (no magnetic form factor). It takes two runs with the same inputcard, both with
`compute_two_magnon = .true.`:

1. **Mesh run**: `kpoint_mesh = .true.` and `npt_BZ = N`. SWIS diagonalizes the Hamiltonian on a mesh
   of N points along each dimension of the Brillouin zone of the magnetic (super)cell and stores the
   eigenvalues and eigenvectors in `eigen_data_file` (default `precomputed_eigen.dat`; it can take
   several GB for large supercells).
2. **Path run**: `kpoint_mesh = .false.`, with the path in `syptsMataux`. SWIS reads the stored mesh and
   writes, along the path,
   - `two_magnon_<suffix>.dat`: the two-magnon term,
   - `outputfiles/one_magnon_<suffix>.dat`: the one-magnon term on the same energy bins,
   - `outputfiles/sites_<suffix>.dat`: positions and local frames of the sites.

   The first column is the path coordinate, followed by (ω, S(ω)) pairs; S is per spin, in 1/meV,
   with a Lorentzian broadening of half-width `eta`. Integrated over energy and averaged over the
   Brillouin zone, the two terms give S(1 + 2ΔS) and ΔS(1 + ΔS) + |m|² per spin.

   Both terms require the bosonic normalization of the eigenvectors, so with `compute_two_magnon = .true.`
   (or `save_eigen_data = .true.`) the default of `paraunitary_norm` is `.true.` (see below).

## Changes in version 1.1.0

- New: one- and two-magnon cross sections on a common absolute scale (see above).
- New input flag `paraunitary_norm`. With `.true.`, the Bogoliubov eigenvectors are normalized to
  R†gR = g (bosonic normalization). The default is `.false.`, the behaviour of version 1.0.0, which uses
  eigenvectors of unit Euclidean norm, except with `compute_two_magnon = .true.` or
  `save_eigen_data = .true.`, where it is `.true.`. With unit Euclidean norm, the one-magnon intensities
  (`disp_unfol_*.dat`, `ine_intensities_*.dat`) of states with anomalous (pairing) terms, such as
  antiferromagnets and noncollinear states, are off by mode-dependent factors; set
  `paraunitary_norm = .true.` for these states. Magnon energies do not depend on the flag. States
  without anomalous terms, such as a collinear ferromagnet with the anisotropy axis along the spins,
  have the same intensities either way, except that with `.true.` zero-energy (Goldstone) modes are
  excluded from all intensities.
- The makefile and the manual compilation include `two_magnon_Szz.f90`.

## How to cite

If you use SWIS in your research, please cite **both** the code and the associated paper:

dos Santos, F. J., SWIS, Zenodo (2026)\
https://doi.org/10.5281/zenodo.25293749

dos Santos, F. J. et al., Phys. Rev. B 97, 024431 (2018)\
https://doi.org/10.1103/PhysRevB.97.024431

For the full theory, see also:

dos Santos, F. J., PhD Thesis, RWTH Aachen University & Forschungszentrum Jülich GmbH (2019)\
DOI: 10.18154/RWTH-2020-01879\
https://publications.rwth-aachen.de/record/782441

```bibtex
@misc{SWIS,
  author = {dos Santos, Flaviano Jos{\'e}},
  title  = {{SWIS}: spin waves and inelastic scattering of noncollinear magnets},
  year   = {2026},
  doi    = {10.5281/zenodo.25293749},
  url    = {https://github.com/flavianojs/SWIS}
}

@article{dosSantos2018,
  author  = {dos Santos, Flaviano Jos{\'e} and dos Santos Dias, Manuel and Guimar{\~a}es, Filipe Souza Mendes and Bouaziz, Juba and Lounis, Samir},
  title   = {Spin-resolved inelastic electron scattering by spin waves in noncollinear magnets},
  journal = {Phys. Rev. B},
  volume  = {97},
  pages   = {024431},
  year    = {2018},
  doi     = {10.1103/PhysRevB.97.024431}
}

@phdthesis{dos_santos_first-principles_2020,
	title = {First-principles study of collective spin excitations in noncollinear magnets},
	isbn = {978-3-95806-459-1},
	url = {https://publications.rwth-aachen.de/record/782441},
	doi = {10.18154/RWTH-2020-01879},
	school = {RWTH Aachen University},
	author = {dos Santos, Flaviano Jos{\'e}},
	year = {2020},
	note = {Number: RWTH-2020-01879},
}

```

## Contact
**Flaviano José Marchiori dos Santos, Dr. rer. nat.**\
Researcher at the Department of Theoretical Physics (COTEO)\
Brazilian Center for Research in Physics (CBPF)\
Ministry of Science, Technology, and Innovation (MCTI)\
Rua Dr.Xavier Sigaud, 150 - Urca, 22290-180, Rio de Janeiro - RJ, Brazil\
E-mail: flaviano@cbpf.br


## Installing Intel Fortran Compiler (ifx):

If this does not work, try to find instructions in the Intel website.

```
sudo apt update
sudo apt install curl
sudo cp /usr/share/keyrings/oneapi-archive-keyring.gpg /usr/share/keyrings/oneapi-archive-keyring.gpg_bkp
curl -Lo- https://apt.repos.intel.com/intel-gpg-keys/GPG-PUB-KEY-INTEL-SW-PRODUCTS.PUB | sudo gpg --dearmor -o /usr/share/keyrings/oneapi-archive-keyring.gpg
sudo tee /etc/apt/sources.list.d/oneAPI.list <<< "deb [signed-by=/usr/share/keyrings/oneapi-archive-keyring.gpg] https://apt.repos.intel.com/oneapi all main"
sudo apt update
sudo apt install intel-oneapi-compiler-fortran
source /opt/intel/oneapi/setvars.sh (also add that line on ~/.bashrc)
ifx --version
```

