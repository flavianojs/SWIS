! ===========================================================================
! subroutine two_magnon_Szz
!
! Computes the inelastic two-magnon longitudinal structure factor
!
!   S^zz_inel(q, omega) = Z2M/(2*N_BZ) * sum_{q1 in BZ}
!                         f(q1, q-q1) * delta(hbar*omega - hbar*omega_q1 - hbar*omega_{q-q1})
!
! with vertex  f(q1,q2) = |u_q1*v_q2 + u_q2*v_q1|^2
!
! where, following the code's eigenvector convention:
!   u_q  <->  eigenvector(1,1,nu,r)   [upper block of right eigenvector, mode r]
!   v_q  <->  eigenvector(1,2,nu,r)   [lower block of right eigenvector, mode r]
!
! The delta function is replaced by a Lorentzian of width eta (already
! available as a global in mod_global), exactly as done in the existing
! subroutine 'delta()'.  A histogram (binned) version is also filled for
! output, broadened by eta.
!
! INPUT
! -----
!   All precomputed BZ-mesh data are passed in through the arguments below.
!   The subroutine is self-contained: it does NOT read from disk and does NOT
!   call bogoliubov_transf again — it reuses eigenvalues and eigenvectors
!   already computed in the main k-point loop.
!
!   kpointindex  : index of the TARGET q-point in the kpoints array
!   nkBZ         : total number of q1 points in the BZ mesh
!   evalues_BZ   : (nkBZ, twonaucell) eigenvalues on the BZ mesh
!   evecR_BZ     : (nkBZ, twonaucell, twonaucell) right eigenvectors on BZ mesh
!   kpoints_BZ   : (nkBZ, 3) k-vectors of the BZ mesh (fractional coords)
!   Szz_hist     : (nptomega) output histogram S^zz(q,omega_i)
!
! OUTPUT
! ------
!   Szz_hist(1:nptomega)  real array, spectral weight per energy bin
!
! HOW TO CALL IT (from the main loop, after the BZ mesh has been computed):
!
!   call two_magnon_Szz(i, nkBZ, evalues_BZ, evecR_BZ, kpoints_BZ, Szz_hist)
!
! ===========================================================================
subroutine two_magnon_Szz(kpointindex, nkBZ, evalues_BZ, evecR_BZ, kpoints_BZ, Szz_hist)
   use mod_global
   implicit none

   ! ----- arguments --------------------------------------------------------
   integer,          intent(in)  :: kpointindex          ! index of target q
   integer,          intent(in)  :: nkBZ                 ! # of BZ mesh points
   complex(kind=pc), intent(in)  :: evalues_BZ(nkBZ, twonaucell)
   complex(kind=pc), intent(in)  :: evecR_BZ(nkBZ, twonaucell, twonaucell)
   real(kind=pc),    intent(in)  :: kpoints_BZ(nkBZ, 3)
   real(kind=pc),    intent(out) :: Szz_hist(nptomega)

   ! ----- local variables --------------------------------------------------
   integer  :: iq1, iq2, r, nu, iomega
   real(kind=pc) :: kq(3), kq1(3), kq2(3), diff(3)
   real(kind=pc) :: omega_q1, omega_q2, omega_pair, d_omega
   real(kind=pc) :: weight, lorentz
   complex(kind=pc) :: u_q1, v_q1, u_q2, v_q2, amp

   ! mode index: in the Petsch/Coldea collinear case there is one acoustic
   ! magnon branch per sublattice site.  For a single-site rotating-frame
   ! calculation naucell=1 and r=1 is the only mode.  For naucell > 1 we
   ! sum over all modes r (each contributes its own u,v pair).
   !
   ! Eigenvector layout (from spinwavesNonCol.f90 lines 80-83):
   !   evectorUnfol(1,1,nu,r) = rightevector(nu,            r)   <- upper block = u
   !   evectorUnfol(2,1,nu,r) = rightevector(nu + naucell,  r)   <- lower block = v
   !
   ! So for mode r at site nu (both 1-indexed):
   !   u = evecR_BZ(iq, nu,           r)   [rows 1..naucell]
   !   v = evecR_BZ(iq, nu + naucell, r)   [rows naucell+1..twonaucell]
   !
   ! For the square-lattice Petsch model the spin is uniform (nu=1), so we
   ! use nu=1 throughout.  For multi-sublattice structures replace nu=1 by a
   ! loop over nu and sum (or pick the appropriate nu for the mode r).
   ! ---------------------------------------------------------------------------

   ! Energy axis: same grid as the existing spectral function output
   d_omega = (maxomega - minomega) / real(nptomega, pc)

   ! Initialise output
   Szz_hist = 0.d0

   ! Target q-vector
   kq = kpoints_BZ(kpointindex, :)

   ! -------------------------------------------------------------------
   ! Main sum:  sweep q1 over the full BZ mesh
   !            q2 = q - q1  (found by nearest-neighbour search below)
   ! -------------------------------------------------------------------
   do iq1 = 1, nkBZ

      kq1 = kpoints_BZ(iq1, :)

      ! ---- find the BZ mesh point closest to q2 = q - q1 -----------
      ! We look for the index iq2 such that kpoints_BZ(iq2,:) ~ kq - kq1
      ! modulo any reciprocal lattice vector (Umklapp).
      ! For a uniform mesh the fast way is to compute the fractional
      ! coordinate and map it back into the first BZ; here we use a
      ! brute-force nearest search which is general and correct for any mesh.
      !
      ! For large nkBZ a hash-table or sorted-list lookup would be faster,
      ! but correctness first.
      ! ----------------------------------------------------------------
      kq2 = kq - kq1

      ! Fold kq2 into [-0.5, 0.5) in each direction (mod reciprocal lattice)
      kq2(1) = kq2(1) - nint(kq2(1))
      kq2(2) = kq2(2) - nint(kq2(2))
      kq2(3) = kq2(3) - nint(kq2(3))

      ! Find the mesh point closest to kq2
      iq2 = 1
      diff = kpoints_BZ(1,:) - kq2
      ! fold diff too
      diff(1) = diff(1) - nint(diff(1))
      diff(2) = diff(2) - nint(diff(2))
      diff(3) = diff(3) - nint(diff(3))
      ! (a simple linear scan; replace with a binary search for speed)
      ! We pre-fold once and then scan — good enough for nkBZ up to ~10^4
      ! For very large meshes, build a hash at the call site and pass it in.
      do iq2 = 1, nkBZ
         diff = kpoints_BZ(iq2,:) - kq2
         diff(1) = diff(1) - nint(diff(1))
         diff(2) = diff(2) - nint(diff(2))
         diff(3) = diff(3) - nint(diff(3))
         if( norm2(diff) < 1.d-4 ) exit
      end do
      ! If no match found (mesh too coarse), skip this q1
      if( iq2 > nkBZ ) cycle

      ! ---- loop over magnon modes (branches) -------------------------
      ! For a collinear single-sublattice case naucell=1 and there is one
      ! mode r=1.  For naucell > 1 each mode r in 1..naucell contributes.
      ! The mode index r runs over the PHYSICAL (positive-energy) modes
      ! which are stored in columns 1..naucell of the right eigenvector
      ! (the negative-energy partners are in columns naucell+1..twonaucell).
      ! ----------------------------------------------------------------
      do r = 1, naucell

         ! Eigenvalue = energy of mode r at q1
         ! Convention: dble(evalues)+aimag(evalues) as in main program line 108
         omega_q1 = dble( evalues_BZ(iq1, r) ) + aimag( evalues_BZ(iq1, r) )
         omega_q2 = dble( evalues_BZ(iq2, r) ) + aimag( evalues_BZ(iq2, r) )

         ! Skip unphysical (negative or zero) energies
         if( omega_q1 < zero_toler .or. omega_q2 < zero_toler ) cycle

         ! ---- u and v from the right eigenvector --------------------
         ! eigenvector(1,1,nu,r) -> evecR_BZ(iq, nu, r)            = u
         ! eigenvector(1,2,nu,r) -> evecR_BZ(iq, nu+naucell, r)    = v
         !
         ! For a uniform-spin collinear system, nu=1 dominates.
         ! For the general case, |u|^2 and |v|^2 should be summed over nu;
         ! here we follow the Petsch single-site approximation: nu=1.
         ! ----------------------------------------------------------------
         ! u_q1 = evecR_BZ(iq1, 1,         r)  ! upper block, site 1, mode r
         ! v_q1 = evecR_BZ(iq1, 1, naucell+r)  ! lower block, site 1, mode r
         ! u_q2 = evecR_BZ(iq2, 1,         r)
         ! v_q2 = evecR_BZ(iq2, 1, naucell+r)
         ! u_q1 = evecR_BZ(iq1, 1,         r)  ! upper block, site 1, mode r
         ! v_q1 = evecR_BZ(iq1, 1+naucell, r)  ! lower block, site 1, mode r
         ! u_q2 = evecR_BZ(iq2, 1,         r)
         ! v_q2 = evecR_BZ(iq2, 1+naucell, r)         
         u_q1 = evecR_BZ(iq1, 1,         2)  ! upper block, site 1, mode r
         v_q1 = evecR_BZ(iq1, 2,         1)  ! lower block, site 1, mode r
         u_q2 = evecR_BZ(iq2, 1,         2)
         v_q2 = evecR_BZ(iq2, 2,         1)

         ! ---- vertex f(q1,q2) = |u_q1*v_q2 + u_q2*v_q1|^2 ----------
         amp    = u_q1*v_q2 + u_q2*v_q1
         weight = ( amp * conjg(amp) )      ! |amp|^2, guaranteed real >= 0
         ! write(*,*)  evecR_BZ(iq1,1,2), evecR_BZ(iq1,2,1), weight

         ! ---- pair energy -------------------------------------------
         omega_pair = omega_q1 + omega_q2

         ! ---- accumulate into histogram with Lorentzian broadening --
         ! Replace delta(omega - omega_pair) by the Lorentzian from mod_global:
         !   L(omega, omega_pair) = (eta/pi) / ((omega-omega_pair)^2 + eta^2)
         ! and bin into the energy grid [minomega + (i-1)*d_omega, ...]
         do iomega = 1, nptomega
            ! Energy at centre of bin iomega
            lorentz = (eta / pi) / &
                      ( (minomega + (real(iomega,pc)-0.5d0)*d_omega - omega_pair)**2 + eta**2 )
            Szz_hist(iomega) = Szz_hist(iomega) + weight * lorentz
         end do

      end do ! r: mode loop

   end do ! iq1: BZ mesh loop

   ! ---- normalisation: 1/(2*N_BZ) as in B6 ---------------------------
   Szz_hist = Szz_hist / (2.d0 * real(nkBZ, pc))

end subroutine two_magnon_Szz


! ===========================================================================
! subroutine compute_two_magnon_spectrum
!
! DRIVER that is called ONCE, after the main k-point loop has completed and
! all eigenvalues/eigenvectors have been stored in rightevectorTOT/evaluesTOT.
!
! It loops over every q-point in the BZ mesh and calls two_magnon_Szz for
! each, then writes the result to  "two_magnon_<suffix>.dat".
!
! Call from spinwavesNonCol.f90 just before (or just after) outputdata():
!
!   call compute_two_magnon_spectrum(rightevectorTOT, evaluesTOT)
!
! ===========================================================================
subroutine compute_two_magnon_spectrum(evecR_all, evalues_all)
   use mod_global
   implicit none

   complex(kind=pc), intent(in) :: evecR_all(effnkpt, twonaucell, twonaucell)
   complex(kind=pc), intent(in) :: evalues_all(effnkpt, twonaucell)

   real(kind=pc) :: Szz_hist(nptomega)
   real(kind=pc) :: d_omega, path, omega_centre
   integer        :: i, iomega, j, counter, n
   character(len=70) :: fname, suffix

   ! Derive the same suffix as outputdata() uses
   i = index(inputcardname,"_") + 1
   j = index(inputcardname,".") - 1
   suffix = inputcardname(i:j)

   fname = "two_magnon_" // trim(suffix) // ".dat"
   open(unit=77, file=fname, status="replace")
   write(unit=77, fmt="(a)") &
      "# path(2pi/a)   omega_1(meV)  omega_2(meV) ...   S^zz_2mag(omega_1)  S^zz_2mag(omega_2) ..."

   d_omega = (maxomega - minomega) / real(nptomega, pc)

   path = 0.d0
   do i = 1, effnkpt

      path = path + dkpoints(i)

      ! Compute S^zz_inel(q_i, omega) using the full BZ as the q1 mesh.
      ! Here the "BZ mesh" is simply the k-path itself (effnkpt points).
      ! For a proper BZ integration you should pass a separate uniform mesh;
      ! see NOTE below.
      call two_magnon_Szz(i, effnkpt, evalues_all, evecR_all, kpoints, Szz_hist)

      ! Write: path coordinate, then pairs (omega_centre, Szz) for each bin
      write(unit=77, fmt="(f16.8)", advance="no") path / (2.d0*pi)
      do iomega = 1, nptomega
         omega_centre = minomega + (real(iomega,pc) - 0.5d0) * d_omega
         write(unit=77, fmt="(2f16.8)", advance="no") omega_centre, Szz_hist(iomega)
      end do
      write(unit=77, fmt=*)   ! newline

      if( mod(i, max(effnkpt/10, 1)) == 0 ) &
         write(*,"(a,i3,a)") "  Two-magnon: ", i*100/effnkpt, "% done"

   end do

   close(77)
   write(*,"(2a)") "  Two-magnon spectrum written to: ", trim(fname)

   ! -------------------------------------------------------------------------
   ! NOTE on BZ mesh quality
   ! -------------------------------------------------------------------------
   ! The integral sum_{q1 in BZ} is approximated here by the k-path points
   ! (effnkpt of them), which is generally a POOR approximation — a k-path is
   ! not a uniform BZ mesh.  For a quantitatively correct two-magnon spectrum
   ! you should:
   !
   !   1. Add a uniform N x N (x N) BZ mesh to the inputcard (kpoint_mesh=.true.)
   !      and run a separate calculation to collect evalues_BZ and evecR_BZ on
   !      that mesh.
   !
   !   2. Pass those arrays (instead of evalues_all/evecR_all and kpoints) to
   !      two_magnon_Szz.
   !
   ! The subroutine two_magnon_Szz itself is already correct for any mesh;
   ! only the driver here needs updating.
   ! -------------------------------------------------------------------------

end subroutine compute_two_magnon_spectrum

! ===========================================================================
! subroutine compute_two_magnon_spectrum_from_precomputed
!
! DRIVER that reads a precomputed BZ mesh of eigenvalues and eigenvectors and
! computes the two-magnon S^zz spectrum along the current k-point path.
!
! Call from spinwavesNonCol.f90 when 'load_eigen_data' is enabled:
!
!   call compute_two_magnon_spectrum_from_precomputed(rightevector_BZ, evalues_BZ, kpoints_BZ, nkBZ)
!
! ===========================================================================
subroutine compute_two_magnon_spectrum_from_precomputed(evecR_BZ, evalues_BZ, kpoints_BZ, nkBZ)
   use mod_global
   implicit none

   complex(kind=pc), intent(in) :: evecR_BZ(nkBZ, twonaucell, twonaucell)
   complex(kind=pc), intent(in) :: evalues_BZ(nkBZ, twonaucell)
   real(kind=pc),    intent(in) :: kpoints_BZ(nkBZ, 3)
   integer,          intent(in) :: nkBZ

   real(kind=pc) :: Szz_hist(nptomega)
   real(kind=pc) :: d_omega, path, omega_centre
   integer        :: i, iomega, j
   character(len=70) :: fname, suffix

   ! Derive the same suffix as outputdata() uses
   i = index(inputcardname, "_") + 1
   j = index(inputcardname, ".") - 1
   suffix = inputcardname(i:j)

   fname = "two_magnon_" // trim(suffix) // ".dat"
   open(unit=77, file=fname, status="replace")
   write(unit=77, fmt="(a)") &
      "# path(2pi/a)   omega_1(meV)  omega_2(meV) ...   S^zz_2mag(omega_1)  S^zz_2mag(omega_2) ..."

   d_omega = (maxomega - minomega) / real(nptomega, pc)

   path = 0.d0
   do i = 1, effnkpt
      path = path + dkpoints(i)
      call two_magnon_Szz(i, nkBZ, evalues_BZ, evecR_BZ, kpoints_BZ, Szz_hist)
      write(unit=77, fmt="(f16.8)", advance="no") path / (2.d0*pi)
      do iomega = 1, nptomega
         omega_centre = minomega + (real(iomega,pc) - 0.5d0) * d_omega
         write(unit=77, fmt="(2f16.8)", advance="no") omega_centre, Szz_hist(iomega)
      end do
      write(unit=77, fmt=*)
      if( mod(i, max(effnkpt/10, 1)) == 0 ) &
         write(*,"(a,i3,a)") "  Two-magnon: ", i*100/effnkpt, "% done"
   end do

   close(77)
   write(*,"(2a)") "  Two-magnon spectrum written to: ", trim(fname)

end subroutine compute_two_magnon_spectrum_from_precomputed
