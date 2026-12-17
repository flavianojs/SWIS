! ===========================================================================
! two_magnon_Szz_new.f90
!
! Generalised two-magnon S^{alpha,beta}(q,omega) for multi-site,
! non-collinear magnetic structures.
!
! Physics
! -------
! The inelastic two-magnon dynamical correlation function is (derivation in
! the companion notes, extending Petsch et al. PRR 5, 033113 App. B):
!
!   S^{ab}_2mag(q,w) = 1/(2*N_BZ*naucell) * sum_{q1} sum_{r,r'}
!                      conj( F^a_{r,r'}(q,q1) ) * F^b_{r,r'}(q,q1)
!                      * delta( hbar*w - hbar*w_{q1,r} - hbar*w_{q2,r'} )
!
! per spin and in spin units (the same normalization as the one-magnon S^{ab}(q,w) written by
! compute_one_magnon_spectrum below), with q2 = q - q1 (mod reciprocal lattice) and the vertex
!
!   F^a_{r,r'}(q,q1) = - sum_nu  R^az_nu * F_nu(q) * exp(i*q.tau_nu)
!                      * conj[ U_{q1,nu,r} * V_{q2,nu,r'} + U_{q2,nu,r'} * V_{q1,nu,r} ]
!
! (supplement Eq. S18). It follows from S'^z = S - a^dagger a with a_{k} = U(k) b_{k} + V*(-k) b^dagger_{-k}
! and is invariant under a phase change of any eigenvector. The eigenvectors must be normalized,
! sum_nu |U|^2 - |V|^2 = 1 (bogoliubov_transf.f90).
!
! where:
!   a, b        = Cartesian lab-frame direction (x,y,z)
!   nu          = site index in the magnetic unit cell (1..naucell)
!   r, r'       = magnon branch indices (1..naucell)
!   R^az_nu     = (R_nu)_{a,z} = projection of lab axis 'a' onto the
!                 local spin direction at site nu  (from Rotmat)
!   F_nu(q)     = magnetic form factor at site nu  (= Uweight(nu))
!   tau_nu      = basis(nu,:) = position of site nu in unit cell
!   U_{q,nu,r}  = eigenvector(iq, 1, 1, nu, r)  [upper block, phys. mode]
!   V_{q,nu,r}  = eigenvector(iq, 2, 1, nu, r)  [lower block, phys. mode]
!
! The scalar S^zz used for output is the neutron-geometry-weighted trace:
!
!   S_2mag(q,w) = sum_{a,b} (delta_{ab} - q^a*q^b/|q|^2) * S^{ab}_2mag(q,w)
!
! For the collinear single-site limit (naucell=1):
!   R^zz = 1, F=1, tau=0, r=r'=1
!   => vertex = conj(U_{q1} V_{q2} + U_{q2} V_{q1})  (= u_q1*v_q2 + u_q2*v_q1
!      for real Bogoliubov coefficients)
!   => recovers Petsch et al. Eq. B6 with Z_2M = 1 (and 1/N_BZ per spin).
!
! Eigenvector storage convention (from spinwavesNonCol.f90):
!   evectorUnfol(1,1,nu,r) = rightevector(nu,            r) = U_{q,nu,r}
!   evectorUnfol(2,1,nu,r) = rightevector(nu + naucell,  r) = V_{q,nu,r}
! i.e. after the reshape into the 'eigenvector' local array:
!   U_{q,nu,r} = eigenvector(iq, 1, 1, nu, r)
!   V_{q,nu,r} = eigenvector(iq, 2, 1, nu, r)
!
! ===========================================================================


! ---------------------------------------------------------------------------
! subroutine two_magnon_tensor
!
! Core kernel: computes S^{ab}_2mag(q,omega) for ONE target q-point.
! Returns the full 3x3 tensor Szz_tensor(a,b,iomega).
! Called by the driver subroutines below.
! ---------------------------------------------------------------------------
subroutine two_magnon_tensor(kpointindex, nkBZ, evalues_BZ, evecR_BZ, &
                              kpoints_BZ, Stensor)
   use mod_global
!$ use omp_lib
   implicit none

   integer,          intent(in)  :: kpointindex          ! index in kpoints(:)
   integer,          intent(in)  :: nkBZ
   complex(kind=pc), intent(in)  :: evalues_BZ(nkBZ, twonaucell)
   complex(kind=pc), intent(in)  :: evecR_BZ(nkBZ, twonaucell, twonaucell)
   real(kind=pc),    intent(in)  :: kpoints_BZ(nkBZ, 3)
   real(kind=pc),    intent(out) :: Stensor(3, 3, nptomega)  ! S^{ab}(omega)

   ! Local variables
   integer  :: iq1, iq2, r, rp, nu, iomega, idx, a, b
   real(kind=pc)    :: kq(3), kq1(3), kq2(3)
   real(kind=pc)    :: omega_q1, omega_q2, omega_pair, d_omega
   real(kind=pc)    :: lorentz, local_pi
   complex(kind=pc) :: U_q1, V_q1, U_q2, V_q2
   complex(kind=pc) :: phase_nu, form_nu
   complex(kind=pc) :: bogoliubov_pair   ! V*_{q1,nu,r} U_{q2,nu,r'} + V*_{q2,nu,r'} U_{q1,nu,r}
   complex(kind=pc) :: Fvert(3)          ! F^a_{r,r'}(q,q1) for a=1,2,3
   real(kind=pc)    :: weight_ab         ! Re[ F^a * conj(F^b) ]

   ! Lookup of q2 = q - q1 on the BZ mesh. The mesh (kpointsinitialization, kpoint_mesh = .true.)
   ! is the regular grid  k = big_b1*i/nmesh + big_b2*j/nmesh + big_b3*l/nmesh,  i,j,l = 0..nmesh-1
   ! (big_b = reciprocal vectors of the magnetic supercell when plot_supercell_BZ = .true.).
   ! The eigenvectors are periodic in these vectors (Bloch sums without the basis phase), so q2 is
   ! reduced modulo big_b and rounded to the nearest grid point in fractional coordinates.
   integer :: nmesh, ng(3), gi(3)
   integer, allocatable :: mesh_index(:,:,:)
   real(kind=pc) :: to_frac(3,3), frac(3)

   ! Thread-private accumulator
   real(kind=pc), allocatable :: Stensor_local(:,:,:)

   ! Reshaped eigenvector for convenience:
   !   eigenvector(iq, block, pm, nu, r)
   !   block=1 -> upper (U), block=2 -> lower (V)
   !   pm=1    -> physical modes (cols 1..naucell)
   !   pm=2    -> negative-energy modes (cols naucell+1..twonaucell)
   complex(kind=pc) :: eigenvector(nkBZ, 2, 2, naucell, naucell)

   ! ---- index table of the regular BZ mesh --------------------------------
   ! frac = to_frac . k  gives k in units of big_b1, big_b2, big_b3 (k = M . frac, columns of M = big_b)
   to_frac = inv(reshape([big_b1, big_b2, big_b3], [3, 3]))
   nmesh = nint(real(nkBZ, pc)**(1.d0 / real(sum(dims), pc)))
   if (nmesh**sum(dims) /= nkBZ) then
      print "(a,i0,a)", " two_magnon_tensor: the BZ mesh (", nkBZ, " points) is not a regular nmesh^dim grid. Stopping."
      error stop
   end if
   ng = 1
   where (dims == 1) ng = nmesh
   allocate(mesh_index(0:ng(1)-1, 0:ng(2)-1, 0:ng(3)-1))
   mesh_index = 0
   do idx = 1, nkBZ
      frac = matmul(to_frac, kpoints_BZ(idx, :)) * real(ng, pc)
      if (any(abs(frac - nint(frac)) > 1.d-6)) then
         print "(a,i0,a)", " two_magnon_tensor: mesh point ", idx, " is not on the big_b grid. Stopping."
         error stop
      end if
      gi = modulo(nint(frac), ng)
      if (mesh_index(gi(1), gi(2), gi(3)) /= 0) then
         print "(a,i0,a)", " two_magnon_tensor: mesh point ", idx, " appears twice in the BZ mesh. Stopping."
         error stop
      end if
      mesh_index(gi(1), gi(2), gi(3)) = idx
   end do

   local_pi = 3.141592653589793d0
   d_omega  = (maxomega - minomega) / real(nptomega, pc)

   ! ---- reshape evecR_BZ into the 5-index array -------------------------
   eigenvector(:,1,1,:,:) = evecR_BZ(:, 1:naucell,           1:naucell)
   eigenvector(:,2,1,:,:) = evecR_BZ(:, 1+naucell:twonaucell, 1:naucell)
   eigenvector(:,1,2,:,:) = evecR_BZ(:, 1:naucell,           1+naucell:twonaucell)
   eigenvector(:,2,2,:,:) = evecR_BZ(:, 1+naucell:twonaucell, 1+naucell:twonaucell)

   Stensor = 0.d0
   kq = kpoints(kpointindex, :)   ! target q from the k-path

   ! print *, " kpoints = ", kpoints(:,1)/(2*pi) 
   ! print *, " kpoin_BZ= ", kpoints_BZ(:,1)/(2*pi)

   ! ======================================================================
   ! OpenMP parallel region: each thread accumulates its own Stensor_local
   ! ======================================================================
!$omp parallel default(none) &
!$omp& private(iq1, iq2, r, rp, nu, iomega, a, b, &
!$omp&         kq1, kq2, frac, gi, omega_q1, omega_q2, omega_pair, lorentz, &
!$omp&         U_q1, V_q1, U_q2, V_q2, phase_nu, form_nu, &
!$omp&         bogoliubov_pair, Fvert, weight_ab, Stensor_local) &
!$omp& shared(nkBZ, kpoints_BZ, evalues_BZ, eigenvector, kq, d_omega, &
!$omp&        nptomega, naucell, twonaucell, zero_toler, eta, Stensor, &
!$omp&        minomega, maxomega, local_pi, Uweight, &
!$omp&        basis, Rotmat, to_frac, ng, mesh_index)

   allocate(Stensor_local(3, 3, nptomega))
   Stensor_local = 0.d0

!$omp do schedule(dynamic, 10)
   do iq1 = 1, nkBZ

      kq1 = kpoints_BZ(iq1, :)

      ! ---- q2 = q - q1, reduced modulo big_b, nearest grid point -----------
      ! (q is in general not on the grid: q2 is then the grid point nearest to q - q1, i.e. q is
      !  effectively moved by at most half a mesh step)
      kq2  = kq - kq1
      frac = matmul(to_frac, kq2) * real(ng, pc)
      gi   = modulo(nint(frac), ng)
      iq2  = mesh_index(gi(1), gi(2), gi(3))

      ! ---- double loop over magnon branches r, r' ----------------------
      ! r  -> branch at q1
      ! rp -> branch at q2 (= r' in the equations above)
      ! For naucell=1 only r=rp=1 contributes (recovers single-site limit).
      do r = 1, naucell

         omega_q1 = dble(evalues_BZ(iq1, r)) + aimag(evalues_BZ(iq1, r))
         if (omega_q1 < zero_toler) cycle

         do rp = 1, naucell

            omega_q2 = dble(evalues_BZ(iq2, rp)) + aimag(evalues_BZ(iq2, rp))
            if (omega_q2 < zero_toler) cycle

            omega_pair = omega_q1 + omega_q2

            ! ---- generalised vertex F^a_{r,r'}(q,q1) -----------------
            ! Sum over sites nu, accumulating into Fvert(a) for a=1,2,3
            Fvert = (0.d0, 0.d0)

            do nu = 1, naucell

               ! U and V at (q1, nu, r) and (q2, nu, r')
               ! Convention: U = eigenvector(iq, 1, 1, nu, r)  [upper, physical]
               !             V = eigenvector(iq, 2, 1, nu, r)  [lower, physical]
               U_q1 = eigenvector(iq1, 1, 1, nu, r )
               V_q1 = eigenvector(iq1, 2, 1, nu, r )
               U_q2 = eigenvector(iq2, 1, 1, nu, rp)
               V_q2 = eigenvector(iq2, 2, 1, nu, rp)

               ! Symmetrised Bogoliubov pair amplitude for this site:
               !   V*_{q1,nu,r} U_{q2,nu,r'} + V*_{q2,nu,r'} U_{q1,nu,r}
               bogoliubov_pair = conjg( U_q1*V_q2 + U_q2*V_q1 )

               ! Structure factor for site nu:
               !   F_nu(q) * exp(i q . tau_nu)
               ! Uweight(nu) = magnetic form factor weight for site nu
               ! basis(nu,:) = position of site nu in the unit cell
               form_nu = Uweight(nu) * exp(ii * dot_product(kq, basis(nu,:)))

               ! Projection factor R^{az}_nu = Rotmat(nu, a, 3):
               !   the 'z' (= local spin direction) column of the rotation
               !   matrix at site nu, projected onto lab axis a.
               !   Rotmat(nu, 1:3, 1:3) where Rotmat(nu, a, b) = (e^b_nu)_a
               !   so Rotmat(nu, a, 3) = (e^z_nu)_a = component of the
               !   local longitudinal axis along lab direction a.
               do a = 1, 3
                  Fvert(a) = Fvert(a) - Rotmat(nu, a, 3) * form_nu * bogoliubov_pair
               end do

            end do ! nu

            ! ---- accumulate S^{ab} += Re[F^a * conj(F^b)] * Lorentzian
            do iomega = 1, nptomega
               lorentz = (eta / local_pi) / &
                  ((minomega + (real(iomega,pc)-0.5d0)*d_omega - omega_pair)**2 &
                   + eta**2)

               do a = 1, 3
                  do b = 1, 3
                     weight_ab = real(conjg(Fvert(a)) * Fvert(b), kind=pc)
                     Stensor_local(a, b, iomega) = Stensor_local(a, b, iomega) &
                                                   + weight_ab * lorentz
                  end do
               end do

            end do ! iomega

         end do ! rp
      end do ! r

   end do ! iq1
!$omp end do

!$omp critical
   Stensor(:,:,:) = Stensor(:,:,:) + Stensor_local(:,:,:)
!$omp end critical

   deallocate(Stensor_local)

!$omp end parallel

   deallocate(mesh_index)

   ! ---- normalisation: 1 / (2 * N_BZ * naucell) ------------------------
   ! The factor 2 accounts for double-counting of each physical pair
   ! (q1,r)+(q2,r') when the q1 sum covers the full BZ; 1/naucell gives the
   ! intensity per spin.
   Stensor = Stensor / (2.d0 * real(nkBZ, pc) * real(naucell, pc))

end subroutine two_magnon_tensor


! ---------------------------------------------------------------------------
! subroutine apply_neutron_polarisation
!
! Contracts the S^{ab} tensor with the neutron polarisation factor
! (delta_{ab} - q_hat_a * q_hat_b) to give the observable scalar S(q,omega).
!
!   S_obs(q,w) = sum_{a,b} (delta_{ab} - q^a q^b / |q|^2) * S^{ab}(q,w)
!
! If |q|=0 (Gamma point) returns the trace S^{aa}.
! ---------------------------------------------------------------------------
subroutine apply_neutron_polarisation(qhat, Stensor, Sobs)
   ! Sobs = sum_{ab} (delta_{ab} - qhat_a qhat_b) S^{ab}; qhat from polarisation_direction.
   use mod_global
   implicit none

   real(kind=pc), intent(in)  :: qhat(3)
   real(kind=pc), intent(in)  :: Stensor(3, 3, nptomega)
   real(kind=pc), intent(out) :: Sobs(nptomega)
   ! nptomega is taken directly from mod_global (not a dummy argument)

   integer       :: a, b, iomega
   real(kind=pc) :: polFac

   Sobs  = 0.d0
   do iomega = 1, nptomega
      do a = 1, 3
         do b = 1, 3
            ! polarisation factor: delta_{ab} - q_hat_a * q_hat_b
            if (a == b) then
               polFac = 1.d0 - qhat(a)*qhat(b)
            else
               polFac =      - qhat(a)*qhat(b)
            end if
            Sobs(iomega) = Sobs(iomega) + polFac * Stensor(a, b, iomega)
         end do
      end do
   end do


end subroutine apply_neutron_polarisation


! ---------------------------------------------------------------------------
! subroutine compute_two_magnon_spectrum_from_precomputed   [DRIVER]
!
! Loops over the k-path, calls two_magnon_tensor for each point,
! applies the neutron polarisation factor, and writes the output file.
!
! Called from spinwavesNonCol.f90 after reading the precomputed BZ mesh:
!
!   call compute_two_magnon_spectrum_from_precomputed(evecR_BZ, evalues_BZ, &
!                                                     kpoints_BZ, nkBZ)
! ---------------------------------------------------------------------------
subroutine compute_two_magnon_spectrum_from_precomputed(evecR_BZ, evalues_BZ, &
                                                         kpoints_BZ, nkBZ)
   use mod_global
!$ use omp_lib
   implicit none

   complex(kind=pc), intent(in) :: evecR_BZ(nkBZ, twonaucell, twonaucell)
   complex(kind=pc), intent(in) :: evalues_BZ(nkBZ, twonaucell)
   real(kind=pc),    intent(in) :: kpoints_BZ(nkBZ, 3)
   integer,          intent(in) :: nkBZ

   real(kind=pc), allocatable :: Stensor(:,:,:)   ! (3,3,nptomega)
   real(kind=pc), allocatable :: Sobs(:)           ! (nptomega)
   real(kind=pc) :: d_omega, path, omega_centre, kq(3), qhat(3)
   integer        :: i, iomega, ii_suf, jj_suf
!$ integer        :: nthreads
   character(len=70) :: fname, suffix

   ! ---- suffix for output filename (mirrors outputdata()) ---------------
   ii_suf = index(inputcardname, "_") + 1
   jj_suf = index(inputcardname, ".") - 1
   suffix = inputcardname(ii_suf:jj_suf)

   fname = "two_magnon_" // trim(suffix) // ".dat"
   open(unit=77, file=fname, status="replace")
   write(unit=77, fmt="(a)") &
      "# path(2pi/a)   omega_1   S_2mag(omega_1)   omega_2   S_2mag(omega_2) ...   [per spin, 1/meV]"

   allocate(Stensor(3, 3, nptomega))
   allocate(Sobs(nptomega))
   d_omega = (maxomega - minomega) / real(nptomega, pc)

!$ nthreads = omp_get_max_threads()
   write(*,"(a,i0,a)") "  naucell = ", naucell, " sites in magnetic unit cell"
!$ write(*,"(a,i0,a)") "  OpenMP threads available: ", nthreads
   write(*,"(a,i0,a,i0,a)") "  BZ mesh: ", nkBZ, " points;  k-path: ", effnkpt, " points"

   ! ---- main loop over k-path points ------------------------------------
   path = 0.d0
   do i = 1, effnkpt

      path = path + dkpoints(i)   ! accumulate before writing (matches outputdata)
      kq   = kpoints(i, :)

      ! Compute the full S^{ab}(q,omega) tensor
      call two_magnon_tensor(i, nkBZ, evalues_BZ, evecR_BZ, kpoints_BZ, Stensor)

      ! Contract with neutron polarisation factor
      call polarisation_direction(i, qhat)
      call apply_neutron_polarisation(qhat, Stensor, Sobs)

      ! Write path coordinate, then (omega_centre, Sobs) pairs
      write(unit=77, fmt="(f16.8)", advance="no") path / (2.d0*pi)
      do iomega = 1, nptomega
         omega_centre = minomega + (real(iomega,pc) - 0.5d0) * d_omega
         write(unit=77, fmt="(f16.8,es18.8)", advance="no") omega_centre, Sobs(iomega)
      end do
      write(unit=77, fmt=*)

      if (mod(i, max(effnkpt/10, 1)) == 0) &
         write(*,"(a,i3,a)") "  Two-magnon: ", i*100/effnkpt, "% done"

   end do

   close(77)
   write(*,"(2a)") "  Two-magnon spectrum written to: ", trim(fname)

   deallocate(Stensor, Sobs)

end subroutine compute_two_magnon_spectrum_from_precomputed


! ---------------------------------------------------------------------------
! subroutine compute_two_magnon_spectrum   [DRIVER — k-path as BZ mesh]
!
! Kept for backward compatibility. Uses the k-path itself as the BZ
! integration mesh (poor convergence — use the _from_precomputed driver
! with a proper uniform mesh for quantitative results).
! ---------------------------------------------------------------------------
subroutine compute_two_magnon_spectrum(evecR_all, evalues_all)
   use mod_global
   implicit none

   complex(kind=pc), intent(in) :: evecR_all(effnkpt, twonaucell, twonaucell)
   complex(kind=pc), intent(in) :: evalues_all(effnkpt, twonaucell)

   write(*,"(a)") "  WARNING: compute_two_magnon_spectrum uses the k-path as BZ mesh."
   write(*,"(a)") "  For quantitative results use compute_two_magnon_spectrum_from_precomputed"
   write(*,"(a)") "  with a dense uniform BZ mesh (kpoint_mesh=.true. pre-run)."

   call compute_two_magnon_spectrum_from_precomputed(evecR_all, evalues_all, &
                                                      kpoints, effnkpt)

end subroutine compute_two_magnon_spectrum


! ---------------------------------------------------------------------------
! subroutine polarisation_direction
!
! Unit vector qhat used in the neutron polarisation factor at k-point i:
! kpoints(i)/|kpoints(i)|, or, at q = 0 where the factor depends on the
! direction of approach, the direction of the nearest k-point with q /= 0
! (the direction of the path), so that the intensity is continuous there.
! ---------------------------------------------------------------------------
subroutine polarisation_direction(i, qhat)
   use mod_global
   implicit none
   integer,       intent(in)  :: i
   real(kind=pc), intent(out) :: qhat(3)
   integer :: j, step

   if (norm2(kpoints(i,:)) > 1.d-10) then
      qhat = kpoints(i,:) / norm2(kpoints(i,:))
      return
   end if
   do step = 1, effnkpt
      do j = i - step, i + step, 2*step
         if (j < 1 .or. j > effnkpt) cycle
         if (norm2(kpoints(j,:)) > 1.d-10) then
            qhat = kpoints(j,:) / norm2(kpoints(j,:))
            return
         end if
      end do
   end do
   qhat = [0.d0, 0.d0, 1.d0]   ! single k-point at q = 0: arbitrary direction
end subroutine polarisation_direction


! ---------------------------------------------------------------------------
! subroutine compute_one_magnon_spectrum
!
! One-magnon neutron intensity on the same energy bins, with the same Lorentzian,
! normalization (per spin, spin units) and polarisation factor as the two-magnon
! output, so that the two files can be added directly:
!
!   S_1mag(q,w) = 1/naucell * sum_r |qhat x X_r(q)|^2 * L(w - w_{q,r})
!   X^a_r(q)    = sum_nu F_nu sqrt(S_nu/2) exp(i q.tau_nu)
!                 * [ (R^ax_nu + i R^ay_nu) conj(U_{q,nu,r}) + (R^ax_nu - i R^ay_nu) conj(V_{q,nu,r}) ]
!
! from S_nu = R_nu S'_nu, S'^x = sqrt(S/2)(a + a^dagger), S'^y = -i sqrt(S/2)(a - a^dagger) and
! a_{k} = U(k) b_{k} + V*(-k) b^dagger_{-k} (main text Eq. 2, first term, divided by naucell).
! Uses the eigenvectors of the k points of the current run (path or mesh).
! Writes outputfiles/one_magnon_<suffix>.dat (same layout as two_magnon_<suffix>.dat) and
! outputfiles/sites_<suffix>.dat (site positions, local frames and spin lengths).
! ---------------------------------------------------------------------------
subroutine compute_one_magnon_spectrum(evecR_all, evalues_all)
   use mod_global
   implicit none

   complex(kind=pc), intent(in) :: evecR_all(effnkpt, twonaucell, twonaucell)
   complex(kind=pc), intent(in) :: evalues_all(effnkpt, twonaucell)

   real(kind=pc)    :: d_omega, path, omega_centre, kq(3), qhat(3), omega_r, weight, local_pi
   complex(kind=pc) :: X(3), phase, qX
   real(kind=pc), allocatable :: Sobs(:)
   integer :: i, r, nu, iomega, ii_suf, jj_suf
   character(len=100) :: fname, suffix

   ii_suf = index(inputcardname, "_") + 1
   jj_suf = index(inputcardname, ".") - 1
   suffix = inputcardname(ii_suf:jj_suf)

   local_pi = 3.141592653589793d0
   d_omega  = (maxomega - minomega) / real(nptomega, pc)
   allocate(Sobs(nptomega))

   ! site table, for independent checks of the intensities
   fname = "outputfiles/sites_" // trim(suffix) // ".dat"
   open(unit=79, file=fname, status="replace")
   write(unit=79, fmt="(a)") "# nu  tau_x tau_y tau_z  S_nu  R(1,1:3) R(2,1:3) R(3,1:3)   (columns of R: local x', y', z' = spin)"
   do nu = 1, naucell
      write(unit=79, fmt="(i5, 3f16.10, f12.6, 9f16.12)") nu, basis(nu,:), Si(nu), &
         Rotmat(nu,1,:), Rotmat(nu,2,:), Rotmat(nu,3,:)
   end do
   close(79)

   fname = "outputfiles/one_magnon_" // trim(suffix) // ".dat"
   open(unit=78, file=fname, status="replace")
   write(unit=78, fmt="(a)") &
      "# path(2pi/a)   omega_1   S_1mag(omega_1)   omega_2   S_1mag(omega_2) ...   [per spin, 1/meV]"

   path = 0.d0
   do i = 1, effnkpt
      path = path + dkpoints(i)
      kq   = kpoints(i, :)
      call polarisation_direction(i, qhat)

      Sobs = 0.d0
      do r = 1, naucell
         omega_r = dble(evalues_all(i, r)) + aimag(evalues_all(i, r))
         X = (0.d0, 0.d0)
         do nu = 1, naucell
            phase = Uweight(nu) * sqrt(Si(nu)/2.d0) * exp(ii * dot_product(kq, basis(nu,:)))
            X = X + phase * ( (Rotmat(nu,:,1) + ii*Rotmat(nu,:,2)) * conjg(evecR_all(i, nu, r)) &
                            + (Rotmat(nu,:,1) - ii*Rotmat(nu,:,2)) * conjg(evecR_all(i, nu+naucell, r)) )
         end do
         qX = sum(qhat * X)
         weight = ( sum(abs(X)**2) - abs(qX)**2 ) / real(naucell, pc)   ! |qhat x X|^2 / naucell
         if (weight == 0.d0) cycle
         do iomega = 1, nptomega
            omega_centre = minomega + (real(iomega,pc) - 0.5d0) * d_omega
            Sobs(iomega) = Sobs(iomega) + weight * (eta / local_pi) / ((omega_centre - omega_r)**2 + eta**2)
         end do
      end do

      write(unit=78, fmt="(f16.8)", advance="no") path / (2.d0*pi)
      do iomega = 1, nptomega
         omega_centre = minomega + (real(iomega,pc) - 0.5d0) * d_omega
         write(unit=78, fmt="(f16.8,es18.8)", advance="no") omega_centre, Sobs(iomega)
      end do
      write(unit=78, fmt=*)
   end do

   close(78)
   write(*,"(2a)") "  One-magnon spectrum written to: ", trim(fname)
   deallocate(Sobs)

end subroutine compute_one_magnon_spectrum
