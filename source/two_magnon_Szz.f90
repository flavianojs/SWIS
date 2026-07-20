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
! ===========================================================================
subroutine two_magnon_Szz(kpointindex, nkBZ, evalues_BZ, evecR_BZ, kpoints_BZ, Szz_hist)
   use mod_global
!$ use omp_lib
   implicit none

   integer,          intent(in)  :: kpointindex
   integer,          intent(in)  :: nkBZ
   complex(kind=pc), intent(in)  :: evalues_BZ(nkBZ, twonaucell)
   complex(kind=pc), intent(in)  :: evecR_BZ(nkBZ, twonaucell, twonaucell)
   real(kind=pc),    intent(in)  :: kpoints_BZ(nkBZ, 3)
   real(kind=pc),    intent(out) :: Szz_hist(nptomega)

   integer  :: iq1, iq2, r, iomega, idx, nu
   real(kind=pc) :: kq(3), kq1(3), kq2(3), diff(3)
   real(kind=pc) :: omega_q1, omega_q2, omega_pair, d_omega
   real(kind=pc) :: weight, lorentz, min_dist, dist
   complex(kind=pc) :: u_q1, v_q1, u_q2, v_q2, amp
   complex(kind=pc) :: vertex_sum
   complex(kind=pc) :: eigenvector(nkBZ,2,2,naucell,naucell)
   real(kind=pc), allocatable :: Szz_hist_local(:)
   real(kind=pc) :: local_pi

   local_pi = 3.141592653589793d0
   d_omega = (maxomega - minomega) / real(nptomega, pc)

   Szz_hist = 0.d0
   kq = kpoints(kpointindex, :)

   eigenvector(:,1,1,:,:) = evecR_BZ(:,1:naucell,1:naucell)
   eigenvector(:,2,1,:,:) = evecR_BZ(:,1+naucell:twonaucell,1:naucell)
   eigenvector(:,1,2,:,:) = evecR_BZ(:,1:naucell,1+naucell:twonaucell)
   eigenvector(:,2,2,:,:) = evecR_BZ(:,1+naucell:twonaucell,1+naucell:twonaucell)


!$omp parallel default(none) &
!$omp& private(iq1, iq2, r, iomega, idx, nu, kq1, kq2, diff, omega_q1, &
!$omp&         omega_q2, omega_pair, weight, lorentz, min_dist, dist, &
!$omp&         u_q1, v_q1, u_q2, v_q2, amp, vertex_sum, Szz_hist_local) &
!$omp& shared(nkBZ, kpoints_BZ, evalues_BZ, eigenvector, kq, d_omega, nptomega, &
!$omp&        naucell, twonaucell, zero_toler, eta, Szz_hist, dims, &
!$omp&        minomega, maxomega, local_pi, mu_s_array, Si, Uweight)

   allocate(Szz_hist_local(nptomega))
   Szz_hist_local = 0.d0

!$omp do schedule(dynamic, 10)
   do iq1 = 1, nkBZ
      kq1 = kpoints_BZ(iq1, :)

      ! q2 = q - q1, fold into first BZ
      kq2 = kq - kq1
      if (dims(1) == 1) kq2(1) = kq2(1) - nint(kq2(1))
      if (dims(2) == 1) kq2(2) = kq2(2) - nint(kq2(2))
      if (dims(3) == 1) kq2(3) = kq2(3) - nint(kq2(3))

      ! Find closest mesh point to kq2
      iq2 = 1
      diff = kpoints_BZ(1,:) - kq2
      if (dims(1) == 1) diff(1) = diff(1) - nint(diff(1))
      if (dims(2) == 1) diff(2) = diff(2) - nint(diff(2))
      if (dims(3) == 1) diff(3) = diff(3) - nint(diff(3))
      min_dist = norm2(diff)

      do idx = 2, nkBZ
         diff = kpoints_BZ(idx,:) - kq2
         if (dims(1) == 1) diff(1) = diff(1) - nint(diff(1))
         if (dims(2) == 1) diff(2) = diff(2) - nint(diff(2))
         if (dims(3) == 1) diff(3) = diff(3) - nint(diff(3))
         dist = norm2(diff)
         if (dist < min_dist) then
            min_dist = dist
            iq2 = idx
         end if
      end do

      if (min_dist > 1.d-3) cycle

      ! Loop over physical modes
      do r = 1, naucell
         omega_q1 = dble( evalues_BZ(iq1, r) ) + aimag( evalues_BZ(iq1, r) )
         omega_q2 = dble( evalues_BZ(iq2, r) ) + aimag( evalues_BZ(iq2, r) )

         if (omega_q1 < zero_toler .or. omega_q2 < zero_toler) cycle

         ! Calculate vertex with multi-site summation
         vertex_sum = (0.d0, 0.d0)
         
         ! Sum over all sites in the unit cell
         do nu = 1, naucell
            ! Extract u and v for each site
            ! u_q1 = evecR_BZ(iq1, nu,         r        )
            ! v_q1 = evecR_BZ(iq1, nu+naucell, r+naucell)
            ! u_q2 = evecR_BZ(iq2, nu,         r        )
            ! v_q2 = evecR_BZ(iq2, nu+naucell, r+naucell)
            u_q1 = eigenvector(iq1, 1, 1, nu, r)
            v_q1 = eigenvector(iq1, 2, 2, nu, r)
            u_q2 = eigenvector(iq2, 1, 1, nu, r)
            v_q2 = eigenvector(iq2, 2, 2, nu, r)         
            
            ! Add site contribution with form factor
            ! vertex_sum = vertex_sum + (u_q1*v_q2 + u_q2*v_q1)
            vertex_sum = vertex_sum + (u_q1*v_q2 + u_q2*v_q1) * mu_s_array(nu)
         end do
         
         ! Weight = |vertex_sum|^2
         weight = vertex_sum * conjg(vertex_sum)

         omega_pair = omega_q1 + omega_q2

         do iomega = 1, nptomega
            lorentz = (eta / local_pi) / &
                      ( (minomega + (real(iomega,pc)-0.5d0)*d_omega - omega_pair)**2 + eta**2 )
            Szz_hist_local(iomega) = Szz_hist_local(iomega) + weight * lorentz
         end do
      end do
   end do
!$omp end do

!$omp critical
   Szz_hist(:) = Szz_hist(:) + Szz_hist_local(:)
!$omp end critical

   deallocate(Szz_hist_local)

!$omp end parallel

   ! Normalize: 1/(2*N_BZ) * (1/naucell) for multi-site average
   Szz_hist = Szz_hist / (2.d0 * real(nkBZ, pc) * real(naucell, pc))

end subroutine two_magnon_Szz

subroutine two_magnon_Szz_multisite(kpointindex, nkBZ, evalues_BZ, evecR_BZ, kpoints_BZ, Szz_hist)
   use mod_global
!$ use omp_lib
   implicit none

   integer,          intent(in)  :: kpointindex
   integer,          intent(in)  :: nkBZ
   complex(kind=pc), intent(in)  :: evalues_BZ(nkBZ, twonaucell)
   complex(kind=pc), intent(in)  :: evecR_BZ(nkBZ, twonaucell, twonaucell)
   real(kind=pc),    intent(in)  :: kpoints_BZ(nkBZ, 3)
   real(kind=pc),    intent(out) :: Szz_hist(nptomega)

   integer  :: iq1, iq2, r, iomega, idx, nu, alpha
   real(kind=pc) :: kq(3), kq1(3), kq2(3), diff(3)
   real(kind=pc) :: omega_q1, omega_q2, omega_pair, d_omega
   real(kind=pc) :: weight, lorentz, min_dist, dist
   complex(kind=pc) :: u_q1, v_q1, u_q2, v_q2, amp
   complex(kind=pc) :: vertex_sum, form_factor
   complex(kind=pc) :: eigenvector(nkBZ,2,2,naucell,naucell)
   real(kind=pc), allocatable :: Szz_hist_local(:)
   real(kind=pc) :: local_pi

   local_pi = 3.141592653589793d0
   d_omega = (maxomega - minomega) / real(nptomega, pc)

   Szz_hist = 0.d0
   kq = kpoints(kpointindex, :)

   eigenvector(:,1,1,:,:) = evecR_BZ(:,1:naucell,1:naucell)
   eigenvector(:,2,1,:,:) = evecR_BZ(:,1+naucell:twonaucell,1:naucell)
   eigenvector(:,1,2,:,:) = evecR_BZ(:,1:naucell,1+naucell:twonaucell)
   eigenvector(:,2,2,:,:) = evecR_BZ(:,1+naucell:twonaucell,1+naucell:twonaucell)

!$omp parallel default(none) &
!$omp& private(iq1, iq2, r, iomega, idx, nu, alpha, kq1, kq2, diff, omega_q1, &
!$omp&         omega_q2, omega_pair, weight, lorentz, min_dist, dist, &
!$omp&         u_q1, v_q1, u_q2, v_q2, amp, vertex_sum, form_factor, Szz_hist_local) &
!$omp& shared(nkBZ, kpoints_BZ, evalues_BZ, eigenvector, kq, d_omega, nptomega, &
!$omp&        naucell, twonaucell, zero_toler, eta, Szz_hist, dims, &
!$omp&        minomega, maxomega, local_pi, mu_s_array, Si, Uweight, basis)

   allocate(Szz_hist_local(nptomega))
   Szz_hist_local = 0.d0

!$omp do schedule(dynamic, 10)
   do iq1 = 1, nkBZ
      kq1 = kpoints_BZ(iq1, :)

      ! q2 = q - q1, fold into first BZ
      kq2 = kq - kq1
      if (dims(1) == 1) kq2(1) = kq2(1) - nint(kq2(1))
      if (dims(2) == 1) kq2(2) = kq2(2) - nint(kq2(2))
      if (dims(3) == 1) kq2(3) = kq2(3) - nint(kq2(3))

      ! Find closest mesh point to kq2
      iq2 = 1
      diff = kpoints_BZ(1,:) - kq2
      if (dims(1) == 1) diff(1) = diff(1) - nint(diff(1))
      if (dims(2) == 1) diff(2) = diff(2) - nint(diff(2))
      if (dims(3) == 1) diff(3) = diff(3) - nint(diff(3))
      min_dist = norm2(diff)

      do idx = 2, nkBZ
         diff = kpoints_BZ(idx,:) - kq2
         if (dims(1) == 1) diff(1) = diff(1) - nint(diff(1))
         if (dims(2) == 1) diff(2) = diff(2) - nint(diff(2))
         if (dims(3) == 1) diff(3) = diff(3) - nint(diff(3))
         dist = norm2(diff)
         if (dist < min_dist) then
            min_dist = dist
            iq2 = idx
         end if
      end do

      if (min_dist > 1.d-3) cycle

      do r = 1, naucell
         omega_q1 = dble( evalues_BZ(iq1, r) ) + aimag( evalues_BZ(iq1, r) )
         omega_q2 = dble( evalues_BZ(iq2, r) ) + aimag( evalues_BZ(iq2, r) )

         if (omega_q1 < zero_toler .or. omega_q2 < zero_toler) cycle

         vertex_sum = (0.d0, 0.d0)
         
         do nu = 1, naucell
            ! Extract u and v
            u_q1 = eigenvector(iq1, 1, 1, nu, r)
            v_q1 = eigenvector(iq1, 2, 2, nu, r)
            u_q2 = eigenvector(iq2, 1, 1, nu, r)
            v_q2 = eigenvector(iq2, 2, 2, nu, r)


         ! evectorUnfol(1,1,:,:) = evecR_BZ(iq1, 1:naucell,1:naucell)
         ! evectorUnfol(2,1,:,:) = evecR_BZ(iq1, 1+naucell:twonaucell,1:naucell)
         ! evectorUnfol(1,2,:,:) = evecR_BZ(iq1, 1:naucell,1+naucell:twonaucell)
         ! evectorUnfol(2,2,:,:) = evecR_BZ(iq1, 1+naucell:twonaucell,1+naucell:twonaucell)
         
         ! u_q1 = evecR_BZ(iq1,         mu,         r)
         ! v_q1 = evecR_BZ(iq1, naucell+mu, naucell+r)
         ! u_q2 = evecR_BZ(iq2,         mu,         r)
         ! v_q2 = evecR_BZ(iq2, naucell+mu, naucell+r)
            
            
            ! Calculate form factor for this site
            ! This includes the exponential phase factor and magnetic moment
            ! For neutron scattering: F(q) = sum_i mu_i * exp(i*q*r_i)
            ! For two-magnon: we sum over sites with appropriate weights
            form_factor = Uweight(nu) * mu_s_array(nu) * exp(-ii*dot_product(kq, basis(nu,:)))
            
            ! Add site contribution with form factor
            vertex_sum = vertex_sum + (u_q1*v_q2 + u_q2*v_q1) * form_factor
         end do
         
         weight = vertex_sum * conjg(vertex_sum)

         omega_pair = omega_q1 + omega_q2

         do iomega = 1, nptomega
            lorentz = (eta / local_pi) / &
                      ( (minomega + (real(iomega,pc)-0.5d0)*d_omega - omega_pair)**2 + eta**2 )
            Szz_hist_local(iomega) = Szz_hist_local(iomega) + weight * lorentz
         end do
      end do
   end do
!$omp end do

!$omp critical
   Szz_hist(:) = Szz_hist(:) + Szz_hist_local(:)
!$omp end critical

   deallocate(Szz_hist_local)

!$omp end parallel

   ! Normalization: 1/(2*N_BZ)
   Szz_hist = Szz_hist / (2.d0 * real(nkBZ, pc))

end subroutine two_magnon_Szz_multisite

! ===========================================================================
! subroutine compute_two_magnon_spectrum
!
! DRIVER that is called ONCE, after the main k-point loop has completed and
! all eigenvalues/eigenvectors have been stored in rightevectorTOT/evaluesTOT.
!
! ===========================================================================
subroutine compute_two_magnon_spectrum(evecR_all, evalues_all)
   use mod_global
   implicit none

   complex(kind=pc), intent(in) :: evecR_all(effnkpt, twonaucell, twonaucell)
   complex(kind=pc), intent(in) :: evalues_all(effnkpt, twonaucell)

   real(kind=pc) :: Szz_hist(nptomega)
   real(kind=pc) :: d_omega, path, omega_centre
   integer        :: i, iomega, j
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
      call two_magnon_Szz(i, effnkpt, evalues_all, evecR_all, kpoints, Szz_hist)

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

end subroutine compute_two_magnon_spectrum


! ===========================================================================
! subroutine compute_two_magnon_spectrum_from_precomputed
!
! DRIVER that uses a precomputed BZ mesh of eigenvalues and eigenvectors and
! computes the two-magnon S^zz spectrum along the current k-point path.
!
! Call from spinwavesNonCol.f90 when 'load_eigen_data' is enabled:
!
!   call compute_two_magnon_spectrum_from_precomputed(rightevector_BZ, evalues_BZ, kpoints_BZ, nkBZ)
!
! ===========================================================================
subroutine compute_two_magnon_spectrum_from_precomputed(evecR_BZ, evalues_BZ, kpoints_BZ, nkBZ)
   use mod_global
!$ use omp_lib
   implicit none

   complex(kind=pc), intent(in) :: evecR_BZ(nkBZ, twonaucell, twonaucell)
   complex(kind=pc), intent(in) :: evalues_BZ(nkBZ, twonaucell)
   real(kind=pc),    intent(in) :: kpoints_BZ(nkBZ, 3)
   integer,          intent(in) :: nkBZ

   real(kind=pc), allocatable :: Szz_hist(:)
   real(kind=pc) :: d_omega, path, omega_centre
   integer        :: i, iomega, j
!$ integer        :: nthreads
   character(len=70) :: fname, suffix
   logical :: multi_site

   ! Check if we have multiple sites
   multi_site = (naucell > 1)
   if (multi_site) then
      write(*,"(a,i0,a)") "  Multi-site unit cell detected (", naucell, " sites)"
      write(*,"(a)") "  Using generalized two-magnon vertex with site summation"
   end if

   ! Derive the same suffix as outputdata() uses
   i = index(inputcardname, "_") + 1
   j = index(inputcardname, ".") - 1
   suffix = inputcardname(i:j)

   fname = "two_magnon_" // trim(suffix) // ".dat"
   open(unit=77, file=fname, status="replace")
   write(unit=77, fmt="(a)") &
      "# path(2pi/a)   omega_1(meV)  omega_2(meV) ...   S^zz_2mag(omega_1)  S^zz_2mag(omega_2) ..."

   allocate(Szz_hist(nptomega))
   d_omega = (maxomega - minomega) / real(nptomega, pc)

!$ nthreads = omp_get_max_threads()
!$ write(*,"(a,i0,a)") "  Two-magnon calculation using ", nthreads, " OpenMP threads"
   write(*,"(a,i0,a,i0,a)") "  Two-magnon calculation using ", nkBZ, " BZ points for ", effnkpt, " path points"

   path = 0.d0
   
   do i = 1, effnkpt
      if (i == 1) then
         path = 0.d0
      else
         path = path + dkpoints(i)
      end if

      ! Use the multi-site version if needed
      if (multi_site) then
         call two_magnon_Szz_multisite(i, nkBZ, evalues_BZ, evecR_BZ, kpoints_BZ, Szz_hist)
      else
         call two_magnon_Szz(i, nkBZ, evalues_BZ, evecR_BZ, kpoints_BZ, Szz_hist)
      end if

      ! Write results
      write(unit=77, fmt="(f16.8)", advance="no") path / (2.d0*pi)
      do iomega = 1, nptomega
         omega_centre = minomega + (real(iomega,pc) - 0.5d0) * d_omega
         write(unit=77, fmt="(2f16.8)", advance="no") omega_centre, Szz_hist(iomega)
      end do
      write(unit=77, fmt=*)

      if( mod(i, max(effnkpt/10, 1)) == 0 ) then
         write(*,"(a,i3,a)") "  Two-magnon: ", i*100/effnkpt, "% done"
      end if
   end do

   close(77)
   write(*,"(2a)") "  Two-magnon spectrum written to: ", trim(fname)

   deallocate(Szz_hist)

end subroutine compute_two_magnon_spectrum_from_precomputed
