subroutine bogoliubov_transf(kpointindex,hamiltonian,evalues,leftevector,rightevector)
   use mod_global
   implicit none
   integer, intent(in) :: kpointindex
   complex(kind=pc), intent(inout) :: hamiltonian(twonaucell,twonaucell), evalues(twonaucell), leftevector(twonaucell,twonaucell), rightevector(twonaucell,twonaucell)
   complex(kind=pc) :: auxevector(twonaucell,twonaucell), diagonal(twonaucell,twonaucell), number
   real(kind=pc) :: summation
   character(len=10) :: format = 'f14.10'
   integer :: i, j

   ! zgeev returns eigenvectors of unit Euclidean norm. With paraunitary_norm, rescale them (and
   ! g-orthogonalize degenerate ones) so that R^dagger g R = diag(+-1), the normalization required for
   ! bosonic operators. Without it, the eigenvectors are used as in version 1.0.0.
   if(paraunitary_norm) call paraunitary_normalization(kpointindex,evalues,rightevector)

   leftevector = trimatmul( g , trp_cjg(rightevector), g )

   return
 
   ! Renormalizing the eigenvectors
   diagonal = matmul( leftevector , rightevector )

   do j=1, twonaucell
      if( abs(diagonal(j,j)) .GE. zero_toler ) then
         number = 1.0d0/sqrt(diagonal(j,j))
      else
         number = 1.0d0
      end if
      rightevector(:,j) = number*rightevector(:,j)
      leftevector(j,:) = number*leftevector(j,:)
   end do
   
   hamiltonian(naucell+1:twonaucell,:) = -hamiltonian(naucell+1:twonaucell,:)

   if(toprint) then
      auxevector(:,1) = real(evalues)
      auxevector(:,2) = aimag(evalues)
      call printmatrix("Eigenvalues of Dmatrix"//new_line('a')//"  Re          Im", real(auxevector(:,1:2)), format)
      call printmatrix("Rightevector", real(rightevector), format)

      diagonal = matmul( leftevector, rightevector )
      call printmatrix("L.R", real(diagonal), format)

      diagonal = trimatmul( trp_cjg(rightevector) , hamiltonian, rightevector )
      call printmatrix("R+.H.R",  real(diagonal), format)

      diagonal = trimatmul( trp_cjg(rightevector), g, rightevector)
      call printmatrix("R+.g.R",  real(diagonal), format)
      diagonal = trimatmul(rightevector , g, trp_cjg(rightevector))
      call printmatrix("R.g.R+",  real(diagonal), format)

      ! pause
      return
   end if

   ! R+.H.R
   diagonal = trimatmul( trp_cjg(rightevector) , hamiltonian, rightevector )
   do i=1, twonaucell
      if( abs( diagonal(i,i) - abs(evalues(i)) ) > zero_toler ) then
         print *, "Bogoliubov Transformation failed. Diagonal of R+.H.R is not equal to the eigenvalues:" 
         print *, "i: ", i, " diagonal(i,i)= ", diagonal(i,i),  " |evalues(i)|= ", abs(evalues(i)), " k point = ", kpointindex, ". Stopping..."
         stop
      end if
      diagonal(i,i) = 0.d0
   end do

   summation = sum(abs(diagonal))
   if( summation > zero_toler ) then
      print '(a,f12.8,a,i0,a)', "Bogoliubov Transformation failed. R+.H.R is not diagonal. Sum of off-diagonal elements= ", summation, " > 0  |  k point = ", kpointindex, ". Stopping..."
      stop
   end if

   ! R.g.R+
   diagonal = trimatmul(rightevector , g, trp_cjg(rightevector))
   summation = sum(abs(diagonal-g))
   if( summation > zero_toler ) then
      print '(a,f12.8,a,i0,a)', "Bogoliubov Transformation failed: R^+.g.R - g = ", summation, " > 0  |  k point = ", kpointindex, ". Stopping..."
      stop
   end if

   return

end subroutine bogoliubov_transf

subroutine paraunitary_normalization(kpointindex,evalues,rightevector)
   ! Normalizes the eigenvectors of D(k) = g H(k) so that R^dagger g R = diag(+-1).
   !
   ! Eigenvectors with different eigenvalues are already g-orthogonal. Eigenvectors within a set of
   ! degenerate eigenvalues (contiguous after 'sort') are not: for each such set the g-overlap matrix
   ! M = R_s^dagger g R_s (Hermitian) is diagonalized, M = W lambda W^dagger, and R_s is replaced by
   ! R_s W |lambda|^(-1/2). A single (non-degenerate) eigenvector is simply divided by sqrt(|lambda|).
   ! Zero-energy (Goldstone) modes, |E| < goldstone_toler * max|E|, cannot be normalized: their g-norm
   ! vanishes as E -> 0 and 1/sqrt(g-norm) diverges. Their eigenvectors are set to zero, which removes
   ! them from the one- and two-magnon intensities, and they are reported. Any other direction with
   ! |lambda| < norm_toler is left with unit Euclidean norm and reported.
   use mod_global
   implicit none
   integer, intent(in) :: kpointindex
   complex(kind=pc), intent(in) :: evalues(twonaucell)
   complex(kind=pc), intent(inout) :: rightevector(twonaucell,twonaucell)
   real(kind=pc), parameter :: deg_toler = 1.d-7    ! relative energy tolerance for degeneracy
   real(kind=pc), parameter :: norm_toler = 1.d-8   ! smallest |g-norm| that is normalized
   real(kind=pc), parameter :: goldstone_toler = 1.d-3   ! relative energy below which a mode is a Goldstone mode
   real(kind=pc) :: energies(twonaucell), gdiag(twonaucell), scale_e, lambda(twonaucell), rwork(3*twonaucell)
   complex(kind=pc) :: block(twonaucell,twonaucell), overlap(twonaucell,twonaucell), work(64*twonaucell)
   integer :: i, j1, j2, m, info

   energies = dble(evalues) + aimag(evalues)   ! same key as used by 'sort'
   scale_e = max(maxval(abs(energies)), tiny(1.d0))
   do i = 1, twonaucell
      gdiag(i) = dble(g(i,i))
   end do

   j1 = 1
   do while( j1 <= twonaucell )
      ! degenerate set: columns j1..j2
      j2 = j1
      do while( j2 < twonaucell )
         if( abs(energies(j2+1) - energies(j1)) > deg_toler*scale_e ) exit
         j2 = j2 + 1
      end do
      m = j2 - j1 + 1

      if( abs(energies(j1)) < goldstone_toler*scale_e ) then
         rightevector(:,j1:j2) = (0.d0,0.d0)
         do i = j1, j2
            print '(a,i0,a,i0,a,es10.3,a)', " paraunitary_normalization: k point ", kpointindex, ", mode ", i, &
                  ": energy ", energies(i), " is a zero-energy (Goldstone) mode; excluded."
         end do
         j1 = j2 + 1
         cycle
      end if

      ! g-overlap matrix of the set, M = R_s^dagger g R_s, made exactly Hermitian
      do i = 1, m
         block(:,i) = gdiag(:) * rightevector(:,j1+i-1)
      end do
      overlap(1:m,1:m) = matmul( transpose(conjg(rightevector(:,j1:j2))), block(:,1:m) )
      overlap(1:m,1:m) = 0.5d0*( overlap(1:m,1:m) + transpose(conjg(overlap(1:m,1:m))) )

      if( m == 1 ) then
         lambda(1) = dble(overlap(1,1))
         overlap(1,1) = (1.d0,0.d0)
      else
         call zheev('V', 'U', m, overlap(1:m,1:m), m, lambda(1:m), work, size(work), rwork, info)
         if( info /= 0 ) then
            print *, "paraunitary_normalization: zheev failed, info = ", info, " k point = ", kpointindex, ". Stopping..."
            stop
         end if
      end if

      ! R_s <- R_s W |lambda|^(-1/2)
      block(:,1:m) = matmul( rightevector(:,j1:j2), overlap(1:m,1:m) )
      do i = 1, m
         if( abs(lambda(i)) >= norm_toler ) then
            block(:,i) = block(:,i) / sqrt(abs(lambda(i)))
         else
            print '(a,i0,a,i0,a,es10.3,a,es10.3,a)', " paraunitary_normalization: k point ", kpointindex, ", mode ", j1+i-1, &
                  ": |g-norm| = ", abs(lambda(i)), " (energy ", energies(j1+i-1), ") is null; left unnormalized."
         end if
      end do
      rightevector(:,j1:j2) = block(:,1:m)

      j1 = j2 + 1
   end do

end subroutine paraunitary_normalization
