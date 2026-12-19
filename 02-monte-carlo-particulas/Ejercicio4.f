       program dia4 
       implicit none

C     ---------------------------------------------------------------
C                  Declaración y lectura de variables
C     ---------------------------------------------------------------

       double precision L, Lz, betaA, Mcstep, R
       double precision x(100), y(100), z(100)
       double precision dz_bin
       double precision hist(100)
       integer nmc, nmed, nbinz, npart
       integer na1, na2
       integer i, j, k, h, ibin
       double precision z_centro
       double precision dx, dy, dz, r2
       logical solapamiento
       double precision rnd

       parameter(R=0.5d0)

       open(10, file='input4_4.dat')
       read(10,*) npart
       read(10,*) L
       read(10,*) Lz
       read(10,*) betaA
       read(10,*) nmc
       read(10,*) nmed
       read(10,*) Mcstep
       read(10,*) nbinz
       close(10)

       do ibin = 1, nbinz
         hist(ibin) = 0.0d0
       end do

       na1 = 0
       na2 = 0 
       dz_bin = Lz / dble(nbinz) 



C     ---------------------------------------------------------------
C         Gneración posicion inicial aleatoria y precalentamiento
C     ---------------------------------------------------------------   
       
       call init_random_seed()
       
       call init_pos(npart, x, y, z, L, Lz, R)
       
       
       
       do j = 1, nmc/2
         do h = 1, npart
           call random_number(rnd)
           k = int(rnd * dble(npart)) + 1
           call mover(k, npart, x, y, z, L, Lz, R, Mcstep, betaA, na1) 	
         end do
       end do 

C     ---------------------------------------------------------------
C                    Bucle Monte Carlo principal
C     ---------------------------------------------------------------
       

       do i = 1, nmed
         do j = 1, nmc/nmed
           do h = 1, npart
             call random_number(rnd)
             k = int(rnd * dble(npart)) + 1
             call mover(k, npart, x,y,z, L, Lz, R, Mcstep, betaA, na2) 
             !Se le dan los vectores enteros y no solo la particula que se mueve
           end do
         end do!Tras esto tenemos la psoicion de todas las particulas cuando se hace la primera medida
         
         do k = 1, npart
           ibin = int(z(k) / dz_bin) + 1 
           if (ibin .ge. 1 .and. ibin .le. nbinz) then 
             hist(ibin) = hist(ibin) + 1.0d0
           end if
         end do
       end do

C     ---------------------------------------------------------------
C       Escritura del histograma y cálculo de la tasa de aceptación
C     ---------------------------------------------------u------------
       
       open(30, file='histograma4_4.dat')
       do ibin = 1, nbinz
          z_centro = (dble(ibin) - 0.5d0) * dz_bin
          write(30, *) z_centro,
     +                 hist(ibin) / (dble(nmed) * (L * L) * dz_bin)
       end do
       close(30)
      
       write(*,*) 'Tasa precalentamiento:',
     +           real(na1) / real((nmc/2) * npart)
       write(*,*) 'Tasa bucle:', 
     +           real(na2) / real(nmed * (nmc/nmed) * npart)
       
       end program






C     ---------------------------------------------------------------
C                  Subrutina posición inicial aleatoria
C     ---------------------------------------------------------------

       subroutine init_pos(npart, x, y, z, L, Lz, R)
       implicit none
       integer npart, k, j
       double precision x(*), y(*), z(*)
       double precision L, Lz, R
       double precision dx, dy, dz, r2
       logical solapamiento
       double precision rnd
       
       do k = 1, npart
         solapamiento = .true.
         
         do while (solapamiento .eqv. .true.)
           call random_number(rnd)
           x(k) = rnd * L
           call random_number(rnd)
           y(k) = rnd * L
           call random_number(rnd)
           z(k) = R + rnd * (Lz - 2.0d0 * R)
           
          
           solapamiento = .false.
           do j = 1, k - 1
             dx = x(k) - x(j)
             dy = y(k) - y(j)
             dz = z(k) - z(j)

             
             if (dx .gt. L/2.0d0)  dx = dx - L
             if (dx .lt. -L/2.0d0) dx = dx + L
             if (dy .gt. L/2.0d0)  dy = dy - L
             if (dy .lt. -L/2.0d0) dy = dy + L
             
             r2 = dx*dx + dy*dy + dz*dz
             if (r2 .lt. 4.0d0 * R * R) then
               solapamiento = .true.
             end if
           end do

         end do
       end do
       
       return
       end subroutine init_pos
       

C     ---------------------------------------------------------------
C                  Subrutina mover
C     ---------------------------------------------------------------

       !Recibe el numero de part y la particula que que mov
       subroutine mover(k, npart, x, y, z, L, Lz, R, Mcstep, betaA, na)
       implicit none
       integer k, npart, na
       double precision x(*), y(*), z(*)
       double precision L, Lz, R, Mcstep, betaA
       double precision xf, yf, zf, dx, dy, dz, r2
       double precision rnd
       integer j
       logical solapamiento

       call random_number(rnd)
       dx = (2.0d0 * rnd - 1.0d0) * Mcstep
       call random_number(rnd)
       dy = (2.0d0 * rnd - 1.0d0) * Mcstep
       call random_number(rnd)
       dz = (2.0d0 * rnd - 1.0d0) * Mcstep
       
       xf = x(k) + dx
       yf = y(k) + dy
       zf = z(k) + dz

       !Estas son las condiciones de contorno
       if (xf .lt. 0.0d0) then 
       	xf = xf + L
       end if
       if (xf .gt. L) then 
       	xf = xf - L
       end if
       if (yf .lt. 0.0d0) then 
       	yf = yf + L
       end if
       if (yf .gt. L) then 
       	yf = yf - L
       end if
       
       !si no se cumple lo siguinte se llega al return y no se hace nada
       if (zf .gt. R .and. zf .lt. (Lz - R)) then
         
         
         solapamiento = .false.
         do j = 1, npart
           if (j .ne. k) then !para no comparar la particula consigo misma
             dx = xf - x(j)   !Aqui los dx son distancias entre particula
             dy = yf - y(j)
             dz = zf - z(j)
             
             !Se vuelven a plicar las condiciones de contorno
             if (dx .gt. L/2.0d0) dx = dx - L
             if (dx .lt. -L/2.0d0) dx = dx + L
             if (dy .gt. L/2.0d0) dy = dy - L
             if (dy .lt. -L/2.0d0) dy = dy + L
             
             r2 = dx*dx + dy*dy + dz*dz
             if (r2 .lt. 4.0d0 * R * R) then
               solapamiento = .true.
             end if
           end if
         end do  !este do es para ver si hay solapamiento
         
         ! Criterio de Metropolis solo si no hay solapamiento
         if (solapamiento .eqv. .false.) then
           call random_number(rnd)
           if (rnd .le. exp(-betaA * (zf - z(k)))) then
               x(k) = xf
               y(k) = yf
               z(k) = zf
               na = na + 1
           end if 
         end if

       end if 
       
       return
       end subroutine mover



c-------------------------subrutina para inicializar el generador de numeros aleatorios      
      subroutine init_random_seed()
      implicit none
      integer, allocatable :: seed(:)
      integer :: i, n, un, istat, dt(8), pid, t(2), s
      integer(8) :: count, tms

      call random_seed(size = n)
      allocate(seed(n))
! First try if the OS provides a random number generator
      open(newunit=un, file="/dev/urandom", access="stream",
     +  form="unformatted", action="read", status="old", iostat=istat)
      if (istat == 0) then
        read(un) seed
        close(un)
      else
! Fallback to XOR:ing the current time and pid. The PID is
! useful in case one launches multiple instances of the same
! program in parallel.
        call system_clock(count)
        if (count /= 0) then
          t = transfer(count, t)
        else
          call date_and_time(values=dt)
          tms = (dt(1) - 1970) * 365_8 * 24 * 60 * 60 * 1000 
     -         + dt(2) * 31_8 * 24 * 60 * 60 * 1000 
     -         + dt(3) * 24 * 60 * 60 * 60 * 1000 
     -         + dt(5) * 60 * 60 * 1000 
     -         + dt(6) * 60 * 1000 + dt(7) * 1000 
     -         + dt(8)
          t = transfer(tms, t)
        end if
        s = ieor(t(1), t(2))
        pid = getpid() + 1099279 ! Add a prime
        s = ieor(s, pid)
        if (n.ge.3) then
          seed(1) = t(1) + 36269
          seed(2) = t(2) + 72551
          seed(3) = pid
          if (n > 3) then
            seed(4:) = s + 37 * (/ (i, i = 0, n - 4) /)
          end if
        else
          seed = s + 37 * (/ (i, i = 0, n - 1 ) /)
        end if
      end if
      call random_seed(put=seed)
      end subroutine init_random_seed
