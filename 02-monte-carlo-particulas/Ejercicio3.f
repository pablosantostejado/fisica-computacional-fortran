       program dia3 
        implicit none

C     ---------------------------------------------------------------
C                  Declaración y lectura de variables
C     ---------------------------------------------------------------

        double precision L, Lz, betaA, Mcstep, R
        double precision x(100), y(100), z(100)
        double precision dz_bin
        double precision hist(100)
        integer nmc,nmed,nbinz,npart
        integer na1, na2
        integer i,j,k,h, ibin
        double precision Z_norm, z_centro, rho_th
        double precision rnd



        parameter(R=0.5d0)

        open(10, file='input.dat')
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
        dz_bin = Lz / dble(nbinz) !establece la anchura de los bins
        
C     ---------------------------------------------------------------
C         Gneración posicion inicial aleatoria y precalentamiento
C     ---------------------------------------------------------------     
        
        call init_random_seed()
        
        
	      do k=1, npart
          call init_pos(x(k), y(k), z(k), L, Lz, R)
        end do


        do j = 1, nmc/2
          do h= 1,npart
		        call random_number(rnd)
          	k=int(rnd*real(npart))+1
          	call mover(x(k), y(k), z(k), L, Lz, R, Mcstep, betaA, na1) 	
          end do
        end do !este es el ciclo rojo


C     ---------------------------------------------------------------
C                    Bucle Monte Carlo principal
C     ---------------------------------------------------------------
        
        do i = 1, nmed
          
          do j = 1, nmc/nmed
        	do h=1, npart
			      call random_number(rnd)
        		k=int(rnd*real(npart))+1
        		call mover(x(k), y(k), z(k), L, Lz, R, Mcstep, betaA, na2) 
        	end do
          end do
          
          !Aqui es donde esta la primera medida
          do k=1,npart
          	ibin = int(z(k) / dz_bin) + 1 !se ve a que bin pertenece 
          	if (ibin .ge. 1 .and. ibin .le. nbinz) then 
             		hist(ibin) = hist(ibin) + 1.0d0
          	end if!Se ve si el bin es mayor que 1 y menor qu elimite de bins 
          end do
         
        end do! este es el ciclo azul
        
        
C     ---------------------------------------------------------------
C       Cálculo de la densidad teórica y escritura del histograma
C     ---------------------------------------------------------------
       
        if (betaA .gt. 0.0d0) then
           Z_norm = (exp(-betaA * R) - exp(-betaA * (Lz - R))) / betaA
        else
           Z_norm = Lz - 2.0d0 * R  
        end if
        
        
        open(30, file='histograma3.dat')
        do ibin = 1, nbinz
           z_centro = (dble(ibin) - 0.5d0) * dz_bin
           
           if (z_centro .gt. R .and. z_centro .lt. (Lz - R)) then
              rho_th=(dble(npart)/(L * L))*exp(-betaA * z_centro)/Z_norm
           else
              rho_th = 0.0d0
           end if

           write(30, *) z_centro,
     +                  hist(ibin) / (dble(nmed) * (L * L) * dz_bin),
     +                  rho_th
        end do!npart por nmed es el total de posiciones y se pone dz para por unidad de z 
        close(30)
       
      
      
      
        write(*,*) 'Tasa precalentamiento:',
     +            real(na1)/real((nmc/2)*npart)
        write(*,*) 'Tasa bucle:', 
     +            real(na2)/real(nmed*(nmc/nmed)*npart)
       
       end program






C     ---------------------------------------------------------------
C                  Subrutina posición inicial aleatoria
C     ---------------------------------------------------------------


        subroutine init_pos(x, y, z, L, Lz, R)
            implicit none
            double precision x, y, z, L, Lz, R
            double precision rnd
            
            call random_number(rnd)
            x = rnd * L
            call random_number(rnd)
            y = rnd * L
	          call random_number(rnd)
            z = R + rnd * (Lz - 2.0d0 * R)

            return
        end subroutine init_pos


C     ---------------------------------------------------------------
C                  Subrutina mover
C     ---------------------------------------------------------------


        subroutine mover(x, y, z, L, Lz, R, Mcstep, betaA, na)
            implicit none
            double precision x, y, z, L, Lz, R, Mcstep, betaA
            integer na
            double precision xf, yf, zf, dx, dy, dz
            double precision rnd
            
            call random_number(rnd)
            dx = (2.0d0 * rnd - 1.0d0) * Mcstep
	          call random_number(rnd)
            dy = (2.0d0 * rnd - 1.0d0) * Mcstep
	          call random_number(rnd)
            dz = (2.0d0 * rnd - 1.0d0) * Mcstep
            
            xf = x + dx
            yf = y + dy
            zf = z + dz

            if (xf .LT. 0.0D0) then 
                xf = xf + L
            end if 
            if (xf .GT. L) then 
                xf = xf - L
            end if 
            if (yf .LT. 0.0D0) then 
                yf = yf + L
            end if 
            if (yf .GT. L) then 
                yf = yf - L
            end if 
            
            if(zf .gt. R .and. zf .lt. (Lz - R)) then
		            call random_number(rnd)
                if(rnd .le. exp(-betaA * (zf - z))) then
                    x = xf
                    y = yf
                    z = zf
                    na = na + 1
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




