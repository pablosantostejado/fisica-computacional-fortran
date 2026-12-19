       Program dia1 
       Implicit none 
       


C     ---------------------------------------------------------------
C                  Declaración y lectura de variables
C     ---------------------------------------------------------------
       double precision L, Lz, betaA, Mcstep, R
       double precision xi, yi, zi, xf,yf,zf
       double precision dx, dy, dz
       double precision rnd
       integer nmc, imc, Na
       
       parameter(R=0.5d0)
       
       
       open(10, file='input1.dat')
       read(10,*) L
       read(10,*) Lz
       read(10,*) betaA
       read(10,*) nmc
       read(10,*) Mcstep
       close(10)
       Na=0
       

C     ---------------------------------------------------------------
C                 Gneración posicion inicial aleatoria
C     ---------------------------------------------------------------
       
       call init_random_seed()

       call random_number(rnd)
       xi = rnd * L
       call random_number(rnd)
       yi= rnd*L
       call random_number(rnd)
       zi=R+rnd*(Lz-2.0d0*R)
       
       !Ahora abrimos el fichero trayectoria
       open(20, file='trayectoria1.dat')
       write(20,*) xi, yi, zi
       
C     ---------------------------------------------------------------
C                        Bucle Monte Carlo
C     ---------------------------------------------------------------
       
       do imc=1, nmc
        call random_number(rnd)
       	dx = (2.0D0 * rnd - 1.0D0) * Mcstep
        call random_number(rnd)
       	dy = (2.0D0 * rnd - 1.0D0) * Mcstep
        call random_number(rnd)
       	dz = (2.0D0 * rnd - 1.0D0) * Mcstep
       	xf=xi+dx
       	yf=yi+dy
       	zf=zi+dz
       	!Metemos ahora as condiciones de contorno en x y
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
       	!Ahora vamos a introducir el criterio de metropolis
       	if(zf .GT. R .AND. zf .LT. (Lz-R)) then
                call random_number(rnd)
       		if(rnd .LE. EXP(-betaA*(zf-zi))) then
       			xi=xf
       			yi=yf
       			zi=zf
       			Na=Na+1
       		end if 
       	end if
       	write(20,*) xi,yi,zi
       end do
       close(20)
       
       
       WRITE(*,*) 'Intentos totales (NMC): ', NMC
       WRITE(*,*) 'Aceptados (NA):         ', NA
       WRITE(*,*) 'Tasa de aceptacion:     ', REAL(NA) / REAL(NMC)
       end program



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

       
