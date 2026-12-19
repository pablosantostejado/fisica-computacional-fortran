      program FTCS
      implicit none
      
      
C     =================================================================
C                               PROYECTO 4 
C                          PABLO SANTOS TEJADO
C     =================================================================


      !Parametros de la malla, numero de nodos
      integer nx,ny
      parameter (nx=51,ny=51)

      !Matrices
      double precision T(nx,ny),Tnew(nx,ny)
      double precision k(nx,ny),rho(nx,ny),cp(nx,ny)

      double precision lx,ly,dx,dy,x,y
      double precision e_pared,y_min_v,y_max_v !No hay xmax , xmin pq ya viene dado por el espesor
      double precision k_air,rho_air,cp_air
      double precision k_par,rho_par,cp_par
      double precision k_ven,rho_ven,cp_ven
      double precision alpha,alpha_max,dt_max,dt,t_total,tiempo_h
      double precision k_der,k_izq,k_arr,k_aba,qx,qy

      integer i,j,n,nt,ic,jc
      character(1) Opcion


C     ---------------------------------------------------------------
C                  Seleccion del tipo de ventana 
C     ---------------------------------------------------------------

      write(*,*) 'Seleccione el tipo de ventana (A o B ):'
      write(*,*) '  A - Vidrio simple (k = 0.96 W/(m*K))'
      write(*,*) '  B - Doble acristalamiento (k = 0.12 W/(m*K))'
      read(*,*) Opcion

      if (Opcion .EQ. 'A' .OR. Opcion .EQ. 'a') then
        k_ven=0.96d0
      else if (Opcion .EQ. 'B' .OR. Opcion .EQ. 'b') then
        k_ven=0.12d0
      else
        write(*,*) 'Error: opcion no valida. Introduzca A o B.'
        stop
      end if


C     ---------------------------------------------------------------
C                Definicion de constantes y geometria
C     ---------------------------------------------------------------

       lx=2.5d0
       ly=2.5d0
       dx=lx/dble(nx-1) !El paso se calcula con el num de intervaalos
       dy=ly/dble(ny-1)

       e_pared=0.20d0
       y_min_v=0.5d0*ly-0.375d0
       y_max_v=0.5d0*ly+0.375d0

       k_air=0.30d0
       rho_air=1.20d0
       cp_air=1005.0d0

       k_par=0.80d0
       rho_par=1800.0d0
       cp_par=840.0d0

       rho_ven=2500.0d0
       cp_ven=840.0d0

       ic=(nx+1)/2
       jc=(ny+1)/2
       !Aparece nx+1 porque va a ser un indice y en F77 los inidces empiezan en 1


C     ---------------------------------------------------------------
C            Asignacion de propiedades fisicas a cada celda
C     ---------------------------------------------------------------

      do i=1,nx
        x=dble(i-1)*dx
        do j=1,ny
            y=dble(j-1)*dy

            k(i,j)=k_air
            rho(i,j)=rho_air
            cp(i,j)=cp_air

            if(x .LE. e_pared .OR. x .GE. lx-e_pared
     &      .OR. y .LE. e_pared .OR. y .GE. ly-e_pared) then
                k(i,j)=k_par
                rho(i,j)=rho_par
                cp(i,j)=cp_par
            end if

            if(x .GE. lx-e_pared .AND. y .GE. y_min_v .AND.
     &      y .LE. y_max_v) then
                k(i,j)=k_ven
                rho(i,j)=rho_ven
                cp(i,j)=cp_ven
            end if 

        end do
      end do


C     ---------------------------------------------------------------
C                    Escritur propiedades fisica
C     ---------------------------------------------------------------


      Open(10,file='propiedades.txt')
      do i=1,nx
            x=dble(i-1)*dx
            do j=1,ny
                  y=dble(j-1)*dy
                  write(10,*) x,y,k(i,j),rho(i,j),cp(i,j)
            end do
      end do
      close(10)

C     ------------------------------------------------------------------
C                             Paso temporal 
C     ------------------------------------------------------------------
      
      alpha_max=0.0d0
      do i=1,nx
            do j=1,ny
                  alpha=k(i,j)/rho(i,j)/cp(i,j)
                  if(alpha .GT. alpha_max) then
                        alpha_max=alpha
                  end if
            end do
      end do

      dt_max=(1.0d0/(2.0d0*alpha_max))*((dx**2 * dy**2)/(dx**2 + dy**2))

      
      t_total=8.0d0*60.0d0*60.0d0
      nt=int(t_total/dt_max)+1 
      !Int trunca hacia abajo, por eso sumamos 1 para que sea mayor que t_total
      dt=t_total/dble(nt)

C     ------------------------------------------------------------------
C                         Condiciones iniciales 
C     ------------------------------------------------------------------
      

      do i=1,nx
            do j=1,ny
                  if (i .EQ. 1 .OR. i .EQ. nx .OR.
     &                j .EQ. 1 .OR. j .EQ. ny) then
                        T(i,j)=0.0d0
                        Tnew(i,j)=0.0d0
                  else
                        T(i,j)=20.0d0
                        Tnew(i,j)=20.0d0
                  end if
            end do
      end do


C     ------------------------------------------------------------------
C                                 FTCS
C     ------------------------------------------------------------------

      open (20,file='temperatura.txt')
      write(20,*) 0.0d0,T(ic,jc)

      do n=1, nt
            do i=2,nx-1
                  do j=2,ny-1
                        k_der=2.0d0*k(i,j)*k(i+1,j)/(k(i,j)+k(i+1,j))
                        k_izq=2.0d0*k(i,j)*k(i-1,j)/(k(i,j)+k(i-1,j))
                        k_arr=2.0d0*k(i,j)*k(i,j+1)/(k(i,j)+k(i,j+1))
                        k_aba=2.0d0*k(i,j)*k(i,j-1)/(k(i,j)+k(i,j-1))

                        !El qx son qx/deltax implicitamente es decir la ec (4)
                        qx=(k_der*(T(i+1,j)-T(i,j))
     &                      -k_izq*(T(i,j)-T(i-1,j)))/(dx**2)
                        qy=(k_arr*(T(i,j+1)-T(i,j))
     &                      -k_aba*(T(i,j)-T(i,j-1)))/(dy**2)

                        !Ahora usamos la ecuacion (3) para la temp 
                        Tnew(i,j)=T(i,j)+(dt/(rho(i,j)*cp(i,j)))*(qx+qy)
                  end do
            end do
           
           
            !Ahora actualizamos la matriz T
            do i=2,nx-1
                  do j=2,ny-1
                        T(i,j)=Tnew(i,j)
                  end do
            end do
      
            tiempo_h=(dble(n)*dt)/3600.0d0
            write(20,*) tiempo_h,T(ic,jc)

      end do
      close(20)

      
C     ------------------------------------------------------------------
C                      Escritura de resultados
C     ------------------------------------------------------------------

      open(30,file='Tfinal.txt')
      do i=1,nx
            x=dble(i-1)*dx
            do j=1,ny
                  y=dble(j-1)*dy
                  write(30,*)x,y,T(i,j)
            end do
      end do
      close(30)

      end program FTCS
