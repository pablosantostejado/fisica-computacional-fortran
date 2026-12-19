      program hulthen1
      implicit none

*      ===================================================
*               PROYECTO 3 : PABLO SANTOS TEJADO
*      ===================================================


      
*     ------------------------------------------------------------------
*      DECLARACION VARIABLES Y PARAMETROS
*     ------------------------------------------------------------------
      
      integer N, LDZ, LWORK, LIWORK, NEST
      parameter (N=100000)
      parameter (LDZ=N) !Dimension de la matriz autovectores
      parameter (LWORK=20*N) !Longitud de vector WORK
      parameter (LIWORK =10*N) !Longitud del verctor IWORK
      parameter (NEST=5) !Numero de estados 
      
      integer l, Nb, i, k 
      double precision a,mc2,V1,hc,h2m
      double precision rmin, rmax, h
      double precision ri,Vi, Norm
      double precision VEV,VET,VEpos,VEpos2,Eth,VFH
      DOUBLE PRECISION Psi,Psiant,Psipost
      
      CHARACTER*1 JOBZ, RANGE !Declaracion tipo acaracter de longitud 1 
      DOUBLE PRECISION VL, VU, ABSTOL
      INTEGER IL, IU, M, INFO !M: num autovalores found, info nos da diagnostico
      double precision D(N), E(N), W(N), Z(LDZ,NEST)
      !D:diagonal, E subdiagoanl, W vector autovalores, Z matriz autovectores
      INTEGER ISUPPZ(2*NEST), IWORK(LIWORK)
      !ISSUPPZ almacena el soporte autovectores de Z y tiene (2*M) 
      !IWORK vector de trabajo temporal enteros
      DOUBLE PRECISION WORK(LWORK)
      !WORK vector de trabajo temporal reales
      !Al cambair el valor de M hay que camabair el valor de IsuppZ
      
*     ------------------------------------------------------------------
*      DEFINICION DE UNIDADES Y CONSTANTES 
*     ------------------------------------------------------------------
      
      a=1.0d0
      mc2=0.5d0
      V1=20.0d0
      hc=1.0d0
      h2m= (hc**2)/(2*mc2)
      
      
      rmin=0.0d0
      rmax=15.0d0*a
      h=(rmax-rmin)/dble(N+1)
      
      
      
      Nb=int((a*sqrt(2*mc2*V1))/hc)
      

*     ====================================================================
*                      BUCLE PRINCIPAL PARA l=0,1,2
*     ====================================================================
     

      do l = 0, 2
	write(*,*) '======================================'
        write(*,'(A,I1)') '        CALCULOS PARA l = ', l
        write(*,*) '======================================'
	write(*,*)''
    
*     ------------------------------------------------------------------
*      CONSTRUCCION DE LA MATRIZ TRIDIAGONAL SIMETRICA 
*     ------------------------------------------------------------------
      
      do i=1, N 
      	
      	ri= rmin+dble(i)*h
      	
      	Vi=-V1*(exp(-ri/a)/(1.0d0-exp(-ri/a)))
      	
      	D(i)= h2m*(2.0d0/h**2)+h2m*dble(l*(l+1))/(ri**2)+Vi
      	
      	E(i)=0.0d0
      	if (i .lt. N) then !La subdiagonal adyacente tienne N-1 elemntos
      		E(i)=-h2m*(1.0d0/(h**2))
      	end if
      end do
      
*     ------------------------------------------------------------------
*     LLAMADA A LAPACK: SUBRUTINA DSTEVR
*     ------------------------------------------------------------------
      JOBZ   = 'V' !Esto dara autovalores y autovectores
      RANGE  = 'I' !Esto nos permite escoger que autovalores calcular por posicion ordinal
      VL     = 0.0D0
      VU     = 0.0D0
      !Estos dos serian [Vl,Vu] autovalores que calcula si Range='V'
      IL     = 1
      IU     = NEST
      !Estos son los indices del menor y mayor autovalor deseados 
      ABSTOL = V1 * 1.0D-8 !precision a la hora de calcular los autovalores 

      CALL DSTEVR(JOBZ, RANGE, N, D, E, VL, VU, IL, IU, ABSTOL,
     &            M, W, Z, LDZ, ISUPPZ, WORK, LWORK, IWORK, LIWORK,
     &            INFO)

      ! Aqui se devuelven M, W, Z, ISUPPZ, INFO.

*     ------------------------------------------------------------------
*     NORMALIZACION Y CALCULO DE VALORES ESPERADOS
*     ------------------------------------------------------------------

	

      
      
      	
      do k=1, M
      	
      	
      	if (W(k) .LT. 0.0d0) then !Solo calculamos los valores esperados ligados
      		
      		!----------------NORMALIZACION--------------------
      		Norm=0.0d0
      		do i=1, N 
      			Norm=Norm+(Z(i,k)**2)*h
      		end do
      		do i=1, N
      			Z(i,k)=Z(i,k)/sqrt(Norm)
      		end do
      		
      		!-----------Calculos valores esperados-------------
      		
      		VEV=0.0d0
      		VET=0.0d0
      		VEpos=0.0d0
      		VEpos2=0.0d0
      		
      		do i=1,N !Si queremos que avance de 10 en 10 (do i = 100, N, 10)
      		
      			ri= rmin+dble(i)*h
      			Vi=-V1*(exp(-ri/a)/(1.0d0-exp(-ri/a)))
      			
      			!Los autestados de los 5 autovalores los escribimos:
      			
      			Psi = Z(I, K)
      			
      			!Aplicamos condiciones de contorno en los lim
      			
      			if(i .eq. 1) then
      				Psiant=0.0d0
      			else
      				Psiant=Z(i-1,k)
      			end if
      			
      			if(i .eq. N) then 
      				Psipost=0.0d0
      			else
      				Psipost=Z(i+1,k)
      			end if 
      			!Estos son los operadores locales
      			VEV= VEV+ (Psi**2)*Vi*h
      			VEpos=VEpos+ (Psi**2)*ri*h
      			VEpos2=VEpos2+(Psi**2)*(ri**2)*h
      			
      			!Para la energía cinetica es
      			
      			VET=VET-h2m*Psi*h*
     &                  ((Psipost+Psiant-2*Psi)/(h**2)
     &  		      -dble(l*(l+1))/(ri**2)*psi)
      		
      		end do
      		
      		
      		!-------------SALIDA DE RESULTADOS POR PANTALLA------------------
      
                  write(*,'(A,I1)') '====ESTADO==== n=',k
		      write(*,*)''
                  write(*,'(A,F8.4)') 'E_n (numerico)=', W(k)
		 

		      if (l .EQ. 0) then

		       !-------------CALCULO VALORES ANALITICOS CONOCIDOS---------------
		  
      		  Eth=-(h2m/(a**2))*((dble(k**2)-(a**2)*V1/h2m)**2)/
     &		  (4.0d0*dble(k**2))
                    VFH = V1*(dble(k**2)-(a**2)*V1/h2m)/
     &		  (2.0d0*dble(k**2))
                 
                    write(*,'(A,F8.4)') 'E_n (exacto)=', Eth
                    write(*,'(A,E10.4)') 'Error |E_num - E_ex| =',
     &	          abs(W(k) - Eth)
                    write(*,'(A,F9.4)') '-----------------------'
                    write(*,'(A,F9.4)') '<V> (numerico)=', VEV
                    write(*,'(A,F9.4)') '<V> (Feynman-Hellman)=', VFH
                    write(*,'(A,E10.4)') 'Error |<V> - <V>_FH| =',
     & 	          abs(VEV - VFH)
		      else
                    write(*,'(A)') '-----------------------'
                    write(*,'(A,F9.4)') '<V> (numerico)=', VEV

		      end if 
                 
                
                  write(*,'(A,F8.4)') '-----------------------'
                  write(*,'(A,F8.4)') ' <T> (numerico) =', VET
                  write(*,'(A,F8.4)') ' <T> + <V> =', VET + VEV
                  write(*,'(A,E11.4)')'Diferencia E_n-(T+V) =',
     &	         abs(W(k)-(VET + VEV))
                  write(*,'(A)') '-----------------------'
                  write(*,'(A,F7.4)') '<r> =', VEpos
                  write(*,'(A,F8.4)') '<r^2>=', VEpos2
	            write(*,*) '--------------------------------------'
                  write(*,*) '--------------------------------------'
	            write(*,*) ''
		      write(*,*)''
      		
      	end if
      	
      end do
      end do
  
      if (INFO .NE. 0) then
            write(*,*) 'Error en DSTEVR. Codigo INFO =', INFO
      end if
      ! para ver si se diagonalizo correctamente
      
      end program






      !Se podria implemntar rl potencial de esta manera
C      double precision function Vpot(r, V1, a)
c      implicit none
c      double precision r, V1, a

c      Vpot = -V1 * (exp(-r/a) / (1.0d0 - exp(-r/a)))

c      return
c      end function Vpot
       ! Aparte habria que definir Vpot junto Vi en la declaarcion de variables
       ! Y llamarla Vi=Vpot(ri, V1, a)
       !En la declaracion habria qu eponerla como 
       ! double precision Vpot
       ! external Vpot

       !gfortran Ejercicio3.f -llapack -lblas -o hulthen1
