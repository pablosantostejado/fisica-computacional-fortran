       program Ejercicio1
        implicit none
C     ---------------------------------------------------------------
C           Declaración de variables, y calculo  paso de tiempo
C     ---------------------------------------------------------------
        real a1,a2,f1,f2
        real ts, tlimit,df,fmax,pi,factor
        integer nt,nf,i,j

        parameter(pi=atan(1.0)*4.0)
        parameter(a1=1.0d0,a2=2.0d0,f1=10.0d0,f2=5.0d0)
        parameter(ts=0.01d0,tlimit=50.0d0)
        parameter(df=0.02d0,fmax=20.0d0)

        parameter(nt=int(tlimit/ts)+1)
        parameter(nf=int(fmax/df)+1)

        real T(nt), G1(nt), G2(nt), G(nt)
        real F(nf), Xreal(nf), Ximag(nf), Xmod(nf)

C     ---------------------------------------------------------------
C                           Inicializamos G(t)
C     ---------------------------------------------------------------

        open(23, file='senales_tiempo.txt')
        do i=1,nt
            T(i)=real(i-1)*ts
            G1(i)=a1*sin(2.0d0*pi*f1*T(i))
            G2(i)=a2*sin(2.0d0*pi*f2*T(i))
            G(i)=G1(i)+G2(i)
            if(T(i) .lt. 2.0d0) then
                write(23,*) T(i), G1(i), G2(i), G(i)
            end if 
            !Solo guardamos en el archivo esto que es lo que piden representar, pero lo demas se guarda en T(i)
        end do
        close(23)

C     ---------------------------------------------------------------
C                      Transformada de Fourier
C     ---------------------------------------------------------------
        
        open(24, file='senales_frecuencia.txt')
        do j=1,nf
            F(j)=real(j-1)*df
            Xreal(j)=0.0d0
            Ximag(j)=0.0d0

            do i=1,nt
                Xreal(j)=Xreal(j)+G(i)*cos(2.0d0*pi*F(j)*T(i))*ts
                Ximag(j)=Ximag(j)-G(i)*sin(2.0d0*pi*F(j)*T(i))*ts
            end do

            if (j .EQ. 1) then
               factor = 1.0d0  
            else
               factor = 2.0d0  
            end if

            Xmod(j)=(factor*sqrt(Xreal(j)**2+Ximag(j)**2))/tlimit

            write (24,*) F(j), Xmod(j)
        end do
        close(24)

       end program 


       