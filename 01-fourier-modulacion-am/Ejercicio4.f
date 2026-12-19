       program Ejercicio4
        implicit none


C     ---------------------------------------------------------------
C           Declaración de variables, y calculo  paso de tiempo
C     ---------------------------------------------------------------
        real m, fm,fc
        real ts, tlimit,df,fmax,pi,factor
        integer nt,nf,i,j

        parameter(pi=atan(1.0)*4.0)
        parameter(m=0.5d0, fm=5.0d0, fc=440.0d0)
        parameter(ts=0.0001d0,tlimit=5.0d0)
        parameter(df=0.2d0,fmax=1000.0d0)

        parameter(nt=int(tlimit/ts)+1)
        parameter(nf=int(fmax/df)+1)

        real T(nt), Modu(nt), Porta(nt), G(nt)
        real F(nf), Xreal(nf), Ximag(nf), Xmod(nf)

C     ---------------------------------------------------------------
C                           Inicializamos G(t)
C     ---------------------------------------------------------------

        open(23, file='senales_tiempo2.txt')
        do i=1,nt
            T(i)=real(i-1)*ts
            Modu(i)=sin(2.0d0*pi*fm*T(i))
            Porta(i)=sin(2.0d0*pi*fc*T(i))
            G(i)=(1.0d0+m*Modu(i))*Porta(i)
            if(T(i) .lt. 10.0d0) then
                write(23,*) T(i), Modu(i), Porta(i), G(i)
            end if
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


       