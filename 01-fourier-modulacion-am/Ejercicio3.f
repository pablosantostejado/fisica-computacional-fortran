       program Ejercicio3
        implicit none

C     ---------------------------------------------------------------
C           Declaración de variables, y calculo  paso de tiempo
C     ---------------------------------------------------------------

        real m, fm,fc
        real ts, tlimit,df,fmax,pi,factor
        integer nt,nf,i,j

        parameter(pi=atan(1.0)*4.0)
        parameter(m=0.5d0, fm=0.5d0, fc=5.0d0)
        parameter(ts=0.01d0,tlimit=50.0d0)
        parameter(df=0.02d0,fmax=20.0d0)

        parameter(nt=int(tlimit/ts)+1)
        parameter(nf=int(fmax/df)+1)

        real T(nt), Modu(nt), Porta(nt), Gdemo(nt)
        real Greconst(nt)
        real F(nf), Xreal(nf), Ximag(nf), Xmod(nf),Xmodfilt(nf)


C     ---------------------------------------------------------------
C                           Inicializamos G(t)
C     ---------------------------------------------------------------
        do i=1,nt
            T(i)=real(i-1)*ts
            Modu(i)=sin(2.0d0*pi*fm*T(i))
            Porta(i)=sin(2.0d0*pi*fc*T(i))
            Gdemo(i)=((1.0d0+m*Modu(i))*Porta(i))*Porta(i)       
        end do


C     ---------------------------------------------------------------
C                  Transformada de Fourier y Filtrado
C     ---------------------------------------------------------------
        open(23,file='demodulado.txt')
        open(24,file='filtrado.txt')

        
        do j=1,nf
            F(j)=real(j-1)*df
            Xreal(j)=0.0d0
            Ximag(j)=0.0d0

            do i=1,nt
                Xreal(j)=Xreal(j)+Gdemo(i)*cos(2.0d0*pi*F(j)*T(i))*ts
                Ximag(j)=Ximag(j)-Gdemo(i)*sin(2.0d0*pi*F(j)*T(i))*ts
            end do

            if (j .EQ. 1) then
               factor = 1.0d0  
            else
               factor = 2.0d0  
            end if

            Xmod(j)=(factor*sqrt(Xreal(j)**2+Ximag(j)**2))/tlimit
            write (23,*) F(j), Xmod(j)

            !Ahora aqui aplicamos el filtro paso bajo
            if(F(j) .GT. 1.0d0) then
                Xreal(j)=0.d0
                Ximag(j)=0.d0
            end if
            Xmodfilt(j)=(factor*sqrt(Xreal(j)**2+Ximag(j)**2))/tlimit

            if(F(j) .LT. 1.0d0) then
                write(24,*) F(j), Xmodfilt(j)
            end if
        end do
        close(23)
        close(24)


C     ---------------------------------------------------------------
C                  Reconstruccion señal en el tiempo  
C     ---------------------------------------------------------------

        open(25, file='reconstruida.txt')
        do i=1,nt
            Greconst(i)=0.0d0
            do j=1,nf
               
                if (j .EQ. 1) then
                	factor = 1.0d0  
                else
               		factor = 2.0d0  
                end if


                Greconst(i)=Greconst(i)+factor*
     +          (Xreal(j)*cos(2.0d0*pi*F(j)*T(i))
     +          -Ximag(j)*sin(2.0d0*pi*F(j)*T(i))) * df
            end do
            if(T(i) .LT. 10.0d0) then
                write(25,*) T(i), Greconst(i), Modu(i)
            end if
        end do
        close(25)

       end program 


       