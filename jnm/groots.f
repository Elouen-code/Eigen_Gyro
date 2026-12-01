      subroutine groots(f,om0,om1,nr,res)
      double complex f,ff,om0,om1,res(nr),i
      double precision x0,y0,x1,y1,fn1re
      external f,fn1re
      parameter(i=dcmplx(0,1))
      integer nr,k
      x0=dble(om0)
      y0=dimag(om0)
      x1=dble(om1)
      y1=dimag(om1)
      do k=1,nr
         res(k)=dcmplx(k*0.1,0.0)
      enddo
      return
      end

      double precision function fn1re(x)
      double complex f
      external f
      double precision x
      fn1re=dble(f(x))
      return
      end function fn1re
