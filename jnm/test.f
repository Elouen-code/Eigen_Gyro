      program test
      external inmzpd,jnmzpd
      double complex za,res,gres(2),fntest
      double precision zb,b
      logical flag
      integer k
      external fntest
      za=dcmplx(-1.0,0.0)
      zb=0.0
      b=1.0
      call jnmzpd(za,zb,b,1,0,res,flag)
      write (*,*) "res=",res
c      za=dcmplx(-1.0,0.0)
c      zb=0.0
c      b=1.0
c      call jnmzpd(za,zb,b,3,0,res,flag)
c      za=dcmplx(-1.0,0.0)
c      zb=0.0
c      b=1.0
c      call jnmzpd(za,zb,b,1,2,res,flag)
c      write (*,*) "res=",res
c      za=dcmplx(1.0,0.0)
c      zb=0.1
c      b=1.0
c      call inmzpd(za,zb,b,1,0,res,flag)
c      write (*,*) "res=",res
c      call jnmzpd(za,zb,b,1,0,res,flag)
c     write (*,*) "res=",res
      do 20 k=1,1
         write (*,*) "k=",k
 20   continue
      
      stop
      end
