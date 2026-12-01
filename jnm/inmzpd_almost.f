      subroutine inmzpd(za,zb,bi,n,m,res)
      implicit none
      double precision zb,bi,zbb,bbi,alim,blim,abserr,resr,resi,
     *     fn1re,fn1im,rr,fn1resim,fn1resre,fn1cor,fn1pdre,fn1pdim
      double complex za,zaa,w,res,sqw,i,fn1
      integer n,m,nf,mf,ier,neval,last
      double precision epssm,epsmd,epslg,epsabs,epsrel,pi
      integer nlimit,lenw,npts2
      common /fngncom/ rr
      common /inmcom/ mf,nf,zbb,bbi,zaa,w,sqw
      external fn1resim,fn1resre,fn1re,fn1im,fn1cor,fn1pdre,fn1pdim
      logical flag
      parameter (epssm=1.0e-12,epsmd=1.0e-8,epslg=1.0e-6,
     *     epsrel=1.0e-8,epsabs=1.0e-12, nlimit=2000,lenw=8000,
     *     pi=3.1415926535897932384626433832795, i=dcmplx(0,1),npts2=3)
      integer iwork(nlimit)
      double precision work(lenw),points(npts2)
      flag=.false.
      if(n.lt.1) then
         write (*,*) "n must be >=1!!"
         goto 100
      endif
      zaa=za
      zbb=zb
      bbi=bi
      mf=m
      nf=n
      w=zbb**2/4-zaa
      sqw=cdsqrt(w)
      ier=0
      
      if(dble(sqw).eq.0.or.dabs(dimag(sqw)).ge.epsmd) then
         alim=0.0
         blim=100
         call dqag(fn1pdre,alim,blim,epsabs,epsrel,6,resr,abserr,neval,
     *        ier,nlimit,lenw,last,iwork,work)
         if(ier.ne.0) goto 100
         call dqag(fn1pdim,alim,blim,epsabs,epsrel,6,resi,abserr,neval,
     *        ier,nlimit,lenw,last,iwork,work)      
         if(ier.ne.0) goto 100
         res=dcmplx(resr,resi)
      else
         alim=0.0
         blim=dabs(dble(sqw))-epsmd
         call dqag(fn1re,alim,blim,epsabs,epsrel,6,resr,abserr,neval,
     *        ier,nlimit,lenw,last,iwork,work)
         if(ier.ne.0) goto 100
         call dqag(fn1im,alim,blim,epsabs,epsrel,6,resi,abserr,neval,
     *        ier,nlimit,lenw,last,iwork,work)
         if(ier.ne.0) goto 100
         res=dcmplx(resr,resi)
         

         if(dabs(dimag(sqw)).lt.epsmd) then
            alim=-1.0+epssm
            blim=1.0-epssm
            call dqag(fn1cor,alim,blim,epsabs,epsrel,1,resi,abserr,
     *           neval,ier, nlimit,lenw,last,iwork,work)
            if(dabs(dimag(sqw)).gt.epssm) then
               res=res+i*resi*datan(epsmd/(dimag(sqw)))
            endif
         endif
         
         alim=dabs(dble(sqw))+epsmd
         blim=100.0
         call dqag(fn1re,alim,blim,epsabs,epsrel,6,resr,abserr,neval,
     *        ier,nlimit,lenw,last,iwork,work)
         if(ier.ne.0) goto 100
         call dqag(fn1im,alim,blim,epsabs,epsrel,6,resi,abserr,neval,
     *        ier,nlimit,lenw,last,iwork,work)      
         if(ier.ne.0) goto 100
         res=res+dcmplx(resr,resi)
      endif
      if(dimag(w).gt.epssm.and.dble(w).gt.0)  then
         alim=-1.0+epssm
         blim=1.0-epssm
         call dqag(fn1resre,alim,blim,epsabs,epsrel,6,resr,abserr,
     *        neval,ier, nlimit,lenw,last,iwork,work)
         call dqag(fn1resim,alim,blim,epsabs,epsrel,6,resi,abserr,
     *        neval,ier, nlimit,lenw,last,iwork,work)
         res=res-2*dcmplx(resr,resi)
      else if(dabs(dimag(w)).lt.epssm.and.dble(w).gt.0)  then
         alim=-1.0+epssm
         blim=1.0-epssm
         call dqag(fn1resre,alim,blim,epsabs,epsrel,6,resr,abserr,
     *        neval,ier, nlimit,lenw,last,iwork,work)
         call dqag(fn1resim,alim,blim,epsabs,epsrel,6,resi,abserr,
     *        neval,ier, nlimit,lenw,last,iwork,work)
         res=res-dcmplx(resr,resi)
      endif
      return
 100  flag = .true.
      call prerr(zaa,zbb,bbi)
      return
      end

      double precision function fn1pdre(s)
      double complex fn1pd
      external fn1pd
      double precision s
      fn1pdre=dble(fn1pd(s))
      return
      end function fn1pdre

      double precision function fn1pdim(s)
      double complex fn1pd
      external fn1pd
      double precision s
      fn1pdim=dimag(fn1pd(s))
      return
      end function fn1pdim

      double complex function fn1pd(s)
      double precision s,limsingsm,xbr,Jr0,zbb,bbi
      integer mf,nf,ierr,nz
      double complex z1,z2,zaa,Gm,weidGm,w,zr,sqw
      common /inmcom/ mf,nf,zbb,bbi,zaa,w,sqw
      external weidGm
      parameter (limsingsm = 1.0e-12)
      zr=cdsqrt(4.0*w-2.0*s)
      z1=0.5*(zbb+zr)
      z2=0.5*(zbb-zr)
      Gm=weidGm(z1,z2,mf)
      xbr=dsqrt(bbi*2.0*s)
      JR0=DBESJ0(XBR)
      fn1pd=dexp(-s)*Jr0**2*Gm*s**((nf-1)*0.5d0)
      return
      end function fn1pd

      double complex function weidGm(z1,z2,m)
      double complex z1,z2,Gm,ZZ1,ZZ2,GZ0,i,zb,zd
      double precision limsingsm,sqrtpi,limsinglg
      integer m,k
      parameter (limsingsm = 1.0e-12,
     *     limsinglg=1.0e-6,sqrtpi = 1.77245385090552,i=dcmplx(0,1))
      external wofzwh2
      logical flag
      zd=0.5d0*(z1-z2)
      zb=0.5d0*(z1+z2)
      call wofzwh2(z1,z2,ZZ1,ZZ2,m,flag)
      GZ0=ZZ1*z1**m-ZZ2*z2**m
      weidGm=i*0.5d0*sqrtpi*GZ0/zd
      if (m.gt.1) then
         do 20 k=2,m
            weidGm=weidGm+0.5d0/sqrtpi*dgamma((m-k+1)*0.5d0)*
     *           ((z1)**(k-1)-(z2)**(k-1))/zd
 20      continue
      endif
      return
      end function weidGm
            
      double precision function fn1re(r)
      double complex fn1
      double precision r
      external fn1
      fn1re=dble(fn1(r))
      end function fn1re
      
      double precision function fn1im(r)
      double complex fn1
      double precision r
      external fn1
      fn1im=dimag(fn1(r))
      end function fn1im
      
      double complex function fn1(r)
      double precision gn1
      double precision r,rr,abserr,alim,blim,res,sqrtpi,zbb,bbi
      common /fngncom/ rr
      common /inmcom/ mf,nf,zbb,bbi,zaa,w,sqw
      double precision epssm,epsmd,epslg,epsabs,epsrel
      integer nlimit,lenw,ier,last,neval,nf,mf
      parameter (epssm=1.0e-12,epsmd=1.0e-8,epslg=1.0e-6,
     *     epsrel=1.0e-8,epsabs=1.0e-12, nlimit=2000,lenw=8000,
     *     sqrtpi = 1.77245385090552)
      integer iwork(nlimit)
      double precision work(lenw)
      double complex w,sqw,zaa
      external gn1
      rr=r
      alim=-1.0+epssm
      blim=1.0-epssm
      CALL DQAG(gn1,alim,blim,epsabs,epsrel,6,res,abserr,
     *     neval,ier, nlimit,lenw,last,iwork,work)
      if(ier.ne.0) call prerr(zaa,zbb,bbi)
      fn1=4*res*r**(nf+1)/((r**2-w)*sqrtpi)
      return
      end function fn1
      
      double precision function gn1(mu)
      double precision zbb,bbi,nu,yb,xb,rr,mu,J0
      double complex zaa,w,sqw
      integer mf,nf
      common /fngncom/ rr
      common /inmcom/ mf,nf,zbb,bbi,zaa,w,sqw
      nu=dsqrt(2*(1-mu**2))
      yb=mu*rr+zbb/2
      xb=dsqrt(2*bbi)*nu*rr
      J0=dbesj0(xb)
      gn1=nu**(nf-1)*yb**mf*J0**2*dexp(-nu**2*rr**2-yb**2)
      return
      end function gn1
      
      double precision function fn1cor(mu)
      double precision zbb,bbi,nu,rr,mu,sqrtpi,lam,xb,yb,J0,J1
      double complex zaa,w,sqw
      integer mf,nf
      common /fngncom/ rr
      common /inmcom/ mf,nf,zbb,bbi,zaa,w,sqw
      parameter (sqrtpi = 1.77245385090552)
      lam=dble(sqw)
      nu=dsqrt(2*(1-mu**2))
      yb=mu*lam+zbb/2
      xb=dsqrt(2*bbi)*nu*lam
      J0=dbesj0(xb)
      fn1cor=4*nu**(nf-1)*lam**nf*yb**mf*J0**2*dexp(-nu**2*lam**2-yb**2)
     *     /sqrtpi
      return
      end function fn1cor
      
      double complex function fn1res(mu)
      double precision zbb,bbi,nu,mu,sqrtpi
      double complex zaa,w,sqw,yb,xb,rr,J0,i
      integer mf,nf
      common /inmcom/ mf,nf,zbb,bbi,zaa,w,sqw
      parameter(i=dcmplx(0,1),sqrtpi = 1.77245385090552)
      nu=dsqrt(2*(1-mu**2))
      yb=mu*sqw+zbb/2
      xb=dsqrt(2*bbi)*nu*sqw
      call cbj0(xb,J0)
      fn1res=2*i*sqrtpi*nu**(nf-1)*yb**mf*J0**2*sqw**nf*
     *     cdexp(-nu**2*sqw**2-yb**2)
      return
      end function fn1res

      double precision function fn1resre(mu)
      external fn1res
      double precision mu
      double complex fn1res
      fn1resre=dble(fn1res(mu))
      return
      end function fn1resre

      double precision function fn1resim(mu)
      external fn1res
      double precision mu
      double complex fn1res
      fn1resim=dimag(fn1res(mu))
      return
      end function fn1resim

      subroutine jnmzpd(za,zb,bi,n,m,res)
      implicit none
      double precision zb,bi,zbb,bbi,alim,blim,abserr,resr,resi,
     *     fn2re,fn2im,rr,fn2resim,fn2resre,fn2cor,fn2pdre,fn2pdim,
     *     fn2sngre,fn2sngim
      double complex za,zaa,w,res,sqw,i,fn1
      integer n,m,nf,mf,ier,neval,last
      double precision epssm,epsmd,epslg,epsabs,epsrel,pi
      integer nlimit,lenw,npts2
      common /fngncom/ rr
      common /inmcom/ mf,nf,zbb,bbi,zaa,w,sqw
      external fn2resim,fn2resre,fn2re,fn2im,fn2cor,fn2pdre,fn2pdim,
     *     fn2sngre,fn2sngim
      logical flag
      parameter (epssm=1.0e-12,epsmd=1.0e-8,epslg=1.0e-6,
     *     epsrel=1.0e-8,epsabs=1.0e-12, nlimit=2000,lenw=8000,
     *     pi=3.1415926535897932384626433832795, i=dcmplx(0,1),npts2=3)
      integer iwork(nlimit)
      double precision work(lenw),points(npts2)
      
      flag=.false.
      if(n.lt.1) then
         write (*,*) "n must be >=1!!"
         goto 100
      endif
      zaa=za
      zbb=zb
      bbi=bi
      mf=m
      nf=n
      w=zbb**2/4-zaa
      sqw=cdsqrt(w)
      ier=0
      
      if(dble(sqw).eq.0.or.dabs(dimag(sqw)).ge.epslg) then
         alim=0.0
         blim=100
         call dqag(fn2re,alim,blim,epsabs,epsrel,6,resr,abserr,neval,
     *        ier,nlimit,lenw,last,iwork,work)
         if(ier.ne.0) goto 100
         call dqag(fn2im,alim,blim,epsabs,epsrel,6,resi,abserr,neval,
     *        ier,nlimit,lenw,last,iwork,work)      
         if(ier.ne.0) goto 100
         res=dcmplx(resr,resi)
         write (*,*) "res=",res
      else
         alim=0.0
         blim=dabs(dble(sqw))-epslg
         call dqag(fn2re,alim,blim,epsabs,epsrel,6,resr,abserr,neval,
     *        ier,nlimit,lenw,last,iwork,work)
         if(ier.ne.0) goto 100
         call dqag(fn2im,alim,blim,epsabs,epsrel,6,resi,abserr,neval,
     *        ier,nlimit,lenw,last,iwork,work)
         if(ier.ne.0) goto 100
         res=dcmplx(resr,resi)
         write (*,*) "res=",res
         if(dabs(dimag(sqw)).lt.epslg) then
            alim=-1.0+epssm
            blim=1.0-epssm
            call dqag(fn2cor,alim,blim,epsabs,epsrel,1,resi,abserr,
     *           neval,ier, nlimit,lenw,last,iwork,work)
            write(*,*) "resi=",resi
            res=res+resi*(-epslg/(epslg**2+dimag(sqw)**2))
     *           /((dble(sqw)+sqw)**2/4)
            call dqag(fn2sngre,alim,blim,epsabs,epsrel,1,resr,abserr,
     *           neval,ier, nlimit,lenw,last,iwork,work)
            call dqag(fn2sngim,alim,blim,epsabs,epsrel,1,resi,abserr,
     *           neval,ier, nlimit,lenw,last,iwork,work)
            write (*,*) dcmplx(resr,resi)
            res=res+i*dcmplx(resr,resi)*datan(epslg/(dimag(sqw)))
         endif
         
         alim=dabs(dble(sqw))+epslg
         blim=100.0
         call dqag(fn2re,alim,blim,epsabs,epsrel,6,resr,abserr,neval,
     *        ier,nlimit,lenw,last,iwork,work)
         if(ier.ne.0) goto 100
         call dqag(fn2im,alim,blim,epsabs,epsrel,6,resi,abserr,neval,
     *        ier,nlimit,lenw,last,iwork,work)      
         if(ier.ne.0) goto 100
         res=res+dcmplx(resr,resi)
      endif
      if(dimag(w).gt.epssm.and.dble(w).gt.0)  then
         alim=-1.0+epssm
         blim=1.0-epssm
         call dqag(fn2resre,alim,blim,epsabs,epsrel,6,resr,abserr,
     *        neval,ier, nlimit,lenw,last,iwork,work)
         call dqag(fn2resim,alim,blim,epsabs,epsrel,6,resi,abserr,
     *        neval,ier, nlimit,lenw,last,iwork,work)
         res=res-2*dcmplx(resr,resi)
c      else if(dabs(dimag(w)).lt.epssm.and.dble(w).gt.0)  then
c         alim=-1.0+epssm
c         blim=1.0-epssm
c         call dqag(fn2resre,alim,blim,epsabs,epsrel,6,resr,abserr,
c     *        neval,ier, nlimit,lenw,last,iwork,work)
c         call dqag(fn2resim,alim,blim,epsabs,epsrel,6,resi,abserr,
c     *        neval,ier, nlimit,lenw,last,iwork,work)
c         res=res-dcmplx(resr,resi)
      endif
      return
 100  flag = .true.
      call prerr(zaa,zbb,bbi)
      return
      end
      
      double precision function fn2re(r)
      double complex fn2
      double precision r
      external fn2
      fn2re=dble(fn2(r))
      end function fn2re
      
      double precision function fn2im(r)
      double complex fn2
      double precision r
      external fn2
      fn2im=dimag(fn2(r))
      end function fn2im
      
      double complex function fn2(r)
      double precision gn1
      double precision r,rr,abserr,alim,blim,res,sqrtpi,zbb,bbi
      common /fngncom/ rr
      common /inmcom/ mf,nf,zbb,bbi,zaa,w,sqw
      double precision epssm,epsmd,epslg,epsabs,epsrel
      integer nlimit,lenw,ier,last,neval,nf,mf
      parameter (epssm=1.0e-12,epsmd=1.0e-8,epslg=1.0e-6,
     *     epsrel=1.0e-8,epsabs=1.0e-12, nlimit=2000,lenw=8000,
     *     sqrtpi = 1.77245385090552)
      integer iwork(nlimit)
      double precision work(lenw)
      double complex w,sqw,zaa
      external gn1
      rr=r
      alim=-1.0+epssm
      blim=1.0-epssm
      CALL DQAG(gn1,alim,blim,epsabs,epsrel,6,res,abserr,
     *     neval,ier, nlimit,lenw,last,iwork,work)
      if(ier.ne.0) call prerr(zaa,zbb,bbi)
      fn2=4*res*r**(nf+1)/((r**2-w)**2*sqrtpi)
c      fn1=4*res*r**(nf+1)/((r**2-w)*sqrtpi)
      return
      end function fn2

      double precision function fn2cor(mu)
      double precision zbb,bbi,nu,rr,mu,sqrtpi,lam,xb,yb,J0,J1
      double complex zaa,w,sqw
      integer mf,nf
      common /fngncom/ rr
      common /inmcom/ mf,nf,zbb,bbi,zaa,w,sqw
      parameter (sqrtpi = 1.77245385090552)
      lam=dble(sqw)
      nu=dsqrt(2*(1-mu**2))
      yb=mu*lam+zbb/2
      xb=dsqrt(2*bbi)*nu*lam
      J0=dbesj0(xb)
      fn2cor=2*nu**(nf-1)*lam**(nf+1)*yb**mf*J0**2
     *     *dexp(-nu**2*lam**2-yb**2)/sqrtpi
      return
      end function fn2cor

      double precision function fn2sngre(r)
      double complex fn2sng
      double precision r
      external fn2sng
      fn2sngre=dble(fn2sng(r))
      end function fn2sngre
      
      double precision function fn2sngim(r)
      double complex fn2sng
      double precision r
      external fn2sng
      fn2sngim=dimag(fn2sng(r))
      end function fn2sngim

      double complex function fn2sng(mu)
      double precision zbb,bbi,nu,rr,mu,sqrtpi,xb,yb
      double complex zaa,w,sqw,J0,J1,cdj0,cdj1,cby0,cdy0,cdy1,cby1,lam
      integer mf,nf
      common /fngncom/ rr
      common /inmcom/ mf,nf,zbb,bbi,zaa,w,sqw
      parameter (sqrtpi = 1.77245385090552)
      lam=sqw
      nu=dsqrt(2*(1-mu**2))
      yb=mu*lam+zbb/2
      xb=dsqrt(2*bbi)*nu*lam
      call cjy01(dcmplx(xb,0.0),J0,CDJ0,J1,CDJ1,CBY0,CDY0,CBY1,CDY1)
c      write(*,*) "J0=",J0,"J1=",J1
      fn2sng=2*nu**(nf-1)*lam**(nf+1)*yb**mf*cdexp(-nu**2*lam**2-yb**2)
     *     *(((nf+1)/lam+mu*mf/yb-2/(lam+sqw)-2*nu**2*lam-2*mu*yb)*J0**2
     *     -2*dsqrt(2*bbi)*nu*J0*J1)/sqrtpi
      return
      end function fn2sng

      
      double complex function fn2res(mu)
      double precision zbb,bbi,nu,mu,sqrtpi
      double complex zaa,w,sqw,yb,xb,rr,J0,i,J1,cdj0,cdj1,cby0,cdy0,
     *     cdy1,cby1
      integer mf,nf
      common /inmcom/ mf,nf,zbb,bbi,zaa,w,sqw
      parameter(i=dcmplx(0,1),sqrtpi = 1.77245385090552)
      nu=dsqrt(2*(1-mu**2))
      yb=mu*sqw+zbb/2
      xb=dsqrt(2*bbi)*nu*sqw
      call cjy01(xb,J0,CDJ0,J1,CDJ1,CBY0,CDY0,CBY1,CDY1)
      fn2res=2.0*i*sqrtpi*nu**(nf-1)*yb**mf*sqw**nf*
     *     (J0**2*(nf/2.0/w
     *     +mu*mf/(2.0*mu*w+sqw*zbb)-2.0+mu**2-zbb*mu/2.0/sqw)
     *     -dsqrt(2.0*bbi)*nu/sqw*J0*J1)
     *     *cdexp(-yb**2-nu**2*w)
c      fn1res=2*i*sqrtpi*nu**(nf-1)*yb**mf*J0**2*sqw**nf*
c     *     cdexp(-nu**2*sqw**2-yb**2)
      return
      end function fn2res

      double precision function fn2resre(mu)
      external fn2res
      double precision mu
      double complex fn2res
      fn2resre=dble(fn2res(mu))
      return
      end function fn2resre

      double precision function fn2resim(mu)
      external fn2res
      double precision mu
      double complex fn2res
      fn2resim=dimag(fn2res(mu))
      return
      end function fn2resim

      subroutine Inmvec(za,zb,b,n,m,numza,res)
Cf2py double complex dimension(numza), intent(in) :: za
Cf2py double precision, intent(in) :: zb
Cf2py double precision, intent(in) :: b
Cf2py integer, intent(in) :: n
Cf2py integer, intent(in) :: m
Cf2py integer,optional,depend(za) , intent(in) :: numza=len(za)
Cf2py double complex dimension(numza),depend(numza) ,intent(out) :: res
      double precision b,zb
      double complex za(numza),res(numza)
      integer n,m,k,numza
      external inmzpd
      do 10 k=1,numza
         call inmzpd(za(k),zb,b,n,m,res(k))
 10   continue
      return
      end

      subroutine Jnmvec(za,zb,b,n,m,numza,res)
Cf2py double complex dimension(numza), intent(in) :: za
Cf2py double precision, intent(in) :: zb
Cf2py double precision, intent(in) :: b
Cf2py integer, intent(in) :: n
Cf2py integer, intent(in) :: m
Cf2py integer,optional,depend(za) , intent(in) :: numza=len(za)
Cf2py double complex dimension(numza),depend(numza) ,intent(out) :: res
      double precision b,zb
      double complex za(numza),res(numza)
      integer n,m,k,numza
      external inmzpd
      do 20 k=1,numza
         call jnmzpd(za(k),zb,b,n,m,res(k))
 20   continue
      return
      end
