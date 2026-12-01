      subroutine inmzpd(za,zb,bi,n,m,res)
      implicit none
      double precision zb,bi,zbb,bbi,alim,blim,abserr,resr,resi,
     *     fn1re,fn1im,rr,fn1resim,fn1resre
      double complex za,zaa,w,res,sqw,i,fn1
      integer n,m,nf,mf,ier,neval,last
      double precision epssm,epsmd,epslg,epsabs,epsrel,pi
      integer nlimit,lenw,npts2
      common /fngncom/ rr
      common /inmcom/ mf,nf,zbb,bbi,zaa,w,sqw
      external fn1resim,fn1resre,fn1re,fn1im
      logical flag
      parameter (epssm=1.0e-12,epsmd=1.0e-8,epslg=1.0e-4,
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

      alim=0.0
      blim=dabs(dble(sqw))-epssm
      call dqag(fn1re,alim,blim,epsabs,epsrel,1,resr,abserr,neval,
     *     ier,nlimit,lenw,last,iwork,work)
      if(ier.ne.0) goto 100
      call dqag(fn1im,alim,blim,epsabs,epsrel,1,resi,abserr,neval,
     *     ier,nlimit,lenw,last,iwork,work)      
      if(ier.ne.0) goto 100
      res=dcmplx(resr,resi)
      alim=blim+2*epssm
      blim=100.0
      call dqag(fn1re,alim,blim,epsabs,epsrel,1,resr,abserr,neval,
     *     ier,nlimit,lenw,last,iwork,work)
      if(ier.ne.0) goto 100
      call dqag(fn1im,alim,blim,epsabs,epsrel,1,resi,abserr,neval,
     *     ier,nlimit,lenw,last,iwork,work)      
      if(ier.ne.0) goto 100
      res=res+dcmplx(resr,resi)
      if(dimag(w).gt.0.and.dble(w).gt.0)  then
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
      parameter (epssm=1.0e-12,epsmd=1.0e-8,epslg=1.0e-4,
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
     *     fn2re,fn2im,rr,fn2resim,fn2resre
      double complex za,zaa,w,res,sqw,i,fn1
      integer n,m,nf,mf,ier,neval,last
      double precision epssm,epsmd,epslg,epsabs,epsrel,pi
      integer nlimit,lenw,npts2
      common /fngncom/ rr
      common /inmcom/ mf,nf,zbb,bbi,zaa,w,sqw
      external fn2resim,fn2resre,fn2re,fn2im
      logical flag
      parameter (epssm=1.0e-12,epsmd=1.0e-8,epslg=1.0e-4,
     *     epsrel=1.0e-8,epsabs=1.0e-12, nlimit=2000,lenw=8000,
     *     pi=3.1415926535897932384626433832795, i=dcmplx(0,1),npts2=3)
      integer iwork(nlimit)
      double precision work(lenw),points(npts2)
      flag=.false.
      if(n.lt.1) then
         write (*,*) "n must be >=1!!"
         goto 110
      endif
      zaa=za
      zbb=zb
      bbi=bi
      mf=m
      nf=n
      w=zbb**2/4-zaa
      sqw=cdsqrt(w)
      ier=0
      alim=0.0
      blim=dabs(dble(sqw))-epssm
      call dqag(fn2re,alim,blim,epsabs,epsrel,1,resr,abserr,neval,
     *     ier,nlimit,lenw,last,iwork,work)
      if(ier.ne.0) goto 110
      call dqag(fn2im,alim,blim,epsabs,epsrel,1,resi,abserr,neval,
     *     ier,nlimit,lenw,last,iwork,work)      
      if(ier.ne.0) goto 110
      res=dcmplx(resr,resi)
      alim=blim+2*epssm
      blim=100.0
      call dqag(fn2re,alim,blim,epsabs,epsrel,1,resr,abserr,neval,
     *     ier,nlimit,lenw,last,iwork,work)
      if(ier.ne.0) goto 110
      call dqag(fn2im,alim,blim,epsabs,epsrel,1,resi,abserr,neval,
     *     ier,nlimit,lenw,last,iwork,work)      
      if(ier.ne.0) goto 110
      res=res+dcmplx(resr,resi)
      if(dimag(w).gt.0.and.dble(w).gt.0)  then
         alim=-1.0+epssm
         blim=1.0-epssm
         call dqag(fn2resre,alim,blim,epsabs,epsrel,6,resr,abserr,
     *        neval,ier, nlimit,lenw,last,iwork,work)
         call dqag(fn2resim,alim,blim,epsabs,epsrel,6,resi,abserr,
     *        neval,ier, nlimit,lenw,last,iwork,work)
         res=res-2*dcmplx(resr,resi)
      else if(dabs(dimag(w)).lt.epssm.and.dble(w).gt.0)  then
         alim=-1.0+epssm
         blim=1.0-epssm
         call dqag(fn2resre,alim,blim,epsabs,epsrel,6,resr,abserr,
     *        neval,ier, nlimit,lenw,last,iwork,work)
         call dqag(fn2resim,alim,blim,epsabs,epsrel,6,resi,abserr,
     *        neval,ier, nlimit,lenw,last,iwork,work)
         res=res-dcmplx(resr,resi)
      endif
      
      return
 110  flag = .true.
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
      double precision gn2
      double precision r,rr,abserr,alim,blim,res,sqrtpi,zbb,bbi
      common /fngncom/ rr
      common /inmcom/ mf,nf,zbb,bbi,zaa,w,sqw
      double precision epssm,epsmd,epslg,epsabs,epsrel
      integer nlimit,lenw,ier,last,neval,nf,mf
      parameter (epssm=1.0e-12,epsmd=1.0e-8,epslg=1.0e-4,
     *     epsrel=1.0e-8,epsabs=1.0e-12, nlimit=2000,lenw=8000,
     *     sqrtpi = 1.77245385090552)
      integer iwork(nlimit)
      double precision work(lenw)
      double complex w,sqw,zaa
      external gn2
      rr=r
      alim=-1.0+epssm
      blim=1.0-epssm
      CALL DQAG(gn2,alim,blim,epsabs,epsrel,6,res,abserr,
     *     neval,ier, nlimit,lenw,last,iwork,work)
      if(ier.ne.0) call prerr(zaa,zbb,bbi)
      fn2=4*res*r**(nf+1)/((r**2-w)**2*sqrtpi)
      return
      end function fn2
      
      double precision function gn2(mu)
      double precision zbb,bbi,nu,yb,xb,rr,mu,J0
      double complex zaa,w,sqw
      integer mf,nf
      common /fngncom/ rr
      common /inmcom/ mf,nf,zbb,bbi,zaa,w,sqw
      nu=dsqrt(2*(1-mu**2))
      yb=mu*rr+zbb/2
      xb=dsqrt(2*bbi)*nu*rr
      J0=dbesj0(xb)
      gn2=nu**(nf-1)*yb**mf*J0**2*dexp(-nu**2*rr**2-yb**2)
      return
      end function gn2

      double complex function fn2res(mu)
      double precision zbb,bbi,nu,mu,sqrtpi
      double complex zaa,w,sqw,yb,xb,rr,J0,i
      integer mf,nf
      common /inmcom/ mf,nf,zbb,bbi,zaa,w,sqw
      parameter(i=dcmplx(0,1),sqrtpi = 1.77245385090552)
      nu=dsqrt(2*(1-mu**2))
      yb=mu*sqw+zbb/2
      xb=dsqrt(2*bbi)*nu*sqw
      call cbj0(xb,J0)
      fn2res=2*i*sqrtpi*nu**(nf-1)*yb**mf*J0**2*sqw**nf*
     *     cdexp(-nu**2*sqw**2-yb**2)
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
