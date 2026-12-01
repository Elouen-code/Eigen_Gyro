      subroutine knmzpd(om,za,zb,zc,zd,bi,n,m,res)
Cf2py double complex, intent(in) :: om
Cf2py double complex, intent(in) :: za
Cf2py double complex, intent(in) :: zb
Cf2py double complex, intent(in) :: zc
Cf2py double complex, intent(in) :: zd
Cf2py double precision, intent(in) :: bi
Cf2py integer, intent(in) :: n
Cf2py integer, intent(in) :: m
Cf2py double complex intent(out) :: res
      implicit none
      double precision bi,bbi,alim,blim,abserr,resr,resi,
     *     rr,fn3resim,fn3resre,fn3pdre,fn3pdim
      double complex om,za,zb,zc,zd,zaa,zbb,zcc,zdd,w,res,sqw,i,fn3
      integer n,m,nf,mf,ier,neval,last
      double precision epssm,epsmd,epslg,epsabs,epsrel,pi
      integer nlimit,lenw,npts2
      common /fngncom/ rr
      common /knmcom/ mf,nf,bbi,zaa,zbb,zcc,zdd,w,sqw
      external fn3resim,fn3resre,fn3pdre,fn3pdim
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
      zcc=zc
      zdd=zd
      bbi=bi
      mf=m
      nf=n
      w=zbb**2/4-zaa+zcc**2/4/zdd
      sqw=cdsqrt(w)
      ier=0
c      if(dble(sqw).ne.0.and.dabs(dimag(sqw)).lt.epsmd) then
c         sqw=dble(sqw)+i*epsmd
c         w=sqw**2
c         zaa=zbb**2/4+zcc**2/4/zdd-w
c      endif
      alim=0.0
      blim=100
      call dqag(fn3pdre,alim,blim,epsabs,epsrel,6,resr,abserr,neval,
     *     ier,nlimit,lenw,last,iwork,work)
      if(ier.ne.0) goto 100
      call dqag(fn3pdim,alim,blim,epsabs,epsrel,6,resi,abserr,neval,
     *     ier,nlimit,lenw,last,iwork,work)
      if(ier.ne.0) goto 100
      res=dcmplx(resr,resi)
c      if(dimag(w).gt.epssm.and.dble(w).gt.0)  then
c         alim=-1.0+epssm
c         blim=1.0-epssm
c         call dqag(fn3resre,alim,blim,epsabs,epsrel,6,resr,abserr,
c     *        neval,ier, nlimit,lenw,last,iwork,work)
c         call dqag(fn3resim,alim,blim,epsabs,epsrel,6,resi,abserr,
c     *        neval,ier, nlimit,lenw,last,iwork,work)
c         res=res-dcmplx(resr,resi)
c      else if(dabs(dimag(-za)).lt.epssm.and.dble(w).gt.0)  then
c         alim=-1.0+epssm
c         blim=1.0-epssm
c         call dqag(fn3resre,alim,blim,epsabs,epsrel,6,resr,abserr,
c     *        neval,ier, nlimit,lenw,last,iwork,work)
c         call dqag(fn3resim,alim,blim,epsabs,epsrel,6,resi,abserr,
c     *        neval,ier, nlimit,lenw,last,iwork,work)
c         res=res-dcmplx(resr,resi)/2
c      endif
      return
 100  flag = .true.
      call prerr(zaa,zbb,bbi)
      return
      end

      subroutine dknmzpd(za,zb,zc,zd,bi,n,m,res)
Cf2py double complex, intent(in) :: za
Cf2py double complex, intent(in) :: zb
Cf2py double complex, intent(in) :: zc
Cf2py double complex, intent(in) :: zd
Cf2py double precision, intent(in) :: bi
Cf2py integer, intent(in) :: n
Cf2py integer, intent(in) :: m
Cf2py double complex intent(out) :: res
      implicit none
      double precision bi,bbi,alim,blim,abserr,resr,resi,
     *     rr,fn3resim,fn3resre,fn3pdre,fn3pdim
      double complex za,zb,zc,zd,zaa,zbb,zcc,zdd,w,res,sqw,i,fn3
      integer n,m,nf,mf,ier,neval,last
      double precision epssm,epsmd,epslg,epsabs,epsrel,pi
      integer nlimit,lenw,npts2
      common /fngncom/ rr
      common /knmcom/ mf,nf,bbi,zaa,zbb,zcc,zdd,w,sqw
      external fn3resim,fn3resre,fn3pdre,fn3pdim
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
      zcc=zc
      zdd=zd
      bbi=bi
      mf=m
      nf=n
      w=zbb**2/4-zaa+zcc**2/4/zdd
      sqw=cdsqrt(w)
      ier=0
      alim=-1.0+epssm
      blim=1.0-epssm
      call dqag(fn3resre,alim,blim,epsabs,epsrel,6,resr,abserr,
     *     neval,ier, nlimit,lenw,last,iwork,work)
      call dqag(fn3resim,alim,blim,epsabs,epsrel,6,resi,abserr,
     *     neval,ier, nlimit,lenw,last,iwork,work)
      res=-dcmplx(resr,resi)
      return
 100  flag = .true.
      call prerr(zaa,zbb,bbi)
      return
      end
      
      double precision function fn3pdre(s)
      double complex fn3pd
      external fn3pd
      double precision s
      fn3pdre=dble(fn3pd(s))
      return
      end function fn3pdre

      double precision function fn3pdim(s)
      double complex fn3pd
      external fn3pd
      double precision s
      fn3pdim=dimag(fn3pd(s))
      return
      end function fn3pdim

      double complex function fn3pd(s)
      double precision s,limsingsm,xbr,Jr0,bbi
      integer mf,nf,ierr,nz
      double complex z1,z2,zaa,zbb,zcc,zdd,Gm,weidGm,w,zr,sqw
      common /knmcom/ mf,nf,bbi,zaa,zbb,zcc,zdd,w,sqw
      external weidGm
      parameter (limsingsm = 1.0e-12)
      zr=cdsqrt(zbb**2-4.0*(zaa+zcc*dsqrt(s)+zdd*s))
      z1=0.5*(-zbb+zr)
      z2=0.5*(-zbb-zr)
      Gm=weidGm(z1,z2,mf)
      xbr=dsqrt(bbi*2.0*s)
      JR0=DBESJ0(XBR)
      fn3pd=dexp(-s)*Jr0**2*Gm*s**((nf-1)*0.5d0)
      return
      end function fn3pd

c      double complex function weidGm3(z1,z2,m)
c      double complex z1,z2,Gm,ZZ1,ZZ2,GZ0,i,zb,zd
c      double precision limsingsm,sqrtpi,limsinglg
c      integer m,k
c      parameter (limsingsm = 1.0e-12,
c     *     limsinglg=1.0e-6,sqrtpi = 1.77245385090552,i=dcmplx(0,1))
c      external wofzwh2
c      logical flag
c      zd=0.5d0*(z1-z2)
c      zb=0.5d0*(z1+z2)
c      call wofzwh2(z1,z2,ZZ1,ZZ2,m,flag)
c      GZ0=ZZ1*z1**m-ZZ2*z2**m
c      weidGm3=i*0.5d0*sqrtpi*GZ0/zd
c      if (m.gt.1) then
c         do 20 k=2,m
c            weidGm3=weidGm3+0.5d0/sqrtpi*dgamma((m-k+1)*0.5d0)*
c     *           ((z1)**(k-1)-(z2)**(k-1))/zd
c 20      continue
c      endif
c      return
c      end function weidGm3
            
      
      double precision function gn3(mu)
      double precision bbi,nu,yb,xb,rr,mu,J0
      double complex zaa,zbb,zcc,zdd,w,sqw
      integer mf,nf
      common /fngncom/ rr
      common /knmcom/ mf,nf,bbi,zaa,zbb,zcc,zdd,w,sqw
      nu=dsqrt(2*(1-mu**2))
      yb=mu*rr+zbb/2
      xb=dsqrt(2*bbi)*nu*rr
      J0=dbesj0(xb)
      gn3=nu**(nf-1)*yb**mf*J0**2*dexp(-nu**2*rr**2-yb**2)
      return
      end function gn3
            
      double complex function fn3res(mu)
      double precision bbi,nu,mu,sqrtpi
      double complex zaa,zbb,zcc,zdd,w,sqw,yb,xb,vb,rr,J0,i
      integer mf,nf
      common /knmcom/ mf,nf,bbi,zaa,zbb,zcc,zdd,w,sqw
      parameter(i=dcmplx(0,1),sqrtpi = 1.77245385090552)
      nu=cdsqrt((1-mu**2)/zdd)
      yb=mu*sqw-zbb/2
      vb=(sqw*nu-zcc/2/zdd)
      xb=dsqrt(2*bbi)*vb
      call cbj0(xb,J0)
      fn3res=2*i*sqrtpi/cdsqrt(zdd)**2/nu*vb**nf*yb**mf*J0**2*
     *     cdexp(-yb**2-vb**2)
c      fn3res=4*i*sqrtpi*nu**(nf-1)*yb**mf*J0**2*sqw**nf*
c     *     cdexp(-nu**2*sqw**2-yb**2)
      return
      end function fn3res

      double precision function fn3resre(mu)
      external fn3res
      double precision mu
      double complex fn3res
      fn3resre=dble(fn3res(mu))
      return
      end function fn3resre

      double precision function fn3resim(mu)
      external fn3res
      double precision mu
      double complex fn3res
      fn3resim=dimag(fn3res(mu))
      return
      end function fn3resim

      subroutine ynmzpd(za,zb,bi,n,m,res)
Cf2py double complex, intent(in) :: za
Cf2py double complex, intent(in) :: zb
Cf2py double complex, intent(in) :: zc
Cf2py double complex, intent(in) :: zd
Cf2py double precision, intent(in) :: bi
Cf2py integer, intent(in) :: n
Cf2py integer, intent(in) :: m
Cf2py double complex intent(out) :: res
      implicit none
      double precision bi,bbi,alim,blim,abserr,resr,resi,
     *     fpd4re,fpd4im,rr,fn4resim,fn4resre,fn4pdre,fn4pdim
      double complex za,zb,zc,zd,zaa,zbb,zcc,zdd,w,res,sqw,i,fn3
      integer n,m,nf,mf,ier,neval,last
      double precision epssm,epsmd,epslg,epsabs,epsrel,pi
      integer nlimit,lenw,npts2
      common /fngncom/ rr
      common /knmcom/ mf,nf,bbi,zaa,zbb,zcc,zdd,w,sqw
      external fn4resim,fn4resre,fpd4re,fpd4im,fn4pdre,fn4pdim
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
      zcc=zc
      zdd=zd
      bbi=bi
      mf=m
      nf=n
      w=zbb**2/4-zaa
      sqw=cdsqrt(w)
      ier=0
      
      if(dble(sqw).ne.0.and.dabs(dimag(sqw)).lt.epslg) then
         sqw=dble(sqw)+i*epslg
         w=sqw**2
         zaa=zbb**2/4-w
      endif
      if(zbb.eq.0) zbb=epssm
      alim=0.0
      blim=100
      call dqag(fpd4re,alim,blim,epsabs,epsrel,6,resr,abserr,neval,
     *     ier,nlimit,lenw,last,iwork,work)
      if(ier.ne.0) goto 100
      call dqag(fpd4im,alim,blim,epsabs,epsrel,6,resi,abserr,neval,
     *     ier,nlimit,lenw,last,iwork,work)
      if(ier.ne.0) goto 100
      res=dcmplx(resr,resi)
      if(dimag(w).gt.epssm.and.dble(w).gt.0)  then
         alim=-1.0+epssm
         blim=1.0-epssm
         call dqag(fn4resre,alim,blim,epsabs,epsrel,6,resr,abserr,
     *        neval,ier, nlimit,lenw,last,iwork,work)
         call dqag(fn4resim,alim,blim,epsabs,epsrel,6,resi,abserr,
     *        neval,ier, nlimit,lenw,last,iwork,work)
         res=res-dcmplx(resr,resi)
      else if(dabs(dimag(w)).lt.epssm.and.dble(w).gt.0)  then
         alim=-1.0+epssm
         blim=1.0-epssm
         call dqag(fn4resre,alim,blim,epsabs,epsrel,6,resr,abserr,
     *        neval,ier, nlimit,lenw,last,iwork,work)
         call dqag(fn4resim,alim,blim,epsabs,epsrel,6,resi,abserr,
     *        neval,ier, nlimit,lenw,last,iwork,work)
         res=res-dcmplx(resr,resi)/2
      endif
      return
 100  flag = .true.
      call prerr(zaa,zbb,bbi)
      return
      end
      
      double precision function fn4re(r)
      double complex fn4
      double precision r
      external fn4
      fn4re=dble(fn4(r))
      end function fn4re
      
      double precision function fn4im(r)
      double complex fn4
      double precision r
      external fn4
      fn4im=dimag(fn4(r))
      end function fn4im
      
      double complex function fn4(r)
      double precision gn1
      double precision r,rr,abserr,alim,blim,res,sqrtpi,bbi
      double complex w,sqw,zaa,zbb,zcc,zdd
      common /fngncom/ rr
      common /knmcom/ mf,nf,bbi,zaa,zbb,zcc,zdd,w,sqw
      double precision epssm,epsmd,epslg,epsabs,epsrel
      integer nlimit,lenw,ier,last,neval,nf,mf
      parameter (epssm=1.0e-12,epsmd=1.0e-8,epslg=1.0e-6,
     *     epsrel=1.0e-8,epsabs=1.0e-12, nlimit=2000,lenw=8000,
     *     sqrtpi = 1.77245385090552)
      integer iwork(nlimit)
      double precision work(lenw)
      external gn1
      rr=r
      alim=-1.0+epssm
      blim=1.0-epssm
      CALL DQAG(gn1,alim,blim,epsabs,epsrel,6,res,abserr,
     *     neval,ier, nlimit,lenw,last,iwork,work)
      if(ier.ne.0) call prerr(zaa,zbb,bbi)
      fn4=4*res*r**(nf+1)/((r**2-w)**2*sqrtpi)
c      fn3=4*res*r**(nf+1)/((r**2-w)*sqrtpi)
      return
      end function fn4
      
      double complex function fn4res(mu)
      double precision bbi,nu,mu,sqrtpi
      double complex zaa,zbb,zcc,zdd,w,sqw,yb,xb,rr,J0,i,J1,cdj0,
     *     cdj1,cby0,cdy0,cdy1,cby1
      integer mf,nf
      common /knmcom/ mf,nf,bbi,zaa,zbb,zcc,zdd,w,sqw
      parameter(i=dcmplx(0,1),sqrtpi = 1.77245385090552)
      nu=dsqrt(2*(1-mu**2))
      yb=mu*sqw+zbb/2
      xb=dsqrt(2*bbi)*nu*sqw
      call cjy01(xb,J0,CDJ0,J1,CDJ1,CBY0,CDY0,CBY1,CDY1)
      fn4res=4*i*sqrtpi*nu**(nf-1)*yb**mf*sqw**nf*
     *     (J0**2*(0.5d0*nf/w
     *     +mu*mf/(2*mu*w+sqw*zbb)-2+mu**2-0.5d0*zbb*mu/sqw)
     *     -dsqrt(2*bbi)*nu/sqw*J0*J1)
     *     *cdexp(-yb**2-nu**2*sqw**2)
c      fn3res=2*i*sqrtpi*nu**(nf-1)*yb**mf*J0**2*sqw**nf*
c     *     cdexp(-nu**2*sqw**2-yb**2)
      return
      end function fn4res

      double precision function fn4resre(mu)
      external fn4res
      double precision mu
      double complex fn4res
      fn4resre=dble(fn4res(mu))
      return
      end function fn4resre

      double precision function fn4resim(mu)
      external fn4res
      double precision mu
      double complex fn4res
      fn4resim=dimag(fn4res(mu))
      return
      end function fn4resim

      double precision function Fpd4re(s)
      double complex Fpd4
      external Fpd4
      double precision s
      Fpd4re=dble(Fpd4(s))
      return
      end function Fpd4re

      double precision function Fpd4im(s)
      double complex Fpd4
      external Fpd4
      double precision s
      Fpd4im=dimag(Fpd4(s))
      return
      end function Fpd4im

      
      double complex function Fpd4(s)
      double precision s,xbr,Jr0,bbi
      integer mf,nf,ierr,nz
      double complex z1,z2,zaa,zbb,zcc,zdd,Gm,weidGm4,w,zr,sqw
      common /knmcom/ mf,nf,bbi,zaa,zbb,zcc,zdd,w,sqw
      external weidGm4
      zr=cdsqrt(4.0*w-2.0*s)
      z1=0.5*(zbb+zr)
      z2=0.5*(zbb-zr)
      Gm=weidGm4(z1,z2,mf)
      xbr=dsqrt(bbi*2.0*s)
      JR0=DBESJ0(XBR)
      Fpd4=dexp(-s)*Jr0**2*Gm*s**((nf-1)*0.5d0)
      return
      end function Fpd4
      
      double complex function weidGm4(z1,z2,m)
      double complex z1,z2,Gm,GZ0,wz01,wz02,i,zb,zd
      double precision limsingsm,sqrtpi,limsinglg
      integer m,k
      parameter (limsingsm = 1.0e-12,
     *     limsinglg=1.0e-6,sqrtpi = 1.77245385090552)
      external wofzwh2
      logical flag
      i=dcmplx(0,1)
      zd=0.5d0*(z1-z2)
      zb=0.5d0*(z1+z2)
      call wofzwh2(z1,z2,wz01,wz02,m,flag)

      GZ0=i*sqrtpi*(wz01*z1**m*(m/z1-2.0d0*z1-1.0d0/zd)
     *     +wz02*z2**m*(m/z2-2.0d0*z2+1.0d0/zd))
      weidGm4=GZ0-2*(z1**m+z2**m)
c     if (m.ge.1) then
c     weidGm2=weidGm2-z1**(m-1)*(2/sqrtpi+1/zd)
c     *        -z2**(m-1)*(2/sqrtpi-1/zd)
      if (m.ge.2) then
         do 50 k=2,m-1
            weidGm4=weidGm4+(1.0/sqrtpi)*((k-1)*
     *           (z1**(k-2)+z2**(k-2))-(z1**(k-1)-z2**(k-1))/zd)
     *           *dgamma((m-k+1)*0.5d0)
c     *           (m*(z1**(k-2)+z2**(k-2))-2.0*(z1**k+z2**k)
c     *           +(z1**(k-1)-z2**(k-1))/zd)
 50      continue
      endif
c     endif
      weidGm4=0.25d0*weidGm4/zd**2
      return
      end function weidGm4
      
      subroutine Knmvec(za,zb,zc,zd,b,n,m,numza,res)
Cf2py double complex dimension(numza), intent(in) :: za
Cf2py double complex, intent(in) :: zb
Cf2py double complex, intent(in) :: zc
Cf2py double complex, intent(in) :: zd
Cf2py double precision, intent(in) :: b
Cf2py integer, intent(in) :: n
Cf2py integer, intent(in) :: m
Cf2py integer,optional,depend(za) , intent(in) :: numza=len(za)
Cf2py double complex dimension(numza),depend(numza) ,intent(out) :: res
      double precision b
      double complex za(numza),res(numza),zb,zc,zd
      integer n,m,k,numza
      external knmzpd
      do 10 k=1,numza
         call knmzpd(za(k),zb,zc,zd,b,n,m,res(k))
 10   continue
      return
      end

      subroutine dKnmvec(za,zb,zc,zd,b,n,m,numza,res)
Cf2py double complex dimension(numza), intent(in) :: za
Cf2py double complex, intent(in) :: zb
Cf2py double complex, intent(in) :: zc
Cf2py double complex, intent(in) :: zd
Cf2py double precision, intent(in) :: b
Cf2py integer, intent(in) :: n
Cf2py integer, intent(in) :: m
Cf2py integer,optional,depend(za) , intent(in) :: numza=len(za)
Cf2py double complex dimension(numza),depend(numza) ,intent(out) :: res
      double precision b
      double complex za(numza),res(numza),zb,zc,zd
      integer n,m,k,numza
      external dknmzpd
      do 10 k=1,numza
         call dknmzpd(za(k),zb,zc,zd,b,n,m,res(k))
 10   continue
      return
      end

      
      subroutine Ynmvec(za,zb,zc,zd,b,n,m,numza,res)
Cf2py double complex dimension(numza), intent(in) :: za
Cf2py double complex, intent(in) :: zb
Cf2py double complex, intent(in) :: zc
Cf2py double complex, intent(in) :: zd
Cf2py double precision, intent(in) :: b
Cf2py integer, intent(in) :: n
Cf2py integer, intent(in) :: m
Cf2py integer,optional,depend(za) , intent(in) :: numza=len(za)
Cf2py double complex dimension(numza),depend(numza) ,intent(out) :: res
      double precision b
      double complex za(numza),res(numza),zb,zc,zd
      integer n,m,k,numza
      external inmzpd
      do 30 k=1,numza
         call jnmzpd(za(k),zb,zc,zd,b,n,m,res(k))
 30   continue
      return
      end
