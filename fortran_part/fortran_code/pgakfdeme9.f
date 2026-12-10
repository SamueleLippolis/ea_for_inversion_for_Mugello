      program pgakf

      implicit none

c ultimo aggiornamento 29.09.2005

      integer ife,imax,iss,itpm,iw,legge,lpar,lstat,lunpq,ns,nround,
     . nsl,nsampl
      parameter( lstat = 800, lpar = 16, lunpq = 2, nsl = 256 )
      integer  mpq(2,lstat),  vivt(lstat)
      integer vint(lstat)

      character*72 file
      character*20 equake

      real eps, res, smo
      real vkat(lstat), vkon(lstat), vlat(lstat), vlon(lstat)
      real vds(lstat), vkf(lstat)
      real re0v(lstat,2), the0v(lstat), tv(nsl,lstat,2), vpar(lpar),
     . yv(4,nsl,lstat,2)
      real wk0, wk1

      real feps, funzkf

      common/funz1/ife,imax,itpm,iw,legge,nround,ns,mpq,nsampl,wk0,wk1
      common/funz2/eps,smo,vds,vkf,vpar,vkat,vkon,vlat,vlon,vint,vivt
      common/funz3/re0v,the0v,tv,yv

      integer ip,stringlen
      integer ibest


c.......definizione variabili pgapack
      include 'pgapackf.h'
      integer npop,niter,nparam,irand,i
      integer          ctx,p,pop 

      integer   lower(11), upper(11)
      common /limit/lower,upper

      real rlower(10),rupper(10)
      integer ia,m1,m2,n,j

      double precision funcval
      external funcval


      double precision probcross,probmut
      integer popsize,numreplace,nrestart,iran,kran,iu1,iu2

c.......DEMES..
c....... deme(n.demes,n.alleles,n.individui)
      integer id,iter
      integer deme,ndemes,ide
      common/demes/deme(50,11,5000),ndemes,ide
      integer id1,iran1,iran2,jbest,ip1,ip2
cg      double precision demefit(50,500),bestfit(50)
      real dista,distd
      real rdistdeme
      common rdistdeme
      integer ireplace
      double precision evaluat(50,5000)


c itpm = 1 faglia unidirezionale;
c itpm = 2 faglia bidirezionale;
      itpm = 2
c iw = 0 modalita` inversione sul semplice valore al sito;
c iw = 1 modalita` inversione sul valore al sito con pesatura inverso
c        area poligino.
c     iw = 0
c legge = legge trasformazione valore kf in intensita`, mettere 2.
c      legge = 2
c nrnd = collegato a legge, mettere sempre 2.
c      nrnd = 2

c calcolo precisione di macchina
      eps=1.0
      eps = feps( eps )
      write(*,*)' EPS = ',eps
c>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>
c23456789a123456789b123456789c123456789d123456789e123456789f123456789g12
      

      open(3,file='pgakf9.conf')
      
      read(3,*)
      read(3,*) npop,niter,irand
      read(3,*)
      read(3,*) (rlower(i),i=1,10)
      read(3,*)
      read(3,*) (rupper(i),i=1,10)
      read(3,*)
      read(3,*) ireplace 
      read(3,*)
      read(3,*) ndemes    
      read(3,*)
      read(3,*) rdistdeme
      read(3,*)
      read(3,*) file
      read(3,*)
      read(3,*) nsampl
      read(3,*)
      read(3,*) ns
      read(3,*)
      read(3,*) iw
      read(3,*)
      read(3,*) legge, nround
      read(3,*)
      read(3,*) wk0, wk1
      read(3,*)
      read(3,*) ife, imax

      iss = log10(1.0e+23*ife)
      write(*,*) 'seismic moment exponent [dyne cm]', iss

      if(nsampl.gt.nsl) then
	write(6,*) 'numero campionamento nsampl ERRATO!'
        stop
      endif
      
      close(3)
      do i=1,2
         lower(i)=nint(rlower(i)*100.)
         upper(i)=nint(rupper(i)*100.)
      enddo
      do i=3,5
         lower(i)=nint(rlower(i))
         upper(i)=nint(rupper(i))
      enddo
         lower(6)=nint(rlower(6)*10.)
         upper(6)=nint(rupper(6)*10.)
      do i=7,10
         lower(i)=nint(rlower(i)*100.)
         upper(i)=nint(rupper(i)*100.)
      enddo
      
      nparam=11

      lower(11)=1
      upper(11)=99

c lettura piano quotato.
      call readpq( iw, lstat, lunpq, ns, file, mpq, vlat, vlon )



      write(*,*)'lower =',(lower(i),i=1,10)
      write(*,*)'upper =',(upper(i),i=1,10)



      ctx = PGACreate      (PGA_DATATYPE_INTEGER,nparam,PGA_MINIMIZE)

      
      call PGASetPopSize                     (ctx,npop)
      call PGASetIntegerInitRange            (ctx,lower,upper)
      call PGASetMaxGAIterValue              (ctx,niter)
      call PGASetRandomSeed                  (ctx,irand)
      call PGASetMutationBoundedFlag         (ctx,PGA_TRUE)
      call PGASetNumReplaceValue             (ctx,ireplace)
      call PGASetCrossoverProb               (ctx,0.9d0) 
      call PGASetMutationProb                (ctx,0.06d0)
      call PGASetRestartFlag                 (ctx,PGA_TRUE)
      call PGASetRestartFrequencyValue       (ctx,10)
      call PGASetFitnessType                 (ctx,PGA_FITNESS_RANKING)
      call PGASetNoDuplicatesFlag            (ctx,PGA_TRUE)

c      call PGASetPopReplaceType    (ctx,PGA_POPREPL_BEST)


c23456789a123456789b123456789c123456789d123456789e123456789f123456789g12

      call PGASetUp                      (ctx)


c......probcross  = prob. di crossover e mutazione
c......probmut    = prob. di mutazione 
c......popsize    = individui nella popolazione
c......numreplace = n. indiv. sostituiti con cross. e mut.
c......nrestart   = n. generazioni prima di reinizializzare la gen.
      probcross  = PGAGetCrossoverProb   (ctx)
      probmut    = PGAGetMutationProb    (ctx)
      popsize    = PGAGetPopSize         (ctx)
      numreplace = PGAGetNumReplaceValue (ctx)
      nrestart   = PGAGetRestartFrequencyValue (ctx)

      stringlen  = PGAGetStringLength(ctx)

      write(*,*)'popsize,numreplace,probcross,probmut,nrestart : ',
     &popsize,numreplace,probcross,probmut,nrestart
c

c......calcola il fit del I deme           
    

      call duplicate                (ctx,PGA_OLDPOP,1,popsize)       
      call PGAEvaluate              (ctx,PGA_OLDPOP,funcval,NULL)
      call PGAFitness               (ctx,PGA_OLDPOP)
      call PGASortPop               (ctx,PGA_OLDPOP)

      do ip=1,popsize
         j= PGAGetSortedPopIndex(ctx,ip)+1
	 do ia=1,11
	    deme(1,ia,ip)=PGAGetIntegerAllele(ctx,j,PGA_OLDPOP,ia)
         enddo

	 evaluat(1,ip)=PGAGetEvaluation(ctx,j,PGA_OLDPOP)

      enddo



        write(*,*)'DEME n. 1'
        do ip=1,popsize
           write(*,*)(deme(1,ia,ip),ia=1,11),
     &     ' eval : ',  evaluat(1,ip)
        enddo

      write(*,*)'best fit iniziale deme ',1,'  : ',
     &evaluat(1,1)



c.......seleziona gli altri ndemes-1 demes iniziali e ne calcola il fit
      do 10 id=2,ndemes
	ide=id
        do 20 ip=1,popsize

      call PGASetEvaluationUpToDateFlag(ctx,ip,PGA_OLDPOP,PGA_FALSE)
 
          do ia=1,11

            iran1=PGARandomInterval(ctx,lower(ia),upper(ia))
            call PGASetIntegerAllele(ctx,ip,PGA_OLDPOP,ia,iran1)
   
          enddo   
20      continue
    
      call distance (ctx,PGA_OLDPOP,id,rdistdeme)

      call PGAEvaluate              (ctx,PGA_OLDPOP,funcval,NULL)
      call PGAFitness (ctx,PGA_OLDPOP)
      call PGASortPop               (ctx,PGA_OLDPOP)

      do ip=1,popsize
         j= PGAGetSortedPopIndex(ctx,ip)+1
	 do ia=1,11
	    deme(id,ia,ip)=PGAGetIntegerAllele(ctx,j,PGA_OLDPOP,ia)
         enddo

	 evaluat(id,ip)=PGAGetEvaluation(ctx,j,PGA_OLDPOP)

      enddo


        write(*,*)'DEME n. ',id
        do ip=1,popsize
           write(*,*)(deme(id,ia,ip),ia=1,11),
     &     ' eval : ',  evaluat(id,ip)
        enddo

        write(*,*)'best fit iniziale deme ',id,'  : ',
     &  evaluat(id,1)

10    continue

c.............START >>>>>>>>>>>
         iter=0
100      if(iter.le.niter) then
	 iter=iter+1

         write(*,*)'*****************************'
         write(*,*)'ITERATION N. ',iter

      do 110 id=1,ndemes
  
        do ip=1,popsize           
          do ia=1,11
      call PGASetIntegerAllele(ctx,ip,PGA_OLDPOP,ia,deme(id,ia,ip))
          enddo
      call PGASetEvaluation (ctx,ip,PGA_OLDPOP,evaluat(id,ip))
      call PGASetEvaluationUpToDateFlag(ctx,ip,PGA_OLDPOP,PGA_TRUE)
        enddo

        call PGASelect                  (ctx,PGA_OLDPOP)

c..... CROSSOVER E MUTAZIONE >>>>
      n=popsize-numreplace
      do i=1,n
         call PGACopyIndividual(ctx,i,PGA_OLDPOP,i,PGA_NEWPOP)
      enddo

c......crossover
      
      do i=n+1,popsize,2

         m1=PGASelectNextIndex(ctx)
         m2=PGASelectNextIndex(ctx)
	 if(m1.eq.m2) m2=PGASelectNextIndex(ctx)
	 m1=m1+1
	 m2=m2+1


         if(PGARandomFlip(ctx,probcross).eq.PGA_TRUE) then

           call PGACrossover(ctx,m1,m2,PGA_OLDPOP,i,i+1,
     &     PGA_NEWPOP)
       call PGACopyIndividual(ctx,i,PGA_NEWPOP,i,PGA_NEWPOP)
       call PGACopyIndividual(ctx,i+1,PGA_NEWPOP,i+1,PGA_NEWPOP)
       call PGASetEvaluationUpToDateFlag(ctx,i,PGA_NEWPOP,PGA_FALSE)
       call PGASetEvaluationUpToDateFlag(ctx,i+1,PGA_NEWPOP,PGA_FALSE)
cc        write(*,*)' CROSSOVER m1 m2 i i+1 = ',m1,m2,i,i+1
cc        write(*,*)(PGAGetIntegerAllele(ctx,i,PGA_NEWPOP,ia),ia=1,11)
cc        write(*,*)(PGAGetIntegerAllele(ctx,i+1,PGA_NEWPOP,ia),ia=1,11)
cc        write(*,*)'<<<<<<<<<<<<<<<'

	 else
	 
       call PGACopyIndividual(ctx,i,PGA_OLDPOP,i,PGA_NEWPOP)
       call PGACopyIndividual(ctx,i+1,PGA_OLDPOP,i+1,PGA_NEWPOP)

	 endif

c.....mutazione               

           if(PGARandomFlip(ctx,probmut).eq.PGA_TRUE) then

             iran = PGARandomInterval(ctx,1,stringlen)
             kran = PGARandomInterval(ctx,lower(iran),upper(iran))
             call PGASetIntegerAllele(ctx,i,PGA_NEWPOP,
     &       iran,kran)
       call PGASetEvaluationUpToDateFlag(ctx,i,PGA_NEWPOP,PGA_FALSE)

           endif

           if(PGARandomFlip(ctx,probmut).eq.PGA_TRUE) then

             iran = PGARandomInterval(ctx,1,stringlen)
             kran = PGARandomInterval(ctx,lower(iran),upper(iran))
             call PGASetIntegerAllele(ctx,i+1,PGA_NEWPOP,
     &       iran,kran)
       call PGASetEvaluationUpToDateFlag(ctx,i+1,PGA_NEWPOP,PGA_FALSE)

           endif

      enddo
c.........>>>>>>>>>>>>>>> DIVERSO E DISTANTE DAGLI ALTRI ?

c........controlla che ogni individuo sia diverso dagli altri del suo deme

500   do 200 ip1=1,popsize

         do 300 ip2=1,popsize  
           
            iu1 = 1

            if(ip1.eq.ip2)goto 300

            do ia=1,stringlen
              if(PGAGetIntegerAllele(ctx,ip2,PGA_NEWPOP,ia).ne.
     &        PGAGetIntegerAllele(ctx,ip1,PGA_NEWPOP,ia)) iu1=0
            enddo

c......................

         if(iu1.eq.1) then    
cc        write(*,*)'IU1 ===== 1'
             iran = PGARandomInterval(ctx,1,stringlen)
             kran = PGARandomInterval(ctx,lower(iran),upper(iran))
             call PGASetIntegerAllele(ctx,ip2,PGA_NEWPOP,
     &       iran,kran)
       call PGASetEvaluationUpToDateFlag(ctx,ip2,PGA_NEWPOP,PGA_FALSE)
	 endif
300      continue

200   continue

         if(rdistdeme.le.0.0001) goto 400

c........controlla che che l'individuo sia distante dagli ind. degli altri demes

         do ide=1,id-1

           do ip1=1,popsize
	     
	     do ip2=1,popsize

              distd=0.0

              do ia=1,stringlen

                distd=distd+abs(float(
     &          PGAGetIntegerAllele(ctx,ip2,PGA_NEWPOP,ia)-
     &          deme(ide,ia,ip1)))/
     &          float(upper(ia)-lower(ia))

              enddo

             distd=distd/stringlen

             if(distd.lt.rdistdeme) then    
	       
ccc	       write(*,*)'*****VICINO*****ip2,ip1***',ip2,ip1

               iran = PGARandomInterval(ctx,1,stringlen)
               kran = PGARandomInterval(ctx,lower(iran),upper(iran))
               call PGASetIntegerAllele(ctx,ip2,PGA_NEWPOP,
     &         iran,kran)
       call PGASetEvaluationUpToDateFlag(ctx,ip2,PGA_NEWPOP,PGA_FALSE)

	     endif

            enddo

          enddo

        enddo

400      continue
c......................


c.......CONTINUA..........

        call PGAEvaluate                (ctx,PGA_NEWPOP,funcval,NULL)
        call PGAFitness                 (ctx,PGA_NEWPOP)
        call PGASortPop                 (ctx,PGA_NEWPOP)

ccc        write(*,*)'SORTED >'
      do ip=1,popsize
         j= PGAGetSortedPopIndex(ctx,ip)+1
	 do ia=1,11
	    deme(id,ia,ip)=PGAGetIntegerAllele(ctx,j,PGA_NEWPOP,ia)
         enddo

	 evaluat(id,ip)=PGAGetEvaluation(ctx,j,PGA_NEWPOP)

ccccc     write(*,*)(deme(id,ia,ip),ia=1,11),'eval. = ',evaluat(id,ip)

      enddo
ccc           write(*,*)'<<<<SORTED'

c23456789a123456789b123456789c123456789d123456789e123456789f123456789g12

           write(*,*)'-----------------------------------------'
           write(*,*)'DEME #',id
           write(*,*)'fitness = ',evaluat(id,1)
           write(*,*)'best string : '
           write(*,*)(deme(id,ia,1),ia=1,11)

c           do ip=1,popsize
c            write(*,*)(deme(id,ia,ip),ia=1,11),' fit= ',evaluat(id,ip)
c           enddo
      
      call PGAUpdateGeneration   (ctx,null)

110   continue

cccccc      call PGAUpdateGeneration   (ctx,null)

      goto 100


      endif
      call PGADestroy(ctx)
    
      stop
      end

c>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

      double precision function funcval(ctx,p,pop)
      implicit none
      include 'pgapackf.h'

      integer     ctx, p, pop

c
c
c
      integer ife,imax,itpm,iw,legge,lpar,lstat,lunpq,nround,ns,nsampl,
     . nsl
      parameter( lstat = 800, lpar = 16, lunpq = 2, nsl = 256 )

      integer mpq(2,lstat),vivt(lstat)
      integer  vint(lstat)
   
      character*20 equake

      real eps,res,smo,ss
      real vkat(lstat),vkon(lstat),vlat(lstat),vlon(lstat)
      real vds(lstat),vkf(lstat)
      real re0v(lstat,2),the0v(lstat),tv(nsl,lstat,2),vpar(lpar),
     & yv(4,nsl,lstat,2)
      real wk0, wk1

      real feps,funzkf                   

      real dt


      common/funz1/ife,imax,itpm,iw,legge,nround,ns,mpq,nsampl,wk0,wk1
      common/funz2/eps,smo,vds,vkf,vpar,vkat,vkon,vlat,vlon,vint,vivt
      common/funz3/re0v,the0v,tv,yv


      character par*8

      real rr
      real vp1,vp2,vp3,vp4,vp5,vp6,vp8,vp16,vp10,vp11,vp12
      character buff1*100
      integer ii



c
c

c vpar(1) = latitudine  epicentrale.
c vpar(2) = longitudine epicentrale.
c vpar(3) = strike.
c vpar(4) = rake.
c vpar(5) = dip.
c vpar(6) = profondita.
c vpar(7) = lpiu, L+.
c vpar(8) = machp, mach +.
c vpar(9) = nsampl, numero campioni.
c vpar(10) = vs, velocita` delle onde S.
c vpar(11) = dt, intervallo campionamento segmento di faglia.
c vpar(12) = 1
c vpar(13) = 0
c vpar(14) = lmen, L-.
c vpar(15) = 0
c vpar(16) = machn, mach -.
c
      vp1 = float(PGAGetIntegerAllele(ctx,p,pop,1))*0.01   
      vp2 = float(PGAGetIntegerAllele(ctx,p,pop,2))*0.01
      vp3 = float(PGAGetIntegerAllele(ctx,p,pop,3))
      vp4 = float(PGAGetIntegerAllele(ctx,p,pop,4))
      vp5 = float(PGAGetIntegerAllele(ctx,p,pop,5))
      vp6 = float(PGAGetIntegerAllele(ctx,p,pop,6))*0.10
      vp8 = float(PGAGetIntegerAllele(ctx,p,pop,7))*0.01
      vp16= float(PGAGetIntegerAllele(ctx,p,pop,8))*0.01
      vp10= float(PGAGetIntegerAllele(ctx,p,pop,9))*0.01

      smo     = float(PGAGetIntegerAllele(ctx,p,pop,10))

      
c23456789a123456789b123456789c123456789d123456789e123456789f123456789g12

      ss=(1.0e+23)*ife
      rr=(wk1*alog10(smo*ss)-wk0)
      rr=10.00**rr
cg>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

      vp11=rr*float(PGAGetIntegerAllele(ctx,p,pop,11))/100.  
      vp12=rr-vp11

      write(buff1,'(2(f7.2,1x),3(f4.0,1x),f4.1,1x,3(f6.2,1x),
     & f8.2,1x,2(f6.2,1x))')
     &vp1,vp2,vp3,vp4,vp5,vp6,vp8,vp16,vp10,smo,vp11,vp12
      
      
      read(buff1,'(2(f7.2,1x),3(f4.0,1x),f4.1,1x,3(f6.2,1x),
     & f8.2,1x,2(f6.2,1x))')
     &(vpar(ii),ii=1,6),vpar(8),vpar(16),vpar(10),smo,vpar(7),vpar(14)

      smo=smo*ss

c      vpar(1)=vp1
c      vpar(2)=vp2
c      vpar(3)=vp3
c      vpar(4)=vp4
c      vpar(5)=vp5
c      vpar(6)=vp6
c      vpar(8)=vp8
c      vpar(16)=vp16
c      vpar(10)=vp10
c      vpar(7)=vp11
c      vpar(14)=vp12


c      write(*,*)'in funcval'

c      write(*,*) vpar(1),vpar(2),vpar(3),vpar(4),vpar(5),vpar(6)
c      write(*,*) vpar(7),vpar(14),vpar(8),vpar(16),vpar(10),smo
      
      dt=0.05

      vpar(9)=float(nsampl)
      vpar(11)=dt
      vpar(12)=1.0
      vpar(13)=0.0
      vpar(15)=0.0

c23456789a123456789b123456789c123456789d123456789e123456789f123456789g12
      funcval=dble(funzkf(imax,itpm,iw,legge,lpar,nround,ns,nsampl,
     . eps,
     . smo,mpq,vds,vkf,vpar,vkat,
     . vkon,vlat,vlon,vint,vivt,
     . re0v,the0v,tv,yv))

c       write(*,*)'fitness = ',funcval

      return
      end
c#######################################################################
c
c
c***********************************************************************
      subroutine readpq( iw, lstat, lunpq, ns, filoss, mpq, vlat, vlon )
c***********************************************************************
c                                                                      *
c   Subroutine for observed data and best synthesis reading.           *
c                                                                      *
c***********************************************************************
      implicit none

      integer i, iw, lstat, lunpq, n, ns
      integer  mpq(2,lstat)

      character*72 filoss
      real vlat(lstat), vlon(lstat)


      open( lunpq, file = filoss, status = 'old' )

      n = 0
      do 1 i = 1, lstat
c observed data reading.
        if( iw.eq.0 ) then
          mpq(2,i) = 1
          read(lunpq,*, end = 2) vlon(i), vlat(i), mpq(1,i)
          n = n + 1

        elseif( iw.eq.1 ) then
          read(lunpq,*, end = 2) vlon(i), vlat(i), mpq(1,i), mpq(2,i)
          n = n + 1

        endif

   1  continue
   2  continue
c checking for same number of data like finso stations.
      if( n.ne.ns ) then
        write(6,'(A)') char(7)
        write(6,'(A)') 'ERROR!!!'
        write(6,'(A)') 'finso stations and observed data have not'
        write(6,'(A)') 'same number of data'
        ns=n  
      endif

      return
      end
c

      real function funzkf( imax, itpm, iw,  legge, lpar, nround, ns,
     . nsampl, eps, smo, mpq, vds, vkf, vpar, vkat, vkon, vlat, vlon,
     . vint, vivt, re0v, the0v, tv, yv )
c***********************************************************************
c                                                                      *
c   Autore         : Franco Pettenati                                  *
c                                                                      *
c   data ultima rev: 10.01.2002                                        *
c                                                                      *
c   versione       : 2.0                                               *
c                                                                      *
c***********************************************************************
      implicit none

      integer imax, itpm, iw, legge, lpar, ls1, nround, ns, nsampl
      integer mpq(2,ns), vint(ns), vivt(ns)

      real deg, eps, pig, res, smo
      real re0v(ns,2), the0v(ns), tv(nsampl,ns,2), yv(4,nsampl,ns,2)
      parameter( deg = 180., pig = 3.14159265 )
      real vkat(ns), vkon(ns), vds(ns), vkf(ns), vlat(ns), vlon(ns),
     . vpar(lpar)

c calculation of components of kinematic function KF over each site.
      do ls1 = 1, itpm
        call finto( ls1, lpar, ns, nsampl, deg, eps, pig, vkat, vkon,
     .  vlat, vlon, vpar, re0v, the0v, tv, vivt, yv )
      enddo

c vectorial sum of components of kinematic function KF.
      call sumft( itpm, lpar, ns, nsampl, eps, vlat, vlon,
     . vpar, re0v, the0v, tv, yv, vds, vkf )

c trasformation of KF in intensity value and format of data for IDL
c software.
      call kf2int( imax, legge, lpar, nround, ns, deg, pig, smo, vds,
     . vkf, vint, vlat, vlon, vpar,mpq )

c inquire requested.
c ................ synthesis.
      call cmpres( iw, ns, vint, mpq,  res )

      funzkf = res

      return
      end

c***********************************************************************
      real function feps( eps )
c***********************************************************************
c*                                                                    **
c*    Funzione per il calcolo della precisione di macchina.           **
c*                                                                    **
c***********************************************************************
      implicit none

      integer i
      real a, eps

      do i = 1, 10000
        feps = eps
        eps = eps*0.5
        a = 1. + eps
        if( a.eq.1. ) return
      enddo

      end

c***********************************************************************
      subroutine finto( ls1, lpar, ns, nsp, deg, EPS, pig,
     . vkat, vkon, vlat, vlon, vpar, re0v, the0v, tv, vivt, yv )
************************************************************************
*                                                                      *
*     THE NEAR-SOURCE RANGE OF DISTANCES. THE EFFECTS ARE EVALUATED    *
*     IN THE TIME DOMAIN AND FOURIER TRANSFORMED TO THE FREQUENCY      *
*     DOMAIN.                                                          *
*                                                                      *
*     THEORY. THE DERIVATIVE OF THE SOURCE TIME FUNCTION (I.E.: THE    *
*     SLIP VELOCITY TIME HISTORY) IS TO BE CONVOLVED WITH THE SOURCE   *
*     FINITENESS FUNCTION. THIS FUNCTION IS THE PRODUCT OF THE FRACTURE*
*     VELOCITY, THE RADIATION PATTERN, THE GEOMETRICAL SPREADING, THE  *
*     DIRECTIVITY  1/(1-M*COS(TH))  AND THE TIME WINDOW DEFINED BY THE *
*     ARRIVAL TIMES OF THE STARTING AND STOPPING PHASES. (SEE MADARIAGA*
*     AND BERNARD, 1985, J. GEOPHYS., 58, 73-81).                      *
*     A FACTOR  MU/(4*PI*RHO*BETA**3)  SHOULD MULTIPLY THE CONVOLUTION *
*     IN ORDER TO OBTAIN THE VALUE OF THE GROUND DISPLACEMENT          *
*     FOR A FAULT OF UNIT WIDTH. THIS FACTOR IS OMITTED.               *
*     FOR COMPARISON,  SIN(X)/X, THE SPECTRUM OF THE APPARENT RUPTURE  *
*     TIME WINDOW IS COMPUTED.  X=PI*F*TAF.                            *
*                                                                      *
*     ASSUMPTIONS: THE SOURCE IS SUPPOSED TO BE LINEAR, HORIZONTAL, OF *
*     CONSTANT MECHANISM AND RUPTURING AT CONSTANT VELOCITY. THE       *
*     RADIATION PATTERN, HOWEVER, CHANGES IN TIME SINCE THE MOTION     *
*     OF THE FAULT TIP CHANGES THE SOURCE-RECEIVER GEOMETRY. THE       *
*     MEDIUM IS A HOMOGENEOUS HALF SPACE. THE RAY THEORY (HIGH FREQUENC*
*     ASSUMPTION) IS ASSUMED TO HOLD. THIS REQUIRES THAT THE WAVE-     *
*     LENGTH BE LARGER THAN THE DISTANCE FROM THE NEAREST SEGMENT OF   *
*     THE FAULT.                                                       *
*                                                                      *
*     LIMITATIONS. ONLY THE HORIZONTAL COMPONENTS OF S-WAVE MOTION     *
*     ARE CONSIDERED. UNILATERAL SOURCES CONSIDERED ONLY; FOR BILATERAL*
*     SOURCES TWO RUNS ARE NECESSARY. SOURCE AT THE SURFACE NOT ALLOWED*
*     DEPTH SHOULD BE GREATER THAN 0.01.                               *
*                                                                      *
*     UNITS. LENGTH  : FAULT LENGTH                                    *
*            VELOCITY: S-WAVES VELOCITY                                *
*            TIME    : (FAULT LENGTH)/(S-W. VELOCITY)                  *
*                                                                      *
*     INPUT. THE PROGRAM WILL ASK THE NAME OF A FILE CONTAINING THE    *
*     NECESSARY INFORMATION. THE FILE MAY BE PREPARED EDITING THE      *
*     FIRST PART OF THE OUTPUT FILE WRITTEN BY THE PROGRAM.            *
*                                                                      *
*     OUTPUT. A FILE CONTAINING THE INPUT DATA AND THE FOLLOWING OUT-  *
*     PUT. AT EACH TIME STEP, THE DISTANCE OF THE STATION AND THE      *
*     ANGLE (THETA) BETWEEN THE FAULT STRIKE AND THE SOURCE-STATION    *
*     DIRECTION, THE GEOMETRICAL SPREADING, THE TAKE-OFF ANGLE, THE    *
*     RADIATION PATTERN OF THE EAST AND NORTH COMPONENTS OF SH AND     *
*     SV WAVES, AND THE FOUR SOURCE FINITENESS FUNCTIONS RESULTING     *
*     AS THE PRODUCT OF THE ABOVE QUANTITIES. FOLLOWING,               *
*     THE AMPLITUDE SPECTRUM OF THE 4 FINITENESS FUNCTIONS IS LISTED   *
*     TOGETHER WITH THE SPECTRUM OF THE APPARENT TIME WINDOW.          *
*                                                                      *
*     NOTES. THE TAKE-OFF ANGLE I IS 0 UPWARD. THE SOURCE-RECEIVER     *
*     GEOMETRY IS DEFINED WITH RESPECT TO THE EPICENTRE AND THE        *
*     POSITIVE DIRECTION OF THE FAULT STRIKE.                          *
*                                                                      *
************************************************************************
*                                                                      *
*     AUTHORS: C. CHIARUTTINI and L. SIROVICH                          *
*                                                                      *
************************************************************************
*                                                                      *
*     CDC/NOS VERSION - 1/06/87                                        *
*     revised version 29/07/93 Giuliana Rossi                          *
*     prepared output for plotting using subroutine cplot (cplot.dat)  *
*                                                                      *
*----------------------------------------------------------------------*
*                                                                      *
*     Sorgente proveniente da VM370, modificato da Muzio Bobbio per    *
*     HP-RISK, nel giugno '94 secondo i dati della seguente SCRIPT:    *
*                                                                      *
*     FILEDEF 10 DISK STRIK45N OUT                                     *
*                                                                      *
*----------------------------------------------------------------------*
*                                                                      *
*     modified 09/09/96 Giuliana Rossi and Franco Pettenati            *
*                                                                      *
*     modified january 97 Muzio Bobbio and Franco Pettenati            *
*     new accurate calculation of epicentral distances in km           *
*     by UTM projection with International Ellipsoide 1924;            *
*     subroutine PIGI, GIPI, NRHO and ARCMER.                          *
*                                                                      *
*----------------------------------------------------------------------*
*                                                                      *
*     modified 21/01/97 by Franco Pettenati: eliminated variable       *
*     character EJECT that apparentely works do not printing on file   *
*     ".out" the data of stations following the first!!!               *
*     I don't know why!                                                *
*                                                                      *
*     January 97 GENERAL MAQUILLAGE by Franco Pettenati.               *
*                                                                      *
************************************************************************
      INTEGER iopg,ivt,lpar,ls1,N,ns,nns
      integer vivt(ns)
      LOGICAL ALONG
      REAL I,I0,IMIN,IMAX,M,MACH,L
      REAL CTH,SINI,COSTHE
      DIMENSION RPMIN(4),RPMAX(4),YMIN(4),YMAX(4)
      DIMENSION vkat(ns), vkon(ns), vlat(ns), vlon(ns), vpar(lpar)
      real ALAT, ALON, AN, DIP, DEPTH, DT, FL, PHI, RAKE, SVEL
      real re0v(ns,2), the0v(ns), jna(50)
      real tv(nsp,ns,2), yv(4,nsp,ns,2)

      real RADPAT(4,0:nsp-1),GEOSP(0:nsp-1),DIRECT(0:nsp-1)

*     EPS IS THE PRECISION OF COMPUTATION, CHECK IT !
*     INPUT IS INITIALIZED TO 0, READ WILL THEN ASK FOR THE NAME

      DR=pig/deg


* LOADING DATA FROM FILE input.
      ALAT = vpar(1)
      ALON = vpar(2)
      PHI = vpar(3)
      RAKE = vpar(4)
      DIP = vpar(5)
      FL = vpar(7*ls1)
      DEPTH = vpar(6) / fl
      MACH = vpar(8*ls1)
      AN = vpar(9)
      N=int(AN)
      SVEL = vpar(10)
      DT = vpar(11)
      iopg = vpar(12)

      call font(iopg,ls1,ns,ALAT,ALON,deg,FL,PHI,pig,
     .re0v,the0v,vkat,vkon,vlat,vlon,jna)

      nns=0
      PHI=PHI*DR
      DIP=DIP*DR
      RAKE=RAKE*DR

      iplo = 0

      do nns = 1, ns
        ivt = 0
        ivz = 0

        RE0=re0v(nns,ls1) / fl
        THE0=the0v(nns)

* *** NEGATIVE AZIMUTHS ARE ALLOWED

   11   IF (THE0.LT.0) THE0=THE0+(deg*2)
        THE0=THE0*DR
        ALONG=MACH.GE.0
        M=ABS(MACH)
      
C------------------------------------------------------------------
C     START COMPUTATION
C     IN THE FOLLOWING, INDEX 0 REFERS TO EPI- OR HYPOCENTRE,
C     INDEX E TO SOURCE PROJECTION AT THE SURFACE.
C------------------------------------------------------------------

        DURAT=N*DT
        TF=ABS(1./M)
        R0SQ=RE0**2+DEPTH**2
        R0=SQRT(R0SQ)
        I0=ATAN(RE0/DEPTH)
        COTHE0=COS(THE0)

C     ANTI-STRIKE RUPTURE REQUIRES TO CHANGE THE0 TO PI-THE0

        IF(.NOT.ALONG) COTHE0=-COTHE0
        COSTH0=SIN(I0)*COTHE0
        R1SQ=R0SQ+1.-2.*R0*COSTH0*SIGN(1.,M)
        R1=SQRT(R1SQ)
        TAF=R1+TF-R0
        THMIN=1E10
        RMIN=1E10
        IMIN=1E10
        GSMIN=1E10
        DIRMIN=1E10
        THMAX=-1E10
        RMAX=-1E10
        IMAX=-1E10
        GSMAX=-1E10
        DIRMAX=-1E10
        DO K=1,4
          RPMIN(K)=1E10
          YMIN(K)=1E10
          RPMAX(K)=-1E10
          YMAX(K)=-1E10
        END DO

C-------------------------------------------------------------------
C     TIME SERIES COMPUTATION
C-------------------------------------------------------------------
        DO 100 J=0,N-1
      
C *** T IS TIME AT THE RECEIVER. T=0 IS START OF RUPTURE.

          T=J*DT+R0

C *** FIND SOURCE POINT FROM WHICH THE SIGNAL ARRIVES AT THE
C *** RECEIVER AT TIME T. THIS IS THE SOLUTION OF THE 'ISOCHRONE' EQ.

          A    =1-M*M
          BHALF=M*(M*R0*COSTH0-T)
          C    =-M*M*(R0SQ-T*T)
          L=(-BHALF-SQRT(BHALF**2-A*C))/A
        
          IF(ABS(L).LE.1) THEN
            ivt = ivt + 1

            R=SQRT(R0SQ+L*L-2*R0*L*COSTH0)
            COSTH=(R0*COSTH0-L)/R
          
C *** TH IS AN ANGLE BETWEEN DIRECTIONS (0-180 DEG), NOT AN AZIMUTH
C *** THE ACCURACY OF TH IS 1/1000 IF COSTH IS CLOSE TO 1

            TH=ACOS(COSTH)
         
            COSI=DEPTH/R
            RE=SQRT(RE0**2+L*L-2*RE0*L*COTHE0)
            SINI=RE/R
            I=ATAN2(SINI,COSI)
            CTH=COSTH
          
C *** COSTH SIGN WAS CHANGED IN CASE OF ANTI STRIKE RUPTURE

            IF (.NOT.ALONG) CTH=-CTH

            IF (ABS(ABS(CTH)-ABS(SINI)).GT.EPS) THEN
              COSTHE=CTH/SINI
              if(costhe.gt.0.999999) costhe=0.999999
              if(costhe.lt.-0.999999) costhe=-0.999999
              THE = ACOS(COSTHE)
            ELSE
              THE=0.
              IF (CTH*SINI.LT.0) THE=pig

C *** COSTH AND SINI CANNOT BE ZERO FOR BURIED SOURCES

            ENDIF

C *** THE IS AN AZIMUTH (0-360 DEG)
C *** THE AND THE0 ARE BOTH IN QUADRANTS 1-2 OR IN QUADRANTS 3-4

            IF(THE0.GT.pig) THE=2*pig-THE

C *** STATION AZIMUTH

            STAZ=PHI+THE
            RPSH=RAD(3,pig-I,STAZ,PHI,RAKE,DIP)
            RPSV=RAD(2,pig-I,STAZ,PHI,RAKE,DIP)

            IF(J.EQ.0) THEN
              RPSH0=RPSH
              RPSV0=RPSV
            END IF

            CPHITH=COS(STAZ)
            SPHITH=SIN(STAZ)
            RADPAT(1,J)=RPSH*CPHITH
            RADPAT(2,J)=-RPSH*SPHITH
            RADPAT(3,J)=-RPSV*SPHITH*COSI
            RADPAT(4,J)=-RPSV*CPHITH*COSI
            DIRECT(J)=1/(1-M*COSTH)
            GEOSP(J)=1/R

            DO K=1,4
              yv(K,J+1,nns,ls1) = RADPAT(K,J)*DIRECT(J)*GEOSP(J)*M
            END DO

            TH=TH/DR
            I=I/DR
            THMIN=MIN(THMIN,TH)
            THMAX=MAX(THMAX,TH)
            RMIN=MIN(RMIN,R)
            RMAX=MAX(RMAX,R)
            IMIN=MIN(IMIN,I)
            IMAX=MAX(IMAX,I)
            GSMIN=MIN(GSMIN,GEOSP(J))
            GSMAX=MAX(GSMAX,GEOSP(J))
            DIRMIN=MIN(DIRMIN,DIRECT(J))
            DIRMAX=MAX(DIRMAX,DIRECT(J))

            DO K=1,4
              RPMIN(K)=MIN(RPMIN(K),RADPAT(K,J))
              RPMAX(K)=MAX(RPMAX(K),RADPAT(K,J))
              YMIN(K)=MIN(YMIN(K),yv(K,J+1,nns,ls1))
              YMAX(K)=MAX(YMAX(K),yv(K,J+1,nns,ls1))
            END DO

          ELSE

            T = 0.
            TH=0
            DIRECT(J)=0
            R=0
            GEOSP(J)=0
            I=0

            DO K=1,4
              RADPAT(K,J)=0.
              yv(K,J+1,nns,ls1)=0.
            END DO

          END IF
          tv(j+1,nns,ls1) = T

 100    CONTINUE

        if( ls1.eq.1 ) then
          vivt(nns) = ivt+1
        elseif( ls1.eq.2 ) then
          if( vivt(nns).ge.ivt+1 ) then
            tv(vivt(nns),nns,1) = 0.
            tv(ivt+1,nns,2) = 0.
          elseif( vivt(nns).lt.ivt+1 ) then
            tv(vivt(nns),nns,1) = 9999.
            tv(ivt+1,nns,2) = 0.
          endif
        endif

        T1=R1+TF
        RPSH0E=RADPAT(1,0)
        RPSH0N=RADPAT(2,0)
        RPSV0E=RADPAT(3,0)
        RPSV0N=RADPAT(4,0)

      enddo

  999 END

**********************************************************************
*     fine Main ed inizio Subroutines
**********************************************************************

      FUNCTION RAD(IFORM,THETA,PH,STRIK,SLIP,DIP)

C------------------------------------------------------------------------
C     THIS IS A SUBPROGRAM TO CALCULATE THE
C     RADIATION PATTERN OF P, SH, AND SV WAVES. FURTHER
C     IT CALCULATES THE POLARIZATION ANGLE OF S WAVES.  THIS DOES NOT TAKE
C     INTO ACCOUNT THE EFFECT OF RUPTURE PROPAGATION AND ITS VELOCITY.
C     REF. : BEN-MENAHEM, BSSA, VOL.55, 1965 AND HERRMANN, ERN,1978.
C
C     PARAMETERS
C
C     IFORM = A PARAMETER TO INDICATE P, SV, OR SH RAD. P. CALCULATION,
C             IF = 1 : P, IF = 2 : SV, IF = 3 : SH,
C             IF = 4 : S WAVE ROLARIZATION ANGLE (NOT IMPLEMENTED YET).
C     THETA = TAKE OFF ANGLE OF RAY LEAVING THE SOURCE, MEASURED FROM
C             POSITIVE Z AXIS (DOWNWARD).
C     PH    = AZIMUTH OF ANY RAY LEAVING THE FOCAL SPHERE, MEASURED
C             CLOCKWISE FROM THE NORTH.
C     STRIK = STRIKE ANGLE OF THE FAULT MEASURED FROM NORTH.
C     DIP   = DIP ANGLE OF THE FAULT PLANE.
C     SLIP  = SLIP ANGLE OF THE FAULT MOTION, I.E., DIP SLIP FAULT HAS
C             VALUE OF 90. DEGREE AND STRIKE SLIP HAS EITHER 0 OR 180 DEGREE.
C
C     METHOD
C        DEFINE A CARTESIAN COORDINATE SYSTEM (X,Y,Z) AT THE HYPOCENTER
C        AND LET ORIGIN BEING THE EARTHQUAKE FOCUS AND COUPLES ACTING IN
C        THE XY PLANE.
C
C        DEFINE SECOND CART. COORD. SYSTEM WITH SAME ORIGIN, BUT KNOWN
C        GEOGRAPHIC DIRECTIONS, SUCH AS
C           XB : DIRECTED TO NORTH, 0 N
C           YB :DIRECTED TO EAST, 90 E
C           ZB : DIRECTED TO DOWNWARD
C
C        THE (XB,YB,ZB) COORS. OF THE INTERSECTION OF THE RAY LEAVING THE
C        FOCUS AND THE FOCAL SPHERE ARE,
C           XB = SIN(THETA)COS(PH)
C           YB = SIN(THETA)SIN(PH)
C           ZB = COS(THETA)
C
C        THEN,THE TRANSFORMATION OF (XB,YB,ZB) COORDINATES INTO A (X,Y,Z)
C        COORD. ARE GIVEN BY,
C           X = A11*XB+A12*YB+A13*ZB
C           Y = A21*XB+A22*YB+A23*ZB
C           Z = A31*XB+A32*YB+A33*ZB
C---------------------------------------------------------------------

      A11=COS(SLIP)*COS(STRIK)+SIN(SLIP)*COS(DIP)*SIN(STRIK)
      A12=COS(SLIP)*SIN(STRIK)-SIN(SLIP)*COS(DIP)*COS(STRIK)
      A13=-SIN(SLIP)*SIN(DIP)
      A21=-SIN(STRIK)*SIN(DIP)
      A22=COS(STRIK)*SIN(DIP)
      A23=-COS(DIP)
      A31=COS(STRIK)*SIN(SLIP)-COS(DIP)*COS(SLIP)*SIN(STRIK)
      A32=COS(DIP)*COS(STRIK)*COS(SLIP)+SIN(STRIK)*SIN(SLIP)
      A33=COS(SLIP)*SIN(DIP)
      XB=SIN(THETA)*COS(PH)
      YB=SIN(THETA)*SIN(PH)
      ZB=COS(THETA)
      XC=A11*XB+A12*YB+A13*ZB
      YC=A21*XB+A22*YB+A23*ZB
      ZC=A31*XB+A32*YB+A33*ZB
      IF (IFORM.NE.1) GO TO 2
      RAD=2.*XC*YC
2     IF (IFORM.NE.2) GO TO 7
      ANG=SIN(THETA)
      IF (ANG.NE.0.)
     .  RAD=(2.*XC*YC*COS(THETA)-A13*YC-A23*XC)/SIN(THETA)
      IF (ANG.EQ.0.)
     2  RAD=(A23*A11+A21*A13)*COS(PH)+(A12*A23+A13*A22)*SIN(PH)
7     IF (IFORM.NE.3) GO TO 8
      RAD=(A12*YC+A22*XC)*COS(PH)-(A11*YC+A21*XC)*SIN(PH)
8     IF (IFORM.NE.4) GO TO 9
      ANG=SIN(THETA)
      IF (ANG.NE.0.)
     .  RADSV= (2.*XC*YC*COS(THETA)-A13*YC-A23*XC)/SIN(THETA)
      IF (ANG.EQ.0.)
     .  RADSV= (A23*A11+A21*A13)*COS(PH)+(A12*A23+A13*A22)*SIN(PH)
      RADSH= (A12*YC+A22*XC)*COS(PH)-(A11*YC+A21*XC)*SIN(PH)
      POLA=ATAN(RADSH/RADSV)

 9    END

*-----------------------------------------------------------------------
*     fine Function RAD
*-----------------------------------------------------------------------

      subroutine font(iopg,ls1,ns,alat,alon,deg,fl,phi,
     .pig,re0v,the0v,vkat,vkon,vlat,vlon,jna)
     
      INTEGER lenc,ls1,ns
      DIMENSION vkat(ns), vkon(ns), vlat(ns), vlon(ns)
      real re0v(ns,2),the0v(ns),jna(50)

      iopf = 2
      lenc=12

      call staz(ls1,ns,alat,alon,deg,fl,phi,pig,
     .re0v,the0v,vkat,vkon,vlat,vlon)

      return

      end

C-----------------------------------------------------------------------
C     fine Subroutine font
C-----------------------------------------------------------------------

      subroutine staz(ls1,ns,alat,alon,deg,fl,phi,pig,
     .re0v,the0v,vkat,vkon,vlat,vlon)

C     if we have fixed observation points

      real re0v(ns,2), the0v(ns), vkat(ns), vkon(ns), vlat(ns), vlon(ns)

c     circonferenza km sottesa da 1 grado con raggio terrestre in azim

      circonf=111.31946

c     psi angolo in radianti (azimuth faglia)

      psi=(phi/deg)*pig

c     conversione in radianti delle coordinate epicentro
      aalat=(alat/deg)*pig
      aalon=(alon/deg)*pig

      aatlon = 0.

      do 1 i=1,ns
c       conversione in radianti della stazione

        slat = vlat(i)
        slon = vlon(i)
        sslat=(slat/deg)*pig
        sslon=(slon/deg)*pig

c       calcolo dell'azimuth rispetto al nord

        call azim(pig,aalat,aalon,sslat,sslon,az)

c       condizione controllo azimuth punto rispetto alla faglia
        if(az .lt. psi) then
          THE0= 2.*pig - psi + az
        else
          THE0= az - psi
        endif

        THE0=(THE0*deg)/pig
        the0v(i) = THE0

c trasformazione in coordinate kilometriche secondo la rappresentazione
c UTM, con Ellissoide Internazionale, 1924 e relativo calcolo distanze 
c in km tra epicentro e punti.

c transformation absolute coordinates in relative coordinates.
c Routine GIPI wants a referiment point epicenter with longitude
c equal to zero.
        sslon = sslon - aalon

c transformation from geographyc coord. to meters.
        call gipi( sslat, sslon, sklat, sklon )
        call gipi( aalat, aatlon, aklat, aklon )

c transformation from meters to Kilometers.
        sklat=sklat/1000.
        sklon=sklon/1000.
        aklat=aklat/1000.
        aklon=aklon/1000.

c computation of distance in Km.
        RE0 = sqrt((aklat-sklat)**2+(aklon-sklon)**2)
        re0v(i,ls1) = RE0
        RE0=RE0/fl

        vkat(i) = sklat
        vkon(i) = sklon

    1 continue

      return
      end

C-----------------------------------------------------------------------
C     fine Subroutine staz
C-----------------------------------------------------------------------

      SUBROUTINE AZIM(PIG,PHI1,ALMD1,PHI2,ALMD2,AZRAD)
      
c     subroutine di calcolo azimuth riferito al nord (data da zanolla)

      AJ=1.0067395
      ESQRD=0.006694318
      A=6378135.

      PSDC1=SIN(PHI1)/COS(PHI1)
      PSDC2=SIN(PHI2)/COS(PHI2)
      DIFA=ALMD2-ALMD1
      IF(DIFA.EQ.0.0) DIFA=0.0000001
      COTAZ=SIN(PHI1)*((1.0/(AJ*PSDC1))*PSDC2+(ESQRD/SQRT(AJ+PSDC1*PSDC1
     .))*SQRT(AJ+PSDC2*PSDC2)-COS(DIFA))/SIN(DIFA)
      SINAZ=1.0/SQRT(1.0+COTAZ*COTAZ)
      IF(DIFA) 1,10,2
    1  SINAZ=-SINAZ
    2  COSAZ=COTAZ*SINAZ
       AZRAD=ATAN(SINAZ/COSAZ)
      IF(COSAZ) 3,4,4
    3 AZRAD=AZRAD+PIG
    4 IF(AZRAD) 5,6,6
    5 AZRAD=PIG*2.+AZRAD
      GOTO 6
   10 IF(PHI1-PHI2) 11,11,12
   11 AZRAD=0.0
      GOTO 6
  12  AZRAD=PIG
   6  CONTINUE

      RETURN
      END

************************************************************************

      SUBROUTINE GIPI(RLAT,DLON,X,Y1)
      INTEGER N
      REAL ALFA(6),RLAT,DLON,X,Y1,SIN1,COS1,COS2,COS4,COS6,
     . EN,RHO,CHI,X1

C     CONVERTE DA GEOGRAFICHE A PIANE

      DO N = 1, 6
        ALFA(N)=DLON**N/FLOAT(N)
      ENDDO
      SIN1=SIN(RLAT)
      COS1=COS(RLAT)
      CALL NRHO (RLAT,EN,RHO)
      CHI=.9996*COS1*EN
      CALL ARCMER(1,X1,RLAT)
      COS2=COS1*COS1
      COS4=COS2*COS2
      COS6=COS4*COS4
      X=.9996*X1+CHI*SIN1*(ALFA(2)-(1./6.-COS2-COS4/99.)*ALFA(4)+(1./120
     &.-COS2/2.+COS4)*ALFA(6))
      Y1=CHI*(ALFA(1)-(.5-COS2-COS4/296.)*ALFA(3)+
     &(1./24.-COS2/1.2+COS4/1.017+COS6/50.)*ALFA(5))

      RETURN
      END

************************************************************************

      SUBROUTINE PIGI(X,Y1,RLAT,DLON)
      INTEGER N
      REAL BETA(7),RLAT,DLON,X,X1,Y1,COS1,COS2,COS4,
     .EN,RHO,RLAT1,YY

C     CONVERTE DA PIANE A GEOGRAFICHE

      DO N = 1, 7
        BETA(N)=YY**N/FLOAT(N)
      ENDDO
      X1=X/.9996
      CALL ARCMER(2,X1,RLAT1)
      COS1=COS(RLAT1)
      COS2=COS1*COS1
      COS4=COS2*COS2
      CALL NRHO(RLAT1,EN,RHO)
      YY=Y1/EN/COS1/.9996
      RLAT=RLAT1-SIN(RLAT1)*COS1*((1.+COS2/147.75)*BETA(2)-(1./2.+COS2/3
     &.062+COS4/74.3)*BETA(4)+(3./8.+COS4/8.)*BETA(6))
      DLON=BETA(1)-(1.-COS2/2.+COS4/295.5)*BETA(3)+(1.-COS2/1.2+COS4/22.
     &8)*BETA(5)-(1.-COS2/.86+COS4/3.9)*BETA(7)

      RETURN
      END

************************************************************************

      SUBROUTINE NRHO(RLAT,EN,RHO)
      REAL RLAT,EN,RHO,AA,E2,DD

C     Dati Ellissoide Internazionale 1924
C     AA=raggio equatoriale, E2=schiacciamento*2 (E=1/297.5 circa)

      DATA AA/6378388./,E2/0.0067226700223/

      DD=1.-E2*SIN(RLAT)**2
      EN=AA/SQRT(DD)
      RHO=EN*(1.-E2)/DD
      RETURN
      END

************************************************************************

      SUBROUTINE ARCMER(N,X,RLAT)
      INTEGER N,NR
      REAL X,RLAT,A1,A2,A3,A4,DX,SRX

C     SE N=1  EFFETTUA LA CONVERSIONE DIRETTA
C     SE N=2  EFFETTUA LA CONVERSIONE INVERSA

      NR=0
      A1=6367654.5001
      A2=16107.0347
      A3=16.9762
      A4=0.0223

      IF (N.EQ.1) THEN

      X=A1*RLAT-A2*SIN(2*RLAT)+A3*SIN(4*RLAT)-A4*SIN(6*RLAT)

      ELSE

      RLAT=X/A1
   10 SRX=A1*RLAT-A2*SIN(2*RLAT)+A3*SIN(4*RLAT)-A4*SIN(6*RLAT)
      DX=X-SRX
      RLAT=RLAT+DX/A1
      IF ((X-SRX).LE.0.0005) RETURN
      NR=NR+1
      IF (NR.NE.50) GO TO 10
      WRITE(6,*)'TROPPE ITERAZIONI IN ARCMER'

      ENDIF

      RETURN

      END

c***********************************************************************
      subroutine sumft( itpm, lpar, ns, nsp, eps, vlat, vlon,
     . vpar, re0v, the0v, tv, yv, vds, vkf )
*-----------------------------------------------------------------------
*     FINDS THE MAXIMUM OF THE FINITENESS FUNCTION FOR BILATERAL RUPTURE
*     THE TOTAL SH- AND SV-WAVES HORIZONTAL MOTION IS COMPUTED, AND THE
*     VECTOR MAXIMUM IS OUTPUT.
*     THE FINITENESS F. FOR TWO UNILATERAL RUPTURES, AS COMPUTED BY
*     PROGRAM FINSO, IS USED AS INPUT.
*
*     INPUT: - TERMINAL QUERIES
*            - TWO OUTPUT FILES OF PROGRAM FINSO
*
*     OUTPUT: - DISPLAY RESULTS AT TERMINAL
*             - WRITE RESULT TO OUTPUT FILE
*
*     LIBRARIES: SUBROUTINE READ OF PROGRAM FINSO IS USED TO READ
*     HEADERS OF FINITENESS FUNCTIONS.
*
*     CDC/NOS VERSION 15.07.87
*     REVISED VERSION OF 29/07/93 Giuliana Rossi
*-----------------------------------------------------------------------
c     Sorgente proveniente da VM370, modificato da M. Bobbio per HP-RISK
c     nel giugno '94, secondo i dati della seguente SCRIPT originale:
c
c     FILEDEF 21 DISK STRIK45P   OUT     A (LRECL 138
c     FILEDEF 22 DISK STRIK45N   OUT     A (LRECL 138
c     FILEDEF 11 DISK STRIK45U   UMPDATA A
c
c-----------------------------------------------------------------------
*     MODIFIED 09/09/96 Giuliana Rossi and Franco Pettenati
*     prepared output for uniras plotting
c
c-----------------------------------------------------------------------
C     modified january 97 Muzio Bobbio and Franco Pettenati
C     new reading from FINSO modified by new accurate calculation
C     of epicentral distances
c
c-----------------------------------------------------------------------

      INTEGER CDIM, itpm, its, lpar, ls12
      INTEGER ns, nsp
      PARAMETER (CDIM=10)

      REAL eps, M1, vds(ns), vpar(lpar), vkf(ns)
      real vlat(ns), vlon(ns)
      real re0v(ns,2), tv(nsp,ns,2), the0v(ns), yv(4,nsp,ns,2)

      DIMENSION XONE(CDIM)
      EQUIVALENCE (XONE,RE01)

      REAL M2

      DIMENSION XTWO(CDIM)
      EQUIVALENCE (XTWO,RE02)

*     local variables

* *** INITIALIZATION BLOCK *********************************************

      its = 1
      job = 0
      IRISP=itpm

      ikod=0

      ls12 = 1
      call reads( ls12, its, lpar, nps, ns,  re0v, the0v,
     . vlat, vlon, vpar, iopg, N1, ALAT, ALON, DT1, PHI1,
     . RAKE1, DIP1, XL1, depth, M1, RE01, THE01, slat1, slon1 )
      depth1 = depth
      slat2=slat1
      slon2=slon1

      phi2=phi1
      dip2=dip1
      rake2=rake1
      depth2=depth1
      m2=m1
      n2=n1
      dt2=dt1
      xl2=xl1

      IF (IRISP.EQ.2) THEN

*       RESET INIT FOR SECOND FILE
        ls12 = 2
        call reads( ls12, its, lpar, nps, ns, re0v, the0v,
     .  vlat, vlon, vpar, iopg, N2, ALAT, ALON, DT2, PHI2,
     .  RAKE2, DIP2, XL2, depth, M2, RE02, THE02, slat2, slon2 )
        depth2 = depth

      ENDIF

      C = vpar(10)

* *** Ather Informations ***

      jtr = 0

*     SET TIME UNITS

      UT1=XL1/C
      UT2=XL2/C

*     INTRODUCE DIMENSIONS

      RE01=RE01*XL1
      RE02=RE02*XL2
      depth1=depth1*XL1
      depth2=depth2*XL2
      DT1=DT1*UT1
      DT2=DT2*UT2

      IF(ABS(RE01-RE02).GT.0.05.OR.THE01.NE.THE02) THEN
        GO TO 985
      ENDIF

C *** LOOP OVER STATIONS ***********************************************

    6 CONTINUE
      k1 = 0
      k2 = 1
      RE01 = re0v(its,1)
      THE01 = the0v(its)
      RE02 = re0v(its,2)
      THE02 = the0v(its)

      slat1=vlat(its)
      slon1=vlon(its)
      slat2=vlat(its)
      slon2=vlon(its)
   
      FFMAX=0.
      ffshe2=0.
      ffshn2=0.
      ffsve2=0.
      ffsvn2=0.

      IF(IRISP.EQ.2) THEN
        T2 = tv(k2,its,2)
        IF(T2.eq.9999.) then
          go to 82
        ENDIF
        FFSHE2 = yv(1,k2,its,2)
        FFSHN2 = yv(2,k2,its,2)
        FFSVE2 = yv(3,k2,its,2)
        FFSVN2 = yv(4,k2,its,2)
        T2=T2*UT2
      ENDIF

C *** LOOP OVER TIME (DRIVEN BY T1) ************************************

    7 CONTINUE

      k1 = k1 + 1
      T1 = tv(k1,its,1)

      IF(T1.eq.9999.) THEN
        go to 82
      ENDIF
      FFSHE1 = yv(1,k1,its,1)
      FFSHN1 = yv(2,k1,its,1)
      FFSVE1 = yv(3,k1,its,1)
      FFSVN1 = yv(4,k1,its,1)
      IF(T1.eq.0.) THEN
         go to 82
      ENDIF

      T1=T1*UT1
      IF(IRISP.NE.2) t2=t1

  72  CONTINUE

      IF(T2-T1.LT.-DT2/2..and.abs(T2-T1).ge.eps) THEN

        IF( IRISP.eq.2 ) THEN
          k2 = k2 + 1
          T2 = tv(k2,its,2)
          FFSHE2 = yv(1,k2,its,2)
          FFSHN2 = yv(2,k2,its,2)
          FFSVE2 = yv(3,k2,its,2)
          FFSVN2 = yv(4,k2,its,2)
        ENDIF
        IF(T2.EQ.0) then
          GO TO 81
        ENDIF

        T2=T2*UT2

      ELSE
        GO TO 73
      ENDIF

      GO TO 72

*     DIMENSION OF AMPLITUDE IS TIME**(-1)

   73 FFE=(FFSHE1+FFSVE1)/UT1+(FFSHE2+FFSVE2)/UT2
      FFN=(FFSHN1+FFSVN1)/UT1+(FFSHN2+FFSVN2)/UT2
      FFTOT=SQRT(FFE**2+FFN**2)
      IF(FFMAX.LT.FFTOT) THEN
        FFMAX=FFTOT
        TMAX=T1
      ENDIF

      GO TO 7

C *** CLOSE LOOP OVER TIME *********************************************

*     SKIP REST OF TIME SERIES

   81 CONTINUE

      k1 = k1 + 1
      T1 = tv(k1,its,1)
      IF(T1.EQ.0..OR.T1.EQ.9999) then
        GO TO 83
      ENDIF

      GO TO 81

*     SKIP REST OF TIME SERIES

   82 CONTINUE

      k2 = k2 + 1
      IF(IRISP.EQ.2) then
        T2 = tv(k2,its,2)
      ENDIF
      IF(T2.EQ.0..OR.T2.EQ.9999) then
        GO TO 83
      ENDIF

      IF(IRISP.NE.2) THEN
        go to 83
      ENDIF
      GO TO 82

   83 CONTINUE

c     uscita per mappare

      job=job+1

      vds(its) = re01
      vkf(its) = ffmax

*     SKIP SPECTRA IF NEEDED
      its = its + 1

*     PREPARE FILES FOR NEXT RUN
      ls12 = 1
      call reads( ls12, its, lpar, nps, ns,  re0v, the0v,
     . vlat, vlon, vpar, iopg, N1, ALAT, ALON, DT1, PHI1,
     . RAKE1, DIP1, XL1, depth, M1, RE01, THE01, slat1, slon1 )
      depth1 = depth

      if(its.eq.(ns+1)) go to 99

 86   continue

      RE02=RE01
      THE02=THE01

      IF(IRISP.EQ.2) THEN
      ls12 = 2
      call reads( ls12, its, lpar, nps, ns,  re0v, the0v,
     . vlat, vlon, vpar, iopg, N1, ALAT, ALON, DT2, PHI2,
     . RAKE2, DIP2, XL2, depth, M2, RE02, THE02,  slat2, slon2 )
      depth2 = depth

   88   continue

*       INTRODUCE DIMENSIONS

      ENDIF

      re01=re01*xl1
      depth1=depht1*xl1
      dt1=dt1*ut1

      IF(IRISP.EQ.2) THEN
        re02=re02*xl2
        depth2=depht2*xl2
        dt2=dt2*ut2
      ENDIF

      IF(IRISP.EQ.2) THEN
        IF(ABS(RE01-RE02).GT.0.05.OR.THE01.NE.THE02) GO TO 985
      ENDIF
      GO TO 6

C *** CLOSE LOOP OVER STATION ******************************************

c 985  WRITE(*, 32)
c  32  FORMAT(5X,'**** ERROR: INCONSISTENT LOCATIONS')
985   continue

 99   CONTINUE

      END

C*********************************************************************
      subroutine reads( ls12, its, lpar, nps, ns, re0v, the0v,
     . vlat, vlon,  vpar, iopg,  N, ALAT, ALON, DT, PHI, RAKE,
     . DIP, XL, depth, M, RE0, THE0, slat, slon )
C*********************************************************************

      integer lpar, ls12, nps, ns

      real M, vpar(lpar), vkf(ns)
      real vlat(ns), vlon(ns)
      real re0v(ns,2), the0v(ns)

      ALAT = vpar(1)
      ALON = vpar(2)
      PHI = vpar(3)
      RAKE = vpar(4)
      DIP = vpar(5)
      XL = vpar(7*ls12)
      depth = vpar(6) / XL
      M = vpar(8*ls12)
      an = vpar(9)
      N=int(an)
      DT = vpar(11)
      iopg = vpar(12)
      RE0 = re0v(its,ls12) / XL
      THE0 = the0v(its)
      slat=vlat(its)
      slon=vlon(its)

      return
      end

c***********************************************************************
      subroutine kf2int( imax, legge, lpar, nround, ns, deg, pig, smo,
     . vds, vkf, vint, vlat, vlon, vpar, mpq )
c***********************************************************************
c                                                                      *
c   Progamma per la trasformazione di valori di uscita dai programmi   *
c finso e sumfs in valori di intensita', in formato programmi IDL.     *
c                                                                      *
c   Programma scritto in FORTRAN 77 strutturato, contiene alcune       *
c estensioni in FORTRAN90.                                             *
c                                                                      *
c***********************************************************************
      implicit none

      integer i0, legge, imax, lpar, n, nround, ns
      integer iround
      integer vint(ns), mpq(2,ns)
      
      real a, dcm, dcp, deg, rint, pig, plm, plp, smo,
     . v0, vlkf, vlsmo, xr, xt, yr, yt
      real vds(ns), vkf(ns), vlat(ns), vlon(ns),  vpar(lpar)

c-----------------------------------------------------------------------
c CALCOLO.

c trasformazione angolo strike in radianti.
      a = vpar(3)*(pig/deg)

c logaritmo del momento.
      vlsmo=log10(smo)

c----------------------------------------
c definizione lati box dentro la quale eliminare i calcoli di fit,
c perche` compresi nel near field.

c dc* = distanze cautelative dalla faglia.
      dcp   =  5.
      dcm   = -5.

      plp   =  vpar(7)  + dcp
      plm   = -vpar(14) + dcm

c ricerca valore kf massimo, per distanze > 5 km.
      call rkfmin( ns, dcp, vds, vkf,  v0 )

c calcolo intensita` massima.
      call cmpint( legge, smo, v0, vlsmo,  rint )
      i0 = iround( nround, rint )
      if( i0.gt.imax ) i0 = imax

c----------------------------------------

      do n = 1, ns

c trasformazione coordinate siti con riferimento all'epicentro e in km.
        xt = (vlon(n) - vpar(2)) * (111.117*cos((vpar(1)*(pig/deg))))
        yt = (vlat(n) - vpar(1)) * 111.117
c rotazione coordinate siti di un angolo = azimuth.
        xr =  xt*cos(a) - yt*sin(a)
        yr =  xt*sin(a) + yt*cos(a)
        if( yr.ge.plm.and.yr.le.plp.and.xr.ge.dcm.and.xr.le.dcp ) then
c per valori di kf di distanza minore =  a 5 km dalla linea della
c sorgente, si assegna il massimo valore calcolato per la sintesi.
          vint(n) = i0

        else
c calcolo su valori di kf di distanza maggiore di 5 km.
          vlkf=log10(vkf(n))
          call cmpint( legge, smo, vlkf, vlsmo,  rint )
c correzione per limite massima scala intensita`.
          if( rint.gt.imax ) rint = imax

c arrotondamenti.
          vint(n) = iround( nround, rint )

  	endif

      enddo

      return 
      end

c***********************************************************************
      subroutine rkfmin( ns, dcp, vds, vkf,  v0 )
c***********************************************************************
c                                                                      *
c   Ricerca valore kf massimo, per distanze > 5 km.                    *
c                                                                      *
c***********************************************************************
      implicit none

      integer n, ns
      
      real dcp, dmin, v0
      real vds(ns), vkf(ns)

      dmin = -1.e+06
      do n = 1, ns
        if( vds(n).gt.dcp.and.vkf(n).ge.dmin ) then
          dmin = vkf(n)

        endif

      enddo

      v0 = log10(dmin)

      return 
      end

c***********************************************************************
      integer function iround( nrnd, rint )
c***********************************************************************
c                                                                      *
c   Routine per l'arrotondamento del valore di intensita`.             *
c                                                                      *
c***********************************************************************
      implicit none
      
      integer nrnd
      real rint

      if( nrnd.eq.1 ) then
        iround = nint(rint)

      elseif( nrnd.eq.2 ) then
        iround = rint

      endif
      
      return
      end

c***********************************************************************
      subroutine cmpint( legge, smo, vlkf, vlsmo,  rint )
c***********************************************************************
c                                                                      *
c   Routine per il calcolo della intensita`, mediante relazione        *
c di conversione, da valori di KF.                                     *
c                                                                      *
c***********************************************************************
      implicit none

      integer legge

      real derin, rint, smo, v, vlkf, vlsmo

      if( legge.eq.1 ) then
c legge lineare.
        rint=9.241+vlkf*3.358+8.04e-27*smo

      elseif( legge.eq.2 ) then
c legge quadratica.
        rint = 118.488-vlkf*0.9456+(vlkf**2)*0.8101-
     .  vlsmo*9.686+0.2575*vlkf*vlsmo+0.2152*(vlsmo**2)

        derin = -0.9456+0.2575*vlsmo+vlkf*1.62
        if( derin.lt.0 ) then
c          write(6,*) 'INTENSITY RELATION BELOW LIMIT!!!'
          v=(0.9456-(0.2575*vlsmo))/1.62
          rint= 118.488-v*0.9456+(v**2)*0.8101-
     .    vlsmo*9.686+0.2575*v*vlsmo+0.2152*(vlsmo**2)
        endif

      endif

      if( vlkf.le.-3.26.and.rint.lt.1. ) rint = 1.

      return
      end

c***********************************************************************
      subroutine cmpres( iw, ns, vint, mpq,  res )
c***********************************************************************
c                                                                      *
c   Routine to compute point residuals.                                *
c                                                                      *
c***********************************************************************
      implicit none

      integer i, iw, ns
      integer vint(ns), mpq(2,ns)

      real r, r2, res

      r2 = 0
      do 1 i = 1, ns
        r = (vint(i) - mpq(1,i))
        r2 = r2 + (r*r) / mpq(2,i)

   1  continue

      res = r2

      return
      end
c

c::::::::::::::::::::::::ROUTINES MIE >>>>

      subroutine duplicate (ctx,PPOP,ind1,ind2)
c.....controlla che non ci siano stringhe uguali

      include 'pgapackf.h'
      integer ctx,PPOP 
      integer stringlen,ia,k,count
      integer popsize,numreplace

      integer lower(11),upper(11)
      common/limit/lower,upper

      integer iran
     
      stringlen  = PGAGetStringLength(ctx)
      popsize    = PGAGetPopSize(ctx)

      do ip1=ind1,ind2-1

100     do ip2=ip1+1,ind2   
           
          iu = 1

          do ia=1,stringlen
            
            if(PGAGetIntegerAllele(ctx,ip1,PPOP,ia).ne.
     &         PGAGetIntegerAllele(ctx,ip2,PPOP,ia)) iu=0

          enddo

          if(iu.eq.1) then

           ia=PGARandomInterval(ctx,1,stringlen)
           iran = PGARandomInterval(ctx,lower(ia),upper(ia))
           call PGASetIntegerAllele(ctx,ip2,PPOP,ia,iran)
      call PGASetEvaluationUpToDateFlag(ctx,ip2,PPOP,PGA_FALSE)

           goto 100

          endif

        enddo
      
      enddo

      return
      end

      subroutine distance (ctx,PPOP,idem,rdistdeme)
c.....controlla che in un deme non ci siano stringhe di distanza
c.....minore di rdistdeme rispetto ai demi precedenti

      include 'pgapackf.h'
      integer ctx,PPOP 
      integer stringlen,ia,k,count
      integer popsize,numreplace

      integer lower(11),upper(11)
      common/limit/lower,upper

      integer iran
     

      integer deme,ndemes,id
      common/demes/deme(50,11,5000),ndemes,id

      stringlen  = PGAGetStringLength(ctx)
      popsize    = PGAGetPopSize(ctx)

100   do id=1,idem-1

      do ip1=1,popsize

        do ip2=1,popsize

          distd=0.0
          do ia=1,stringlen
c
              distd=distd+abs(float(
     &        PGAGetIntegerAllele(ctx,ip1,PPOP,ia)-
     &        deme(id,ia,ip2)))/
     &        float(upper(ia)-lower(ia))
c
          enddo      
c             
          distd=distd/stringlen
          if(distd.lt.rdistdeme) then    
           ia=PGARandomInterval(ctx,1,stringlen)
           iran = PGARandomInterval(ctx,lower(ia),upper(ia))
           call PGASetIntegerAllele(ctx,ip1,PPOP,ia,iran)
      call PGASetEvaluationUpToDateFlag(ctx,ip1,PPOP,PGA_FALSE)
           call duplicate (ctx,PPOP,1,popsize)
	   goto 100
	   endif
c                

        enddo
      
      enddo
      enddo
      return
      end
