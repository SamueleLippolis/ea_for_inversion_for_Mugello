      program pqu7
c***********************************************************************
c                                                                      *
c     Nuova versione di programma che implementa una versione          *
c     ottimizzata della funzione KF, trasformata in una subroutine     *
c     kfkern, da inserire in un metodo di inversione.                  *
c     La subroutine contiene a sua volta i vecchi programmi finso e    *
c     sumfs, trasformati a loro volta in subroutine, oltre tre altre   *
c     subroutine per la trasformazione dei dati KF in intensità        *
c     macrosismica e la funzione obiettivo.                            *
c                                                                      *
c***********************************************************************
c                                                                      *
c   Autore         : Franco Pettenati                                  *
c                                                                      *
c   data ultima rev: 18.07.2026                                        *
c                                                                      *
c   versione       : 1.1                                               *
c                                                                      *
c***********************************************************************
c                                                                      *
c     arg    = character nome file setup di input.                     *
c     filein = character nome file dati.                               *
c     fileou = character nome file output.                             *
c     lun1   = integer unità file arg.                                 *
c     lun2   = integer unità file filein.                              *
c     lun3   = integer unità file fileou.                              *
c     i, k   = integer indici loop.                                    *
c     i3s    = integer soglia fitness sotto la quale stampare risultat *
c     iter   = integer numero di intereazioni.                         *
c     itpm   = integer tipo di rottura: 1 = rottura unilaterale        *
c              [tenere fisso su 2]      2 = rottura bilaterale.        *
c     legge  = integer relazione trasformazione valori KF in intensità:*
c              1 = lineare; legge 2 = quadratica.                      *
c     lpar   = integer dimensione vettore vpar (parametri input).      *
c     narg   = integer numero caratteri file arg.                      *
c     nrnd   = tipo arrotondamento intensità che è un numero intero:   *
c              nrnd 1 = intero più vicino; nrnd 2 = trocamento.        *
c     nsample= integer massima dimensione vettori accessori subroutine *
c              finsor e sumfir.                                        *
c     ns     = integer dimensione effettiva vettori dati.              *
c     nsp    = integer numero campioni serie temporali.                *
c     nsite  = integer massima dimensione vettori dati.                *
c     d2r    = real parametro conversione da deg a radianti.           *
c     deg    = real pigreco in degree (180).                           *
c     eps    = real precisione macchina.                               *
c     feps   = real funzione calcolo precisione macchina.              *
c     pig    = real pigreco in radianti.                               *
c                                                                      *
c     mdp    = integer vettore dati macrosismici osservati.            *
c              (macroseismic data point).                              *
c     vint   = integer vettore dati macrosismici calcolati.            *
c     vivt   = integer vettore accessorio subroutine finsor e sumfir.  *
c                                                                      *
c     array_x= real vettore generazione numeri random per parametri    *
c              input, per inversione Montecarlo.)                      *
c     re0v   = real matrice accessorio distanze epicentro - siti       *
c              per ogni segmento faglia.                               *
c     slat   = real vettore latitudini stazioni in radianti.           *
c     slon   = real vettore longitudini stazioni in radianti.          *
c     the0v  = real matrice accessorio azimut epicentro - siti         *
c              per ogni segmento faglia.                               *
c     tv     = real matrice accessorio tempi su ogni campione serie    *
c              temporale.                                              *
c     vlat   = real vettore input latitudini stazioni in degree.       *
c     vlon   = real vettore input longitudini stazioni in degree.      *
c     vpar   = real vettore parametri input.                           *
c     vparl  = real vettore parametro input inferiore.                 *
c     vparm  = real vettore parametro input superiore.                 *
c     vds    = real vettore distanze epicentro siti dati in km.        *
c     vkf    = real vettore dati kf adimensionali.                     *
c     vkat   = real vettore accessorio sub. sumfir per trasformazione  *
c              latitudini siti.                                        *
c     vkon   = real vettore accessorio sub. sumfir per trasformazione  *
c              longitudini siti.                                       *
c     yv     = real matrice accessorio dati radiazione onde S.         *
c                                                                      *
c     PARAMETRI:                                                       *
c     vpar(1) = latitudine epicentrale.                                *
c     vpar(2) = longitudine epicentrale.                               *
c     vpar(3) = strike (direzione faglia).                             *
c     vpar(4) = rake (vettore slip faglia).                            *
c     vpar(5) = dip (angolo immersione faglia).                        *
c     vpar(6) = depth (profondità).                                    *
c     vpar(7) = lunghezza faglia segmento +                            *
c     vpar(14) = lunghezza faglia segmento -                           *
c     vpar(8) = mach number segmento +                                 *
c     vpar(16) = mach number segmento -                                *
c     vpar(9) = numero campioni segmento faglia.                       *
c     vpar(10) = velocità onde S.                                      *
c     vpar(8) = mach number segmento +                                 *
c     vpar(11) = intervallo campionamento segmento faglia.             *
c     vpar(12) = momento sismico.                                      *
c     vpar(13) = non utilizzato.                                       *
c     vpar(15) = non utilizzato.                                       *
c                                                                      *
c***********************************************************************
      implicit none

      character*72 arg*9, filein, fileou
      integer lun1, lun2, lun3, lpar, i, itpm, k, legge, narg
      integer i3s, iter, it0, n0, nrnd, n, ns, nsp, nsample, nsite
      parameter(lpar=16, nsample=512, nsite=1000)
      integer mdp(nsite), vint(nsite), vivt(nsite)
      real d2r, deg, eps, feps, pig
      parameter(deg=180.)
      real array_x(12)
      real slat(nsite), slon(nsite), vlat(nsite), vlon(nsite),
     . vpar(lpar), vparl(lpar), vparm(lpar)
      real vds(nsite), vkf(nsite), vkat(nsite), vkon(nsite)
      real re0v(nsite,2), the0v(nsite,2), tv(nsample,nsite,2),
     . yv(4,nsample,nsite,2)

      data lun1, lun2, lun3 / 1, 2, 3 /

c inizializazione parametri.
c***********************************************************************
c pig = pi greco; d2r = da deg a radianti.
      pig = acos(-1.)
      d2r = pig/deg
      eps = 1.
c***********************************************************************
c itpm: 1 = rottura unilaterale (meglio non usare); 2 = rottura bilat.
      itpm = 2
c legge - relazione trasformazione valori KF in intensità:
c         legge 1 = lineare; legge 2 = quadratica.
      legge = 2
c nrnd - tipo arrotondamento intensità che è un numero intero:
c        nrnd 1 = intero più vicino; nrnd 2 = trocamento.
      nrnd = 1

c-----------------------------------------------------------------------
c INPUT - principal management and open of file.

      narg = iargc()
      if (narg.eq.1) then
        call getarg(1,arg)

      else
        write(6,*) 'need setup file name'
        stop
      endif

c------------------------------------------------------------------------
c calcolo precisione di macchina.
      eps = feps( eps )
      print*, 'precisione di macchina = ', eps
      write(6,*) ' '
c------------------------------------------------------------------------
c apertura file setup.
      open(lun1,file=arg,status='old')

c lettura file supporto con i parametri inversione.
      call reaset(lun1, lpar, vparl, vparm, iter, i3s, filein, fileou,
     . nsp)

c apertura file.
      open(lun2,file=filein,status='old')
      open(lun3,file=fileou,status='unknown')

c lettura dati macrosismici
      call readat(lun2, nsite, mdp, ns, vlat, vlon)
      vpar(9) = nsp
      vpar(11) = vparl(11)
      write(6,*) 'campionatura ', nsp, 'e intervallo campionamento '
     ., vpar(11)

      write(6,'(A)') '--------------------------------------------'


c***********************************************************************
c CALCOLO

c conversione in radianti delle coordinate stazioni.
      do i = 1, ns
        slat(i) = vlat(i)*d2r
        slon(i) = vlon(i)*d2r
      enddo

c-----------------------------------------------------------------------
c kfkern = KERNEL del NUOVO METODO DI INVERSIONE.
c subroutine KF. Composta da:
c - finsor = kernel KF, calcola i valori KF su ogni segmento di faglia.
c - sumfir = somma i massimi valori KF sui due segmenti.
c - kf2int = trasforma i valori KF in intensità macrosismiche.
c - funzioni obiettivo.
c-----------------------------------------------------------------------
      write(lun3,*) ' Lat. N  Lon. E strike rake   dip  depth L+   L-   
     . mach+  mach-  Vs   smo        FITNESS'
      write(6,*) ' Lat. N  Lon. E strike rake   dip  depth L+   L-    ma
     .ch+  mach-  Vs   smo'

      n = 10
      it0 = iter*0.1
      n0 = it0 + 1
      do k = 1, iter
        call random_seed()
        call random_number(array_x)
        array_x = real(nint(array_x * 100.0)) / 100.0
        vpar(1) = vparl(1)+(vparm(1) - vparl(1))*array_x(1)
        vpar(2) = vparl(2)+(vparm(2) - vparl(2))*array_x(2)
        vpar(3) = nint(vparl(3)+(vparm(3) - vparl(3))*array_x(3))
        vpar(4) = nint(vparl(4)+(vparm(4) - vparl(4))*array_x(4))
        vpar(5) = nint(vparl(5)+(vparm(5) - vparl(5))*array_x(5))
        vpar(6) = nint(vparl(6)+(vparm(6) - vparl(6))*array_x(6))
        vpar(7) = nint(vparl(7)+(vparm(7) - vparl(7))*array_x(7))
        vpar(8) = vparl(8)+(vparm(8) - vparl(8))*array_x(8)
        vpar(10) = vparl(10)+(vparm(10) - vparl(10))*array_x(10)
        vpar(14) = nint(vparl(14)+(vparm(14) - vparl(14))*array_x(9))
        vpar(16) = vparl(16)+(vparm(16) - vparl(16))*array_x(11)
        vpar(12) = vparl(12)+(vparm(12) - vparl(12))*array_x(12)

        call kfkern(itpm, iter, i3s, legge, lpar, lun3, mdp, nrnd, ns,
     .  nsp, d2r, deg, eps, pig, slat, slon, vint, vkat, vkon, vkf,
     .  vlat, vlon, vpar, re0v, the0v, tv, vds, vivt, yv)
 
        call pqnumb( it0, k, n0, n )

      enddo
      close(lun1)
      close(lun2)
      close(lun3)

      stop
      end

c***********************************************************************
      real function feps(eps)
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
      subroutine reaset(lun, lpar, vparl, vparm, iter, i3s, filein,
     . fileou, nsp)
c***********************************************************************
c                                                                      *
c   Subroutine per la lettura del file supporto.                       *
c                                                                      *
c***********************************************************************
c                                                                      *
c     filein = character nome file dati.                               *
c     fileou = character nome file output.                             *
c     lun     = unità file setup.                                      *
c     i3s    = integer soglia fitness sotto la quale stampare risultat *
c     iter   = integer numero di intereazioni.                         *
c     lpar   = integer dimensione vettore vpar (parametri input).      *
c     vparl  = real vettore parametro input inferiore.                 *
c     vparm  = real vettore parametro input superiore.                 *
c                                                                      *
c***********************************************************************
      implicit none

      character*72 commento, filein, fileou
      integer iter, i3s, lun, lpar, n, nsp
      real d, deg, vparl(lpar), vparm(lpar)

      read(lun,'(A)') commento
      read(lun,*) iter, i3s
      n = 2
      if(iter.eq.0) call errwar(iter, 1., n)
      read(lun,'(A)') commento
      read(lun,*) vparl(1), vparm(1)
      n = 4
      d = vparm(1) - vparl(1)
      if(d.lt.0) call errwar(0, d, n)
      read(lun,'(A)') commento
      read(lun,*) vparl(2), vparm(2)
      n = 6
      d = vparm(2) - vparl(2)
      if(d.lt.0) call errwar(0, d, n)
      read(lun,'(A)') commento
      read(lun,*) vparl(3), vparm(3)
      n = 8
      d = vparm(3) - vparl(3)
      if(d.lt.0) call errwar(0, d, n)
      read(lun,'(A)') commento
      read(lun,*) vparl(4), vparm(4)
      n = 10
      d = vparm(4) - vparl(4)
      if(d.lt.0) call errwar(0, d, n)
      read(lun,'(A)') commento
      read(lun,*) vparl(5), vparm(5)
      n = 12
      d = vparm(5) - vparl(5)
      if(d.lt.0) call errwar(0, d, n)
      read(lun,'(A)') commento
      read(lun,*) vparl(6), vparm(6)
      n = 14
      d = vparm(6) - vparl(6)
      if(d.lt.0) call errwar(0, d, n)
      read(lun,'(A)') commento
      read(lun,*) vparl(7), vparm(7)
      n = 16
      d = vparm(7) - vparl(7)
      if(d.lt.0) call errwar(0, d, n)
      read(lun,'(A)') commento
      read(lun,*) vparl(14), vparm(14)
      n = 18
      d = vparm(14) - vparl(14)
      if(d.lt.0) call errwar(0, d, n)
      read(lun,'(A)') commento
      read(lun,*) vparl(10), vparm(10)
      n = 20
      d = vparm(10) - vparl(10)
      if(d.lt.0) call errwar(0, d, n)
      read(lun,'(A)') commento
      read(lun,*) vparl(8), vparm(8)
      n = 22
      d = vparm(8) - vparl(8)
      if(d.lt.0) call errwar(0, d, n)
      read(lun,'(A)') commento
      read(lun,*) vparl(16), vparm(16)
      n = 24
      d = vparm(16) - vparl(16)
      if(d.gt.0) call errwar(0, d, n)
      read(lun,'(A)') commento
      read(lun,*) vparl(12), vparm(12)
      n = 26
      d = vparm(12) - vparl(12)
      if(d.lt.0) call errwar(0, d, n)
      read(lun,'(A)') commento
      read(lun,*) vparl(9)
      n = 28
      nsp = int(vparl(9))
      if(iter.eq.0) call errwar(iter, 1., n)
      read(lun,'(A)') commento
      read(lun,*) vparl(11)
      read(lun,'(A)') commento
      read(lun,*) filein
      read(lun,'(A)') commento
      read(lun,*) fileou
      write(6,'(A)') '-------------------------------------------'

  10  Format('(a10,f8.3,a3,f8.3)')

      vparm(9) = 0
      vparm(11) = 0
      vparl(13) = 0
      vparm(13) = 0
      vparl(15) = 0
      vparm(15) = 0

      return
      end

c***********************************************************************
      subroutine errwar(iw,rw,n)
c***********************************************************************
c                                                                      *
c   Subroutine il controllo che i parametri siano nell'ordine giusto.  *
c   Che non ci sia un limite inferiore più grande di quello superiore. *
c                                                                      *
c***********************************************************************
      implicit none

      integer err, iw, n
      real rw

      write(6,*) char(7)
      if(iw.le.0..and.rw.ne.0.) then
        write(6,'(A18,i3)') 'errore alla linea ', n
      elseif(iw.eq.0..and.rw.lt.0.) then
        write(6,'(A18,i3)') 'errore alla linea ', n
      endif
      stop

      return
      end

c**********************************************************************
      subroutine pqnumb( it0, it, n0, n )

      if( it.eq.n0 ) then
        write(6,'(i4.0,A)') n, '%'
        n = n + 10
        n0 = n0 + it0

      endif

      return
      end

c***********************************************************************
      subroutine readat(lun, nsite, mdp, ns, vlat, vlon)
c***********************************************************************
c                                                                      *
c   Subroutine per la lettura dei dati macrosismici.                   *
c   longitudine, latitudine, intensità, eventuale peso.                *
c                                                                      *
c***********************************************************************
c                                                                      *
c     lun    = integer unità file filein.                              *
c     ns     = integer dimensione effettiva vettori dati.              *
c     nsite  = integer massima dimensione vettori dati.                *
c     mdp    = integer vettore dati macrosismici osservati.            *
c              (macroseismic data point).                              *
c     vlat   = real vettore input latitudini stazioni in degree.       *
c     vlon   = real vettore input longitudini stazioni in degree.      *
c                                                                      *
c***********************************************************************
      implicit none

      integer lun, mdp(nsite), ns, nsite
      real vlat(nsite), vlon(nsite)

      do ns = 1, nsite
        read(lun,*,end=1) vlon(ns), vlat(ns), mdp(ns)

      enddo
   1  ns = ns - 1
      write(6,*) 'number of readed data = ', ns

      return
      end

c***********************************************************************
      subroutine kfkern(itpm, iter, i3s, legge, lpar, lun, mdp, nrnd,
     . ns, nsp,  d2r, deg, eps, pig, slat, slon, vint, vkat, vkon, vkf,
     . vlat, vlon, vpar, re0v, the0v, tv, vds, vivt, yv)
c***********************************************************************
c                                                                      *
c   Subroutine per la lettura dei dati macrosismici.                   *
c   longitudine, latitudine, intensità, eventuale peso                 *
c                                                                      *
c***********************************************************************
c                                                                      *
c     lun    = integer unità file fileou.                              *
c     i      = integer indici loop.                                    *
c     i3s    = integer soglia fitness sotto la quale stampare risultat *
c     iter   = integer numero di intereazioni.                         *
c     itpm   = integer tipo di rottura: 1 = rottura unilaterale        *
c              [tenere fisso su 2]      2 = rottura bilaterale.        *
c     legge  = integer relazione trasformazione valori KF in intensità:*
c              1 = lineare; legge 2 = quadratica.                      *
c     lpar   = integer dimensione vettore vpar (parametri input).      *
c     nrnd   = tipo arrotondamento intensità che è un numero intero:   *
c              nrnd 1 = intero più vicino; nrnd 2 = trocamento.        *
c     ns     = integer dimensione effettiva vettori dati.              *
c     nsp    = integer numero campioni serie temporali.                *
c     nsite  = integer massima dimensione vettori dati.                *
c     d2r    = real parametro conversione da deg a radianti.           *
c     deg    = real pigreco in degree (180).                           *
c     eps    = real precisione macchina.                               *
c     feps   = real funzione calcolo precisione macchina.              *
c     pig    = real pigreco in radianti.                               *
c     res    = real valore fitness funzione obiettivo.                 *
c                                                                      *
c     mdp    = integer vettore dati macrosismici osservati.            *
c              (macroseismic data point).                              *
c     vint   = integer vettore dati macrosismici calcolati.            *
c     vivt   = integer vettore accessorio subroutine finsor e sumfir.  *
c                                                                      *
c     array_x= real vettore generazione numeri random per parametri    *
c              input, per inversione Montecarlo.)                      *
c     re0v   = real matrice accessorio distanze epicentro - siti       *
c              per ogni segmento faglia.                               *
c     slat   = real vettore latitudini stazioni in radianti.           *
c     slon   = real vettore longitudini stazioni in radianti.          *
c     the0v  = real matrice accessorio azimut epicentro - siti         *
c              per ogni segmento faglia.                               *
c     tv     = real matrice accessorio tempi su ogni campione serie    *
c              temporale.                                              *
c     vlat   = real vettore input latitudini stazioni in degree.       *
c     vlon   = real vettore input longitudini stazioni in degree.      *
c     vpar   = real vettore parametri input.                           *
c     vparl  = real vettore parametro input inferiore.                 *
c     vparm  = real vettore parametro input superiore.                 *
c     vds    = real vettore distanze epicentro siti dati in km.        *
c     vkf    = real vettore dati kf adimensionali.                     *
c     vkat   = real vettore accessorio sub. sumfir per trasformazione  *
c              latitudini siti.                                        *
c     vkon   = real vettore accessorio sub. sumfir per trasformazione  *
c              longitudini siti.                                       *
c     yv     = real matrice accessorio dati radiazione onde S.         *
c                                                                      *
c***********************************************************************
      implicit none

      integer i, itpm, iter, i3s, legge, lf, lpar, lun, nrnd, ns, nsp
      integer mdp(ns), vint(ns), vivt(ns)
      real d2r, deg, eps, pig, res
      real slat(ns), slon(ns), vlat(ns), vlon(ns), vpar(lpar)
      real vkat(ns), vkon(ns), vkf(ns), vds(ns)
      real re0v(ns,2), the0v(ns,2), tv(nsp,ns,2), yv(4,nsp,ns,2)

      do lf = 1, itpm
        call finsor( lf, lpar, ns, nsp, d2r, deg,  eps, pig,
     .  slat, slon, vkat, vkon, vlat, vlon, vpar, re0v, the0v,
     .  tv, vivt, yv )

      enddo

c vectorial sum of components of kinematic function KF.
      call sumfir( itpm, lpar, ns, nsp, eps, vlat, vlon, vpar, re0v,
     . the0v, tv, yv, vds, vkf )

       call kf2int( legge, lpar, nrnd, ns, d2r, vds, vkf, vint,
     . vlat, vlon, vpar )

      call invres(i3s, lun, lpar, ns, vint, mdp, vlat, vlon,
     . vpar)
      if( iter.eq.1) then
        call cmpres(i3s, ns, vint, mdp, res)
        write(6,10) vpar(1), vpar(2), vpar(3), vpar(4), vpar(5),
     .  vpar(6), vpar(7), vpar(14), vpar(8), vpar(16), vpar(10),
     .  vpar(12)
        write(6,*) 'minimum residual = ', res
        write(42,*) vpar(1), vpar(2), vpar(3), vpar(4), vpar(5),
     .  vpar(6), vpar(7), vpar(14), vpar(8), vpar(16), vpar(10),
     .  vpar(12)
      endif

  10  format(2f8.3,4f6.0,2f5.0,3f7.2,e10.3)
      return
      end

c***********************************************************************
      subroutine finsor(ls1, lpar, ns, nsp, DR, deg,  eps, pig,
     .    slat, slon, vkat, vkon, vlat, vlon, vpar, re0v, the0v,
     .    tv, vivt, yv)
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
      INTEGER k,ivt,lpar,ls1,N,ns,nns
      integer vivt(ns)
      LOGICAL ALONG
      REAL I,I0,IMIN,IMAX,M,MACH,L
      REAL CTH,SINI,COSTHE
      DIMENSION RPMIN(4),RPMAX(4),YMIN(4),YMAX(4)
      DIMENSION vkat(ns), vkon(ns), vlat(ns), vlon(ns), vpar(lpar)
      real slat(ns), slon(ns)
      real ALAT, ALON, AN, DIP, DEPTH, DT, FL, PHI, RAKE, SVEL
      real re0v(ns,2), the0v(ns,2)
      real tv(nsp,ns,2), yv(4,nsp,ns,2)

      real RADPAT(4,0:nsp-1),GEOSP(0:nsp-1),DIREC(0:nsp-1)

*     EPS IS THE PRECISION OF COMPUTATION, CHECK IT !
*     INPUT IS INITIALIZED TO 0, READ WILL THEN ASK FOR THE NAME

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

      call stazs(ls1,ns,alat,alon,DR,deg,eps,fl,phi,pig,
     .re0v,the0v,slat,slon,vkat,vkon,vlat,vlon)
      nns=0
      PHI=PHI*DR
      DIP=DIP*DR
      RAKE=RAKE*DR

      iplo = 0

      do nns = 1, ns
        ivt = 0
        ivz = 0

        RE0=re0v(nns,ls1) / fl
        THE0=the0v(nns,ls1)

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
        R0SQ=RE0*RE0+DEPTH*DEPTH
        if(abs(R0SQ).le.eps) R0=0.
        R0=SQRT(R0SQ)
        I0=ATAN(RE0/DEPTH)
        COTHE0=COS(THE0)

C     ANTI-STRIKE RUPTURE REQUIRES TO CHANGE THE0 TO PI-THE0

        IF(.NOT.ALONG) COTHE0=-COTHE0
        COSTH0=SIN(I0)*COTHE0
        R1SQ=R0SQ+1.-2.*R0*COSTH0*SIGN(1.,M)
        if(abs(R1SQ).le.eps) R1SQ=0.
        R1=SQRT(R1SQ)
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
          BHALF2=BHALF*BHALF
          if(abs(BHALF2).le.eps) BHAFL2=0.
c          L=(-BHALF-SQRT((BHALF*BHALF)-A*C))/A
          L=(-BHALF-SQRT((BHALF2)-A*C))/A

          IF(ABS(L).LE.1) THEN
            ivt = ivt + 1

            R0SL=R0SQ+L*L-2*R0*L*COSTH0
            if(abs(R0SL).le.eps) R0SL=0.
c            R=SQRT(R0SQ+L*L-2*R0*L*COSTH0)
            R=SQRT(R0SL)
            COSTH=(R0*COSTH0-L)/R
          
C *** TH IS AN ANGLE BETWEEN DIRECTIONS (0-180 DEG), NOT AN AZIMUTH
C *** THE ACCURACY OF TH IS 1/1000 IF COSTH IS CLOSE TO 1

            TH=ACOS(COSTH)
         
            COSI=DEPTH/R
            RE0L=(RE0*RE0)+L*L-2*RE0*L*COTHE0
            if(abs(RE0L).le.eps) RE0L = 0.
c            RE=SQRT((RE0*RE0)+L*L-2*RE0*L*COTHE0)
            RE=SQRT(RE0L)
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
            DIREC(J)=1/(1-M*COSTH)
            GEOSP(J)=1/R

            DO K=1,4
              yv(K,J+1,nns,ls1) = RADPAT(K,J)*DIREC(J)*GEOSP(J)*M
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
            DIRMIN=MIN(DIRMIN,DIREC(J))
            DIRMAX=MAX(DIRMAX,DIREC(J))

            DO K=1,4
              RPMIN(K)=MIN(RPMIN(K),RADPAT(K,J))
              RPMAX(K)=MAX(RPMAX(K),RADPAT(K,J))
              YMIN(K)=MIN(YMIN(K),yv(K,J+1,nns,ls1))
              YMAX(K)=MAX(YMAX(K),yv(K,J+1,nns,ls1))
            END DO

          ELSE

            T = 0.
            TH=0
            DIREC(J)=0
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

c**********************************************************************
      subroutine stazs(ls1,ns,alat,alon,DR,deg,eps,fl,phi,pig,
     .re0v,the0v,slat,slon,vkat,vkon,vlat,vlon)
c**********************************************************************
c                                                                     *
c Subroutine to compute distance, azimuth of a station, relative to   *
c current epicentre and strike direction.                             *
c                                                                     *
c**********************************************************************
      implicit none
      
      integer i, ls1, ns
      real az, alat, alon, aklat, aklon, DR, deg, eps, fl, phi, psi,
     .  aatlon, aalat, aalon, sklat, sklon, sslat, sslon,
     .  RE0, THE0, pig
      real re0v(ns,2), the0v(ns,2), vkat(ns), vkon(ns)
      real slat(ns), slon(ns), vlat(ns), vlon(ns)

c     psi angolo in radianti (azimuth faglia)
      psi=phi*DR

c     conversione in radianti delle coordinate epicentro
      aalat=alat*DR
      aalon=alon*DR

      aatlon = 0.
      aalat=alat*DR
      aalon=alon*DR

      do 1 i=1,ns
c       calcolo dell'azimuth rispetto al nord

        call azim(eps,pig,aalat,aalon,slat(i),slon(i),az)

c       condizione controllo azimuth punto rispetto alla faglia
        if(az .lt. psi) then
          THE0= 2.*pig - psi + az
        else
          THE0= az - psi
        endif

        THE0=THE0/DR

        the0v(i,ls1) = THE0

c trasformazione in coordinate kilometriche secondo la rappresentazione
c UTM, con Ellissoide Internazionale, 1924 e relativo calcolo distanze 
c in km tra epicentro e punti.

c transformation absolute coordinates in relative coordinates.
c Routine GIPI wants a referiment point epicenter with longitude
c equal to zero.
        sslon = slon(i) - aalon

c transformation from geographyc coord. to meters.
        call gipi( eps, slat(i), sslon, sklat, sklon )
        call gipi( eps, aalat, aatlon, aklat, aklon )

c transformation from meters to Kilometers.
        sklat=sklat/1000.
        sklon=sklon/1000.
        aklat=aklat/1000.
        aklon=aklon/1000.

c computation of distance in Km.
        RE0 = sqrt((aklat-sklat)*(aklat-sklat)+
     .  (aklon-sklon)*(aklon-sklon))
        re0v(i,ls1) = RE0
        RE0=RE0/fl

c transformation relative coordinates in absolute coordinates.
        vkat(i) = sklat
        vkon(i) = sklon

    1 continue


      return
      end
C-----------------------------------------------------------------------
C     fine Subroutine staz
C-----------------------------------------------------------------------

      SUBROUTINE AZIM(eps,PIG,PHI1,ALMD1,PHI2,ALMD2,AZRAD)
      
c     subroutine di calcolo azimuth riferito al nord (data da zanolla)

      AJ=1.0067395e0
      ESQRD=0.006694318e0
      A=6378135e0

      PSDC1=SIN(PHI1)/COS(PHI1)
      PSDC2=SIN(PHI2)/COS(PHI2)
      DIFA=ALMD2-ALMD1
      IF(DIFA.EQ.0e0) DIFA=0.0000001e0
      AAPSD = AJ+PSDC1*PSDC1
      if(abs(AAPSD).le.eps) AAPSD = 0.
      AJPSD = AJ+PSDC2*PSDC2
      if(abs(AJPSD).le.eps) AJPSD = 0.
c      COTAZ=SIN(PHI1)*((1e0/(AJ*PSDC1))*PSDC2+(ESQRD/SQRT(AJ+PSDC1*PSDC1
c     .))*SQRT(AJ+PSDC2*PSDC2)-COS(DIFA))/SIN(DIFA)
      COTAZ=SIN(PHI1)*((1e0/(AJ*PSDC1))*PSDC2+(ESQRD/SQRT(AAPSD
     .))*SQRT(AJPSD)-COS(DIFA))/SIN(DIFA)
      SINAZ=1e0/SQRT(1e0+COTAZ*COTAZ)

      if (DIFA.eq.0e0) then
         if (PHI1-PHI2.le.0e0) then
            AZRAD=0e0
            return
         else
            AZRAD=PIG
            return
         endif
      endif
      if (DIFA.lt.0e0) SINAZ=-SINAZ
      COSAZ=COTAZ*SINAZ
      AZRAD=ATAN(SINAZ/COSAZ)
      IF (COSAZ.lt.0e0) AZRAD=AZRAD+PIG
      IF (AZRAD.lt.0e0) AZRAD=PIG*2e0+AZRAD
      return
      end

************************************************************************

      SUBROUTINE GIPI(eps,RLAT,DLON,X,Y1)
      INTEGER N
      REAL ALFA(6),RLAT,DLON,X,Y1,SIN1,COS1,COS2,COS4,COS6,
     . EN,RHO,CHI,X1

C     CONVERTE DA GEOGRAFICHE A PIANE

      DO N = 1, 6
        ALFA(N)=DLON**N/FLOAT(N)
      ENDDO
      SIN1=SIN(RLAT)
      COS1=COS(RLAT)
      CALL NRHO (eps,RLAT,EN,RHO)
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

      SUBROUTINE NRHO(eps,RLAT,EN,RHO)
      REAL RLAT,EN,RHO,AA,E2,DD

C     Dati Ellissoide Internazionale 1924
C     AA=raggio equatoriale, E2=schiacciamento*2 (E=1/297.5 circa)

      DATA AA/6378388./,E2/0.0067226700223/

      DD=1.-E2*(SIN(RLAT)*SIN(RLAT))
      if(DD.le.eps) DD = eps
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
      subroutine sumfir(itpm, lpar, ns, nsp, eps, vlat, vlon,
     . vpar, re0v, the0v, tv, yv, vds, vkf)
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
      real re0v(ns,2), tv(nsp,ns,2), the0v(ns,2), yv(4,nsp,ns,2)

      DIMENSION XONE(CDIM)
      EQUIVALENCE (XONE,RE01)

      REAL M2

      DIMENSION XTWO(CDIM)
      EQUIVALENCE (XTWO,RE02)

*     local variables

* *** INITIALIZATION BLOCK *********************************************

      its = 1
      job = 0

      ikod=0

      ls12 = 1
      call readsi( ls12, its, lpar, nps, ns,  re0v, the0v,
     . vlat, vlon, vpar, N1, ALAT, ALON, DT1, PHI1, RAKE1, DIP1,
     . XL1, depth1, M1, RE01, THE01, slat1, slon1 )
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

      IF (itpm.EQ.2) THEN

*       RESET INIT FOR SECOND FILE
        ls12 = 2
        call readsi( ls12, its, lpar, nps, ns, re0v, the0v,
     .  vlat, vlon, vpar, N2, ALAT, ALON, DT2, PHI2, RAKE2, DIP2,
     .  XL2, depth2, M2, RE02, THE02, slat2, slon2 )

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
      THE01 = the0v(its,1)
      RE02 = re0v(its,2)
      THE02 = the0v(its,2)

      slat1=vlat(its)
      slon1=vlon(its)
      slat2=vlat(its)
      slon2=vlon(its)
   
      FFMAX=0.
      ffshe2=0.
      ffshn2=0.
      ffsve2=0.
      ffsvn2=0.

      IF(itpm.EQ.2) THEN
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
      IF(itpm.NE.2) t2=t1

  72  CONTINUE

      IF(T2-T1.LT.-DT2/2..and.abs(T2-T1).ge.eps) THEN

        IF( itpm.eq.2 ) THEN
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
      FEFN=(FFE*FFE)+(FFN*FFN)
      if(FEFN.le.eps) FEFN=0.
c      FFTOT=SQRT((FFE*FFE)+(FFN*FFN))
      FFTOT=SQRT(FEFN)
      IF(FFMAX.LT.FFTOT) THEN
        FFMAX=FFTOT
        TMAX=T1
      ENDIF

      GO TO 7

C *** CLOSE LOOP OVER TIME *********************************************

*     SKIP REST OF TIME SERIES

c      write(41,*) 'prima 81 k1, its, tv ', k1, its, tv(k1,its,1)
   81 CONTINUE

      k1 = k1 + 1
      T1 = tv(k1,its,1)
c      write(41,*) 'in 81 ', T1
      IF(T1.EQ.0..OR.T1.EQ.9999) then
c        write(41,*) 'vai 83, T1 ', T1
        GO TO 83
      ENDIF

      GO TO 81

*     SKIP REST OF TIME SERIES

   82 CONTINUE
c      write(41,*) 'prima 82 k2, its, tv ', k2, its, tv(k2,its,2)

      k2 = k2 + 1
      IF(itpm.EQ.2) then
        T2 = tv(k2,its,2)
      ENDIF
c      write(41,*) 'in 82 ', T2
      IF(T2.EQ.0..OR.T2.EQ.9999) then
c      write(41,*) 'vai 83, T2 ', T2
        GO TO 83
      ENDIF

      IF(itpm.NE.2) THEN
        go to 83
      ENDIF

      GO TO 82

   83 CONTINUE
c      write(41,*) 'T1, T2 ', T1, T2

c     uscita per mappare

      job=job+1

      vds(its) = re01
      vkf(its) = ffmax

*     SKIP SPECTRA IF NEEDED
      its = its + 1

*     PREPARE FILES FOR NEXT RUN
      ls12 = 1
      call readsi( ls12, its, lpar, nps, ns,  re0v, the0v,
     . vlat, vlon, vpar, N1, ALAT, ALON, DT1, PHI1, RAKE1, DIP1,
     . XL1, depth1, M1, RE01, THE01, slat1, slon1 )

      if(its.eq.(ns+1)) go to 99

 86   continue

      RE02=RE01
      THE02=THE01

      IF(itpm.EQ.2) THEN
      ls12 = 2
      call readsi( ls12, its, lpar, nps, ns,  re0v, the0v,
     . vlat, vlon, vpar, N1, ALAT, ALON, DT2, PHI2, RAKE2, DIP2,
     . XL2, depth2, M2, RE02, THE02,  slat2, slon2 )

   88   continue

*       INTRODUCE DIMENSIONS

      ENDIF

      re01=re01*xl1
      depth1=depht1*xl1
      dt1=dt1*ut1

      IF(itpm.EQ.2) THEN
        re02=re02*xl2
        depth2=depht2*xl2
        dt2=dt2*ut2
      ENDIF

      IF(itpm.EQ.2) THEN
        IF(ABS(RE01-RE02).GT.0.05.OR.THE01.NE.THE02) GO TO 985
      ENDIF
      GO TO 6

C *** CLOSE LOOP OVER STATION ***********************************************

 985  WRITE(*, 32)
  32  FORMAT(5X,'**** ERROR: INCONSISTENT LOCATIONS')

 99   CONTINUE

      END

C*********************************************************************
      subroutine readsi(ls12, its, lpar, nps, ns, re0v, the0v,
     . vlat, vlon,  vpar, N, ALAT, ALON, DT, PHI, RAKE,
     . DIP, XL, depth, M, RE0, THE0, slat, slon)
C*********************************************************************

      integer lpar, ls12, nps, ns

      real M, vpar(lpar), vkf(ns)
      real vlat(ns), vlon(ns)
      real re0v(ns,2), the0v(ns,2)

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
      RE0 = re0v(its,ls12) / XL
      THE0 = the0v(its,ls12)
      slat=vlat(its)
      slon=vlon(its)

      return
      end

c***********************************************************************
      subroutine kf2int(legge, lpar, nrnd, ns, d2r, vds, vkf, vint,
     . vlat, vlon, vpar)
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

      integer i0, legge, lpar, n, ns, nrnd
      integer iround
      integer vint(ns)
      
      real a, dcm, dcp, d2r, plm, plp, rint, smo,
     . v0, vlkf, vlsmo, xr, xt, yr, yt
      real vds(ns), vkf(ns), vlat(ns), vlon(ns), vpar(lpar)

c-----------------------------------------------------------------------
c CALCOLO.

c trasformazione angolo strike in radianti.
      a = vpar(3)*d2r

c smo = momento sismico.
      smo = vpar(12)
c      print*, 'smo ', smo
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
      i0 = iround( nrnd, rint )

c----------------------------------------

      do n = 1, ns

c trasformazione coordinate siti con riferimento all'epicentro e in km.
        xt = (vlon(n) - vpar(2)) * (111.117*cos((vpar(2)*d2r)))
        yt = (vlat(n) - vpar(1)) * 111.117

cc rotazione coordinate siti di un angolo = azimuth.
        xr = xt*cos(a) - yt*sin(a)
        yr = xt*sin(a) + yt*cos(a)

        if( yr.ge.plm.and.yr.le.plp.and.xr.ge.dcm.and.xr.le.dcp ) then
c per valori di kf di distanza minore =  a 5 km dalla linea della
c sorgente, si assegna il massimo valore calcolato per la sintesi.
          vint(n) = i0

        else
c calcolo su valori di kf di distanza maggiore di 5 km.
          vlkf=log10(vkf(n))
          call cmpint( legge, smo, vlkf, vlsmo,  rint )

c arrotondamenti.
          vint(n) = iround( nrnd, rint )

  	  if (vint(n).le.0 ) vint(n) = 1

  	endif
        if( vint(n).ge.12. ) vint(n) = 11

      enddo

      return 
      end

c***********************************************************************
      subroutine rkfmin(ns, dcp, vds, vkf,  v0)
c***********************************************************************
c                                                                      *
c   Ricerca valore kf massimo per distanze > 5 km.                     *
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
      integer function iround(nrnd, rint)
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
      subroutine cmpint(legge, smo, vlkf, vlsmo,  rint)
c***********************************************************************
c                                                                      *
c   Routine per il calcolo della intensita`, mediante relazione        *
c di conversione, da valori di KF.                                     *
c                                                                      *
c***********************************************************************
      implicit none

      integer legge

      real derint, rint, smo, v, vlkf, vlsmo

      if( legge.eq.1 ) then
c legge lineare.
        rint=9.241+vlkf*3.358+8.04e-27*smo
        if( rint.ge.12. ) rint = 11

      elseif( legge.eq.2 ) then
c legge quadratica.
        rint = 118.488-vlkf*0.9456+(vlkf*vlkf)*0.8101-
     .  vlsmo*9.686+0.2575*vlkf*vlsmo+0.2152*(vlsmo*vlsmo)

        derint = -0.9456+0.2575*vlsmo+vlkf*1.62
        if( derint.lt.0 ) then
c          write(6,*) 'INTENSITY RELATION BELOW LIMIT!!!'
          v=(0.9456-(0.2575*vlsmo))/1.62
          rint= 118.488-v*0.9456+(v*v)*0.8101-
     .    vlsmo*9.686+0.2575*v*vlsmo+0.2152*(vlsmo*vlsmo)
        endif
c correzione per limite massima scala intensita`.
        if( rint.ge.12. ) rint = 11

      elseif( legge.eq.3 ) then
c legge lineare su terremoti norvegesi usando tutti i dati.
        rint = 4.952+vlkf*0.662+9.41e-25*smo
        if( rint.gt.8. ) rint = 8.
        if ( vlkf.le.-2.045.and.rint.lt.1. ) rint = 1.

      endif

      return
      end

c***********************************************************************
      subroutine cmpres(i3s, ns, vint, mdp, res)
c***********************************************************************
c                                                                      *
c   Funzione obiettivo Routine to compute point residuals.             *
c                                                                      *
c***********************************************************************
      implicit none

      integer i, i3s, ns
      integer vint(ns), mdp(ns)

      real res

c inversion.
      res = 0
      do i = 1, ns
        if( vint(i).ne.-9999 ) then
          res = res + ((vint(i) - mdp(i))*(vint(i) - mdp(i)))
        endif
      
      enddo

      return
      end

c***********************************************************************
      subroutine invres(i3s, lunou, lpar, ns, vint, mdp, vlat, vlon,
     . vpar)
c***********************************************************************
c                                                                      *
c   Funzione obiettivo Routine to compute point residuals.             *
c   Routine to compute and record point residuals.                     *
c                                                                      *
c***********************************************************************
      implicit none

      integer i, i3s, lpar, lunou, ns
      integer vint(ns), mdp(ns)

      real res, vlat(ns), vlon(ns), vpar(lpar)

c inversion.
      res = 0
      do i = 1, ns
        if( vint(i).ne.-9999 ) then
          res = res + ((vint(i) - mdp(i))*(vint(i) - mdp(i)))

        endif

      
      enddo

      if(res.le.i3s) then
        write(lunou,10) vpar(1), vpar(2), vpar(3), vpar(4), vpar(5),
     .  vpar(6), vpar(7), vpar(14), vpar(8), vpar(16), vpar(10),
     .  vpar(12), res
      endif
  10  format(2f8.3,4f6.0,2f5.0,3f7.2,e10.3,f7.0)

      return
      end

