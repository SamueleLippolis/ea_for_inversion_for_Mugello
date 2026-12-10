c***********************************************************************
      subroutine readat(lun, nsite, mdp, ns, vlat, vlon)
c***********************************************************************
c                                                                      *
c   Subroutine per la lettura dei dati macrosismici.                   *
c   longitudine, latitudine, intensità, eventuale peso                 *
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

