c***********************************************************************
      subroutine reaset(lun, lpar, vparl, vparm, iter, i3s, filein,
     . fileou)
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
      integer iter, i3s, lun, lpar
      real deg, vparl(lpar), vparm(lpar)

      print*, 'range param:minimo          -    massimo'
      read(lun,'(A)') commento
      read(lun,*) iter, i3s
      read(lun,'(A)') commento
      read(lun,*) vparl(1), vparm(1)
      print*, 'lat.   = ', vparl(1), ' - ', vparm(1)
      read(lun,'(A)') commento
      read(lun,*) vparl(2), vparm(2)
      print*, 'lon.   = ', vparl(2), ' - ', vparm(2)
      read(lun,'(A)') commento
      read(lun,*) vparl(3), vparm(3)
      print*, 'strike = ', vparl(3), ' - ', vparm(3)
      read(lun,'(A)') commento
      read(lun,*) vparl(4), vparm(4)
      print*, 'rake   = ', vparl(4), ' - ', vparm(4)
      read(lun,'(A)') commento
      read(lun,*) vparl(5), vparm(5)
      print*, 'dip    = ', vparl(5), ' - ', vparm(5)
      read(lun,'(A)') commento
      read(lun,*) vparl(6), vparm(6)
      print*, 'depth  = ', vparl(6), ' - ', vparm(6)
      read(lun,'(A)') commento
      read(lun,*) vparl(7), vparm(7)
      print*, 'length+ = ', vparl(7), ' - ', vparm(7)
      read(lun,'(A)') commento
      read(lun,*) vparl(14), vparm(14)
      print*, 'length- = ', vparl(14), ' - ', vparm(14)
      read(lun,'(A)') commento
      read(lun,*) vparl(10), vparm(10)
      print*, 'VS      = ', vparl(10), ' - ', vparm(10)
      read(lun,'(A)') commento
      read(lun,*) vparl(8), vparm(8)
      print*, 'mach + = ', vparl(8), ' - ', vparm(8)
      read(lun,'(A)') commento
      read(lun,*) vparl(16), vparm(16)
      print*, 'mach-  = ', vparl(16), ' - ', vparm(16)
      read(lun,'(A)') commento
      read(lun,*) vparl(12), vparm(12)
      print*, 'seis mom = ', vparl(12), ' - ', vparm(12)
      read(lun,'(A)') commento
      read(lun,*) vparl(9)
      read(lun,'(A)') commento
      read(lun,*) vparl(11)
      read(lun,'(A)') commento
      read(lun,*) filein
      read(lun,'(A)') commento
      read(lun,*) fileou
      print*, '-------------------------------------------'

      vparm(9) = 0
      vparm(11) = 0
      vparl(13) = 0
      vparm(13) = 0
      vparl(15) = 0
      vparm(15) = 0

      return
      end

