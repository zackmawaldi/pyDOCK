! this subroutine fixes the points that orient will use in defining
! the rotation translation matrix.
! BKS, 07/89
! remove global variables RGC, 09/2011
!----------------------------------------------------------------------

      subroutine fixpts(numnod, spcorr, cl, iasign, xos, xor, maxpts, maxatmpos, maxctr)

      implicit none

! max sizes (GFortran needs these first)
      integer maxpts
      integer maxatmpos
      integer maxctr

      integer numnod !how many sphere pairs are being used
      real    spcorr(3, maxpts)
!       spcorr:  receptor sphere center coordinates.
      real    cl(3, maxatmpos)
!       cl:  ligand atom center coordinates.  
      integer iasign(maxctr, 2)
      real xos(3, maxctr)
      real xor(3, maxctr)

      integer count
!     just for debugging, jklyu, 2019.03.28

      !just for debugging, jklyu, 2019.03.31
!        !just for debugging, jklyu, 2019.03.30
!      enddo
      !just for debugging, jklyu, 2019.03.30
      do count = 1, numnod
        !copy receptor spheres into xor
        xor(1, count) = spcorr(1, iasign(count, 2))
        xor(2, count) = spcorr(2, iasign(count, 2))
        xor(3, count) = spcorr(3, iasign(count, 2))
        !copy ligand spheres into xos
        xos(1, count) = cl(1, iasign(count, 1))
        xos(2, count) = cl(2, iasign(count, 1))
        xos(3, count) = cl(3, iasign(count, 1))
        !just for debugging, jklyu, 2019.03.30
      enddo
      !just for debugging, jklyu, 2019.03.30

      return
      END SUBROUTINE fixpts
!----------------------------------------------------------------------
!
!       Copyright (C) 2001 David M. Lorber and Brian K. Shoichet
!              Northwestern University Medical School
!                         All Rights Reserved.
!----------------------------------------------------------------------
!
!
!----------------------------------------------------------------------
!
!       Copyright (C) 1992 Regents of the University of California
!                      Brian K. Shoichet and I.D. Kuntz
!                         All Rights Reserved.
!
!----------------------------------------------------------------------
!
