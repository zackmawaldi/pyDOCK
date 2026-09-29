      subroutine addcol(nam, spheres0)

      use errorformats
      use filenums
      use spheres

      implicit none

      character (len=30) nam
      type(spherest), intent(inout) :: spheres0

      if (spheres0%numcol .ge. MAXCOL) then
        write(OUTDOCK, HALT3) 'Too many colors, maximum is: ', MAXCOL
        write(OUTDOCK, HALT0)
        stop
      endif
      spheres0%numcol = spheres0%numcol + 1
      spheres0%colnam(spheres0%numcol) = nam

      return
      END SUBROUTINE addcol
!----------------------------------------------------------------------
!
!       Copyright (C) 2001 David M. Lorber and Brian K. Shoichet
!              Northwestern University Medical School
!                         All Rights Reserved.
!----------------------------------------------------------------------
!
!----------------------------------------------------------------------
!
!       Copyright (C) 1992 Regents of the University of California
!                      Brian K. Shoichet and I.D. Kuntz
!                         All Rights Reserved.
!
!----------------------------------------------------------------------
!

