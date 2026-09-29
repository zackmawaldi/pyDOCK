      integer function nxtsp(line,j)

      implicit none
      CHARACTER(LEN=*) line
      integer i,j,l

      l = len(line)
      do i = j, l
        nxtsp = i
        if (line(i:i) .eq. ' ') exit
      enddo
      return
      END FUNCTION nxtsp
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
