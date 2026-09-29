      integer function nxtfld(line,j)

      implicit none
      CHARACTER(LEN=*) line
      integer i,j,l

      l = len(line)
      do i = j, l
        nxtfld = i
        if (line(i:i) .ne. ' ') exit
      enddo
      return
      END FUNCTION nxtfld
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
