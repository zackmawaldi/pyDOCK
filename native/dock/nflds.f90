!  --counts number of fields in a line           ECM  5/91
!  --modified to support longer lines            DAG  8/94
!
      integer function nflds(line)

      implicit none
      CHARACTER(LEN=*) line
      integer l,pos1, pos2

!     functions:
      integer nxtfld, nxtsp

      l = len(line)
      nflds = 0
      pos2 = 1
10 continue
      pos1 = nxtfld(line, pos2)
      if (pos1.eq.l .and. line(l:l).eq.' ') then
        goto 90  ! TODO: replace GOTO with structured control flow
      else
        nflds = nflds + 1
      endif
      pos2 = nxtsp(line, pos1)
      if (pos2.eq.l .and. line(l:l).ne.' ') then
        goto 90  ! TODO: replace GOTO with structured control flow
      else
        goto 10  ! TODO: replace GOTO with structured control flow
      endif
90 continue
      return
      END FUNCTION nflds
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
