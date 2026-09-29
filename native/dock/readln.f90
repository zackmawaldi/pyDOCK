! opens indock file?
      subroutine readln(runit, fname, fail, nlines, MAXLNS, lines)

      use errorformats
      use filenums

      implicit none

      integer runit !file handle
      logical fail
      CHARACTER(LEN=*) fname !what is this??
      integer nlines
      integer, intent(in) :: MAXLNS
      character (len=300), dimension(MAXLNS), intent(inout) :: lines

!     read  file, if present
      open(unit=runit, file=fname, status='old', err=80, action='read')
      do while (.true.)
        if (nlines .ge. MAXLNS) then
          write(OUTDOCK, HALT1) 'Too many lines in parameter file'
          write(OUTDOCK, HALT4) '  Recompile with higher ',MAXLNS,' in dock.h'
          write(OUTDOCK, HALT0)
          close(runit)
          stop
        endif
        nlines = nlines + 1
        read(runit, '(a300)', end=20) lines(nlines)
      enddo

20 continue
      nlines = nlines - 1
      fail = .false.
      return

80 continue
      fail = .true.
      return
      END SUBROUTINE readln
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
