!
! keyword subroutines
! written by Michael L. Connolly
! Department of Pharmaceutical Chemistry
! University of California at San Francisco
! Copyright 1993 by the Regents of the University of California
! last revised February 14, 1994
!
! Modified to support force-field score minimization DAG 4/94.
! DAG modifications 7/94:
!      added critical_clusters (ACG)
!      added solvation database support (BKS)
! DAG modifications 8/94:
!      updated keywords to more meaningful things (group decision)
! At some point critical_clusters were removed
!
! read option or parameter file
!
      subroutine readfl(runit, fname, OUTDOCK, phimap0, recdes0, ligdes0, options0, spheres0, &
          MAXLNS, lines, errflg)

      use errorformats
      use phimaptype
      use optionstype
      use spheres

      implicit none

      integer runit !the file number/read unit/etc
      CHARACTER(LEN=*) fname
! outdock file specifier, so data can be written out if there are problems
      integer, intent(in) :: OUTDOCK
! these are user-defined types that contain information about grids (usually)
      type(phimap), intent(inout) :: phimap0, recdes0, ligdes0
      type(options), intent(inout) :: options0
      type(spherest), intent(inout) :: spheres0
! where INDOCK is stored...
      integer, intent(in) :: MAXLNS
      character (len=300), dimension(MAXLNS), intent(inout) :: lines
      logical, intent(inout) :: errflg

      integer nlines, fline, lline
      character (len=30) filvrn
      logical fail

      nlines = 0
      fline = 1
      call readln(runit, fname, fail, nlines, MAXLNS, lines)
      if (fail) then
        write(OUTDOCK, HALT2) 'Cannot open parameter file: ', fname
        write(OUTDOCK, HALT0)
        stop
      endif
      lline = nlines
      if (lline .gt. fline) then
        call getvrn(fline, filvrn, MAXLNS, lines)
        if (filvrn .eq. '3.8') then
          fline = fline + 1
!         replace # and following characters by blanks
          call blankc(fline, lline, MAXLNS, lines)
          call readkw(fline, lline, OUTDOCK, phimap0, recdes0, ligdes0, options0, spheres0, &
              MAXLNS, lines, errflg)
        else
          write(OUTDOCK, HALT2) 'Unknown version in parameter file: ', fname
          write(OUTDOCK, HALT0)
          stop
        endif
      endif
      close(runit) !actually close input files

      return
      END SUBROUTINE readfl
!----------------------------------------------------------------------
!
!       Copyright (C) 2001 David M. Lorber and Brian K. Shoichet
!              Northwestern University Medical School
!                         All Rights Reserved.
!----------------------------------------------------------------------
