!     This subroutine searches through a database of "ligands", and
!     returns the highest-scoring orientations found for the highest-
!     scoring molecules.  
!     Addition of dock 3.0 features ECM 5/91, latest modifications 3/92.
!     Modified to support force-field score minimization DAG 4/94.
!     Added support for solvation info (BKS)
!     Rewritten to support different, more flexible call structure (RGC) 2011.
!-----------------------------------------------------------------------
      module score_only_search

      implicit none
      contains

      subroutine run_score_only_search(grids0, phimap0, recdes0, ligdes0, gist0, solvmap0, &
          rec_des_r0, vdwmap0, options0, allminlimits, allmaxlimits,spheres0, MAXTYV, sra, srb, &
          MAXOR, MAXCTR, fdlig)


      use phimaptype
      use gisttype
      use solvmaptype
      use vdwmaptype
      use status
      use optionstype
      use gridstype
      use db2type
      use ligscoretype
      use matchtype
      use match_table
      use filenums
      use spheres
      use score_mol
      use atomscoretype

! these are the dynamically allocated grids
      type(flexgrids), intent(inout) :: grids0
! these are user-defined types that contain information about grids (usually)
      type(phimap), intent(inout) :: phimap0, recdes0, ligdes0
      type(gistparm), intent(inout) :: gist0, rec_des_r0
      type(solvmap), intent(inout) :: solvmap0
      type(vdwmap), intent(inout) :: vdwmap0
! options
      type(options), intent(in) :: options0
! for outside grid checking
      real, dimension(3) :: allminlimits, allmaxlimits
! spheres & chemical matching data
      type(spherest), intent(in) :: spheres0
! vdw parameters
      integer, intent(in) :: MAXTYV ! vdw types
      real, dimension(MAXTYV), intent(in) :: sra, srb !square roots of vdw parms
      integer, intent(in) :: MAXOR ! max orientations
      integer, intent(in) :: MAXCTR !!how many centers match, 4 is fine
      integer (kind=8), intent(inout) :: fdlig !ligand file handle

!     variables --
      type(db2) :: db2lig !ligand data stored here
      type(ligscoret) :: ligscore !saves many top poses
      type(ligscoret) :: ligscore_mini !saves top poses for minimizer
      type(ligscoret) :: ligscoreeach !saves one top pose for each flexible receptor combination
      type(atomscoret) :: atomscore !recalculate per atom scores
      !type(matcht) :: match !stuff about matching
      type(matcht) :: match_mini !match object for minimizer
      type(match_table_t) :: matchtable !lookup table for matches
      integer :: maxmatch !max num of elements in matchtable
      integer :: temp_match
      character (len=128) :: rig_frag_name
      character (len=80) :: prefix
      integer :: match_index
      character (len=80) molout !filename to save
      character (len=80) molout_premin !premin filename to save
      logical iend
!        iend:  indicator variable for end of ligand file.
!               is equal to zero if end not reached.
      integer molct
!        molct:  the number of ligands searched on this run.
      integer count !temp counter, don't use i,j,n or other one letter nonsense
! best scoring conformation for a given ligand
      integer flush_int
!        # of compounds interval to flush buffer to OUTDOCK
      real tcorr(3, MAXPTS) !used to hold the rigid component heavy atom
      integer tcolor(MAXPTS)
      integer tcount !count of rigid heavy atoms
      integer tcountorig !not counting cloud additional match spheres
      real telaps, time2, time1 !times
      integer tot_match, tot_sets, tot_nodes, num_hier !this are to keep track of stats, TEB
      integer(KIND=8) tot_complex
      integer total_iter
      integer final_iter
      logical exists
      integer dock_status !uses status.h enums
      integer istat !ligand file status
      integer istat_premin !premin ligand file status
      integer tempsave, temprank !counter for multiple output
      integer tempmini !counter for minimizer
      integer temp_ori !counter for original matchnum
      integer cloudcount, cloudtotal !counter and overall # of times to run
      logical doing_cloud !whether or not the cloud is actually happenin
      integer setstart, setend !controls which sets (complete confs) to score
      integer centrl !ligand seed (start) sphere
      integer centrr !receptor seed (start) sphere
      integer debug1 !temporary variable used in debugging loops
! variables for match_method choosing, control
      real curdislim !temporary variable, keeps track of current distance limit
      logical more_matches !true if we want to find more matches.
! these are the new degeneracy controls. the 2 hashes are the sets of matching
! spheres, one for rec, one lig. the count is how many pairs have been added.
      integer hash(MAXOR, MAXCTR), hashcount
      integer (kind=8) :: fdmol !output mol2.gz file handle
      integer (kind=8) :: fdmol_premin !premin output mol2.gz file handl
      integer :: outcount

! format lines for output
      character (len=*), parameter :: molexam = '(i8,"  molecules examined on this run")'
      character (len=*), parameter :: outdockerr = '(i6,1x,a16,i8,1x,i10,1x,f7.2,1x,a)'
      character (len=*), parameter :: outdockline = &
          '(i6,1x,a16,1x,a16, 1x,i8,1x,i10,1x,f7.2,1x,i3,1x,i9,1x,i9,' // &
          '1x,i6,3x,i3,2x, f7.2,1x,f7.2,1x,f7.2,f7.2,1x,f7.2,1x,f7.2,' // &
          '1x,f7.2,1x,f7.2, 1x,f7.2,f10.2)'

!     --- initialize variables ---
      call allocate_ligscore(ligscore, options0%nsav, OUTDOCK)
      call allocate_atomscore(atomscore, maxpts, OUTDOCK)
      if (options0%flexible_receptor .and. options0%score_each_flex) then
        call allocate_ligscore(ligscoreeach, grids0%total_combinations, OUTDOCK)
      endif
      flush_int = options0%input_flush_int !flush after every (this many) ligands
      molct = 0
      num_hier = 0
      tot_match = 0
      tot_sets = 0
      tot_nodes = 0
      tot_complex = 0
      maxmatch = 500
      call allocate_matchtable(matchtable, maxmatch, OUTDOCK)
      iend = .false.
!     open output files for the pre-minimizer
      if ((options0%minimize .eq. 1) .and. (options0%output_premin .eq. 1)) then
        open(unit=OUTDOCK_premin, file='OUTDOCK_premin', action='write')
        molout_premin = trim(options0%outfil)//'premin.mol2.gz'
        call gzopen(fdmol_premin, 'w', molout_premin, istat_premin) !ope
      endif
!     open output files
      molout = trim(options0%outfil)//'mol2.gz'
!     calculation of receptor sphere-sphere distances.
      call gzopen(fdmol, 'w', molout, istat) !open output ligand file
      !top of main section of OUTDOCK file
      write(OUTDOCK, &
          '(a,a,a,a)') '  mol#           id_num     flexiblecode  matched    nscored  ', &
          '  time hac    setnum    matnum   rank cloud    elect +  gist', &
          ' +   vdW + psol +  asol + inter + rec_e + rec_d + r_hyd =', '    Total'
      if ((options0%minimize .eq. 1) .and. (options0%output_premin .eq. 1)) then
        write(OUTDOCK_premin, &
            '(a,a,a,a)') '  mol#           id_num     flexiblecode  matched    nscored  ', &
            '  time hac    setnum    matnum   rank cloud    elect +  gist', &
            ' +   vdW + psol +  asol + inter + rec_e + rec_d + r_hyd =', '    Total'
      endif

!     endif
      final_iter = 0
      do while (.not. iend) !an actual loop
        total_iter = 0
!       --- read a ligand structure from the dbase ---
        call ligread2(db2lig, options0, iend, tcorr, tcolor, tcount, fdlig) !read one hierarchy

        ! add the current number of conformations in the hierarchy to
        ! calaculate the total nuber docked.  
        tot_sets = tot_sets + db2lig%total_sets
        tot_nodes = tot_nodes + db2lig%total_confs
        num_hier = num_hier + 1

        tcountorig = tcount !save the number of matching spheres here
        temp_match = 0 !initialize various things
        dock_status = NOMATCH
        ligscore%savedcount = 0 !reset the number of poses saved
        ligscore%numscored = 0
        if (options0%flexible_receptor .and. options0%score_each_flex) then
          call reset_ligscore(ligscoreeach)
        endif
        telaps = 0.0
        if (iend) then !if end of file read, no more ligands
          exit !break out of do loop
        endif
        molct = molct + 1
!       check for minimum, maximum number of atoms.
        if ((db2lig%total_heavy_atoms .lt. options0%natmin) &
            .or. (db2lig%total_heavy_atoms .gt. options0%natmax)) then
          write(OUTDOCK, outdockerr) molct, db2lig%refcod, temp_match, ligscore%numscored, telaps, &
              'skip_size'
          if ((options0%minimize .eq. 1) .and. (options0%output_premin .eq. 1)) then
            write(OUTDOCK_premin, outdockerr) molct, db2lig%refcod, temp_match, &
                ligscore%numscored, telaps, 'skip_size'
          endif
          cycle !skip to next molecule
        endif
! strategy for cloud matching. add extra match spheres to tcorr, tcount, tcolor
! run intdis, reord, makbin, the match loop after that.
! then dock each cluster. if not doing clusters or no cluster information
! is present for this ligand, treat whole ligand as a single cloud/cluster
        if (options0%do_clusters .and. (db2lig%total_clusters .gt. 0)) then
          cloudtotal = db2lig%total_clusters
          doing_cloud = .true.
        else
          cloudtotal = 1
          doing_cloud = .false.
        endif

! this loop is either run once (no clouds) or once for each cloud
        do cloudcount = 1, cloudtotal !for each cloud, or once for whole ligand
          call get_time(time1) !time before this ligand is scored saved now
          ligscore%numscored = 0
          if (doing_cloud) then !add to tcorr, tcolor, tcount
            tcount = tcountorig !reset to before adding cloud matching spheres
            call add_cloud_spheres(cloudcount, tcorr, tcolor, tcount, db2lig)
          endif
!         initialize variables for subgraph generation.
          dock_status = NOMATCH
          hashcount = 0 !reset the degeneracy counter to 0
          curdislim = options0%dislim !start at beginning no matter what

!          do while (more_matches)
!               this is the call that generates orientations, which proceeds to 
!               run through the hierarchy and scoring, etc
                !match just puts things into coml, comr, rot now

!                  fix a bug here, jklyu, 2019.04.01

!              enddo
!            enddo
!              else !no if,  check time though
!                telaps = time2 - time1
!                else !this means we want to do another run
!                  curdislim = curdislim + options0%disstep !increment distance tolerance
!                  !the hashes stay the same and aren't reset so we don't repeat
!                  !work                
!                endif
!              endif
!            endif
!          enddo
          ! match_get
          rig_frag_name = trim(db2lig%rig_frag_code)
          match_index = 0
          call match_get(matchtable, MAXOR, OUTDOCK, rig_frag_name, match_index)
          !calculating the total number of match or orientations obtained during docking run
          !tot_match =  tot_match + match%nmatch
          tot_match =  tot_match + matchtable%matches(match_index)%nmatch
          ! calculating the total number of complexes attempted during
          ! the docking
          !tot_complex = tot_complex + match%nmatch * db2lig%total_sets 
          tot_complex = tot_complex + matchtable%matches(match_index)%nmatch * db2lig%total_sets

! init these here???
          ligscore%savedcount = 0 !reset the number of poses saved
          if (options0%flexible_receptor .and. options0%score_each_flex) then
            call reset_ligscore(ligscoreeach)
          endif
! part of clouds is to only score certain clusters of poses.. needs passed here
          if (doing_cloud) then !change setstart & setend
            setstart = db2lig%cluster_set_start(cloudcount)
            setend = db2lig%cluster_set_end(cloudcount)
          else !if not doing clouds
            setstart = 1
            setend = db2lig%total_sets !just do them all
          endif
          !next line actually calls scoring function now that matches are
          !all generated. no global variables used anymore.
          call calc_score_mol(dock_status, setstart, setend, db2lig, options0, ligscore, &
              ligscoreeach, grids0, vdwmap0, phimap0, recdes0, ligdes0, gist0, solvmap0, &
              rec_des_r0, matchtable%matches(match_index), allminlimits, allmaxlimits, sra, srb, &
              MAXOR, db2lig%total_confs, db2lig%total_sets, db2lig%total_atoms, &
              db2lig%total_coords, MAXTYV)
          call get_time(time2)
          telaps = time2 - time1
          if (dock_status .eq. NOMATCH) then
            write(OUTDOCK, outdockerr) molct, db2lig%refcod, &
                matchtable%matches(match_index)%nmatch, ligscore%numscored, telaps, 'no_match'
            if ((options0%minimize .eq. 1) .and. (options0%output_premin .eq. 1)) then
              write(OUTDOCK_premin, outdockerr) molct, db2lig%refcod, &
                  matchtable%matches(match_index)%nmatch, ligscore%numscored, telaps, 'no_match'
            endif
            cycle !next ligand
          endif
!    --if no good poses of this ligand are found goto the next ligand --
          if (dock_status .eq. OUTSIDEGRIDS) then
            write(OUTDOCK, outdockerr) molct, db2lig%refcod, &
                matchtable%matches(match_index)%nmatch, ligscore%numscored, telaps, 'outside_grids'
            if ((options0%minimize .eq. 1) .and. (options0%output_premin .eq. 1)) then
              write(OUTDOCK_premin, outdockerr) molct, db2lig%refcod, &
                  matchtable%matches(match_index)%nmatch, ligscore%numscored, telaps, &
                  'outside_grids'
            endif
            cycle !next ligand
          else if (dock_status .eq. BUMPED) then
            write(OUTDOCK, outdockerr) molct, db2lig%refcod, &
                matchtable%matches(match_index)%nmatch, ligscore%numscored, telaps, 'bump'
            if ((options0%minimize .eq. 1) .and. (options0%output_premin .eq. 1)) then
              write(OUTDOCK_premin, outdockerr) molct, db2lig%refcod, &
                  matchtable%matches(match_index)%nmatch, ligscore%numscored, telaps, 'bump'
            endif
            cycle !next ligand
          else if (dock_status .eq. CLASHES) then
            write(OUTDOCK, outdockerr) molct, db2lig%refcod, &
                matchtable%matches(match_index)%nmatch, ligscore%numscored, telaps, 'clashes'
            if ((options0%minimize .eq. 1) .and. (options0%output_premin .eq. 1)) then
              write(OUTDOCK_premin, outdockerr) molct, db2lig%refcod, &
                  matchtable%matches(match_index)%nmatch, ligscore%numscored, telaps, 'clashes'
            endif
            cycle !next ligand
          else if (dock_status .eq. NOTCHECKED) then
            write(OUTDOCK, outdockerr) molct, db2lig%refcod, &
                matchtable%matches(match_index)%nmatch, ligscore%numscored, telaps, &
                'clashes/notchecked'
            if ((options0%minimize .eq. 1) .and. (options0%output_premin .eq. 1)) then
              write(OUTDOCK_premin, outdockerr) molct, db2lig%refcod, &
                  matchtable%matches(match_index)%nmatch, ligscore%numscored, telaps, &
                  'clashes/notchecked'
            endif
            cycle !next ligand
          else if (dock_status .ne. ALLOKAY .or. ligscore%savedcount == 0 ) then
            write(OUTDOCK, outdockerr) molct, db2lig%refcod, &
                matchtable%matches(match_index)%nmatch, ligscore%numscored, telaps, &
                'No viable poses.  Grids might be too small.  '
            if ((options0%minimize .eq. 1) .and. (options0%output_premin .eq. 1)) then
              write(OUTDOCK_premin, outdockerr) molct, db2lig%refcod, &
                  matchtable%matches(match_index)%nmatch, ligscore%numscored, telaps, &
                  'No viable poses.  Grids might be too small.  '
            endif
            cycle !next ligand
          endif

          if (dock_status .eq. ALLOKAY) then
            if ((options0%minimize .ne. 1) .and. options0%mol2_minimizer .ne. 1) then
               do tempsave = 1, ligscore%savedcount
                write(OUTDOCK, outdockline) molct, db2lig%refcod, ligscore%pose_reccode(tempsave), &
                    matchtable%matches(match_index)%nmatch, ligscore%numscored, telaps, &
                    db2lig%total_heavy_atoms, ligscore%setsave(tempsave), &
                    ligscore%orientsave(tempsave), tempsave, cloudcount, &
                    ligscore%pose_es(tempsave), ligscore%pose_gi(tempsave), &
                    ligscore%pose_vs(tempsave), ligscore%pose_ps(tempsave), &
                    ligscore%pose_as(tempsave), ligscore%pose_is(tempsave), &
                    ligscore%pose_rs(tempsave), ligscore%pose_rd(tempsave), &
                    ligscore%pose_hs(tempsave), ligscore%pose_score(tempsave)
               enddo
            !run minimizer on topX scoring poses
            else if ( options0%minimize .eq. 1) then
              !output the scores and poses before running the minimizer
              if ( options0%output_premin .eq. 1) then
               !output scores first
                do tempsave = 1, ligscore%savedcount
                 write(OUTDOCK_premin, outdockline) molct, db2lig%refcod, &
                     ligscore%pose_reccode(tempsave), matchtable%matches(match_index)%nmatch, &
                     ligscore%numscored, telaps, db2lig%total_heavy_atoms, &
                     ligscore%setsave(tempsave), ligscore%orientsave(tempsave), tempsave, &
                     cloudcount, ligscore%pose_es(tempsave), ligscore%pose_gi(tempsave), &
                     ligscore%pose_vs(tempsave), ligscore%pose_ps(tempsave), &
                     ligscore%pose_as(tempsave), ligscore%pose_is(tempsave), &
                     ligscore%pose_rs(tempsave), ligscore%pose_rd(tempsave), &
                     ligscore%pose_hs(tempsave), ligscore%pose_score(tempsave)
                enddo
               !output poses second
                do outcount = 1, ligscore%savedcount
                  if (ligscore%pose_score(outcount) &
                      .lt. options0%save_limit .and. ligscore%pose_score(outcount) &
                      .lt. options0%bmptotal .and. outcount .le. options0%nwrite) then
                    call mol2write(options0, db2lig, ligscore, matchtable%matches(match_index), &
                        molct, cloudcount, MAXOR, fdmol_premin, outcount, outcount, atomscore, &
                        grids0, vdwmap0, phimap0, recdes0, ligdes0, gist0, solvmap0, rec_des_r0, &
                        sra, srb, maxtyv, allminlimits, allmaxlimits, time1, total_iter)
                    final_iter = final_iter + total_iter
                  endif
                enddo
              endif
              !initiate a new match object and a new ligscore object
              match_mini%nmatch = matchtable%matches(match_index)%nmatch
              call allocate_match(match_mini, ligscore%savedcount, OUTDOCK)
              call allocate_ligscore(ligscore_mini, ligscore%savedcount, OUTDOCK)
              ligscore_mini%numscored = ligscore%numscored
              ligscore_mini%savedcount = 0
              do tempmini = 1, ligscore%savedcount
                call run_minimizer(options0, db2lig, ligscore, ligscore_mini, &
                    matchtable%matches(match_index), match_mini, molct, cloudcount, MAXOR, fdmol, &
                    tempmini, tempmini, atomscore, grids0, vdwmap0, phimap0, recdes0, ligdes0, &
                    gist0, solvmap0, rec_des_r0, sra, srb, maxtyv, allminlimits, allmaxlimits, &
                    time1, total_iter)
                final_iter = final_iter + total_iter
              enddo
              ! write the results to OUTDOCK
              do tempmini = 1, ligscore_mini%savedcount
                ! get the original rank info
                temp_ori = ligscore_mini%orientsave(tempmini)
                write(OUTDOCK, outdockline) molct, db2lig%refcod, &
                    ligscore_mini%pose_reccode(tempmini), match_mini%nmatch, &
                    ligscore_mini%numscored, telaps, db2lig%total_heavy_atoms, &
                    ligscore_mini%setsave(tempmini), ligscore%orientsave(temp_ori), tempmini, &
                    temp_ori, ligscore_mini%pose_es(tempmini), ligscore_mini%pose_gi(tempmini), &
                    ligscore_mini%pose_vs(tempmini), ligscore_mini%pose_ps(tempmini), &
                    ligscore_mini%pose_as(tempmini), ligscore_mini%pose_is(tempmini), &
                    ligscore_mini%pose_rs(tempmini), ligscore_mini%pose_rd(tempmini), &
                    ligscore_mini%pose_hs(tempmini), ligscore_mini%pose_score(tempmini)
              enddo
            end if
            if (options0%minimize .ne. 1) then
              do outcount = 1, ligscore%savedcount
                if (ligscore%pose_score(outcount) &
                    .lt. options0%save_limit .and. ligscore%pose_score(outcount) &
                    .lt. options0%bmptotal .and. outcount .le. options0%nwrite) then
                  call mol2write(options0, db2lig, ligscore, matchtable%matches(match_index), &
                      molct, cloudcount, MAXOR, fdmol, outcount, outcount, atomscore, grids0, &
                      vdwmap0, phimap0, recdes0, ligdes0, gist0, solvmap0, rec_des_r0, sra, srb, &
                      maxtyv, allminlimits, allmaxlimits, time1, total_iter)
                  final_iter = final_iter + total_iter
                endif
              enddo
              temprank = ligscore%savedcount + 1 !start here
            else
              do outcount = 1, ligscore_mini%savedcount
                if (ligscore_mini%pose_score(outcount) &
                    .lt. options0%save_limit .and. ligscore_mini%pose_score(outcount) &
                    .lt. options0%bmptotal .and. outcount .le. options0%nwrite) then
                  call mol2write(options0, db2lig, ligscore_mini, match_mini, molct, cloudcount, &
                      MAXOR, fdmol, outcount, outcount, atomscore, grids0, vdwmap0, phimap0, &
                      recdes0, ligdes0, gist0, solvmap0, rec_des_r0, sra, srb, maxtyv, &
                      allminlimits, allmaxlimits, time1, total_iter)
                  final_iter = final_iter + total_iter
                endif
              enddo
              temprank = ligscore_mini%savedcount + 1 !start here
            endif
            if (options0%flexible_receptor .and. options0%score_each_flex) then
              !write out to outdock again and mol2write
              do tempsave = 1, grids0%total_combinations !each receptor combo
                if (ligscoreeach%good_pose(tempsave)) then !if good pose
                  temprank = temprank + 1 !advance this counter
                  write(OUTDOCK, outdockline) molct, db2lig%refcod, &
                      ligscoreeach%pose_reccode(tempsave), matchtable%matches(match_index)%nmatch, &
                      ligscore%numscored, telaps, db2lig%total_heavy_atoms, &
                      ligscoreeach%setsave(tempsave), ligscoreeach%orientsave(tempsave), temprank, &
                      cloudcount, ligscoreeach%pose_es(tempsave), ligscoreeach%pose_gi(tempsave), &
                      ligscoreeach%pose_vs(tempsave), ligscoreeach%pose_ps(tempsave), &
                      ligscoreeach%pose_as(tempsave), ligscoreeach%pose_is(tempsave), &
                      ligscoreeach%pose_rs(tempsave), ligscoreeach%pose_rd(tempsave), &
                      ligscoreeach%pose_hs(tempsave), ligscoreeach%pose_score(tempsave)
                  if (ligscoreeach%pose_score(tempsave) &
                      .lt. options0%save_limit .and. ligscoreeach%pose_score(tempsave) &
                      .lt. options0%bmptotal) then
                    call mol2write(options0, db2lig, ligscoreeach, &
                        matchtable%matches(match_index), molct, cloudcount, MAXOR, fdmol, &
                        tempsave, temprank, atomscore, grids0, vdwmap0, phimap0, recdes0, ligdes0, &
                        gist0,solvmap0, rec_des_r0, sra, srb, maxtyv, allminlimits, allmaxlimits, &
                        time1, total_iter)
                    final_iter = final_iter + total_iter
                  endif
                endif
              enddo
            endif
          endif
        enddo !end of clouds loop
!       flush buffer to OUTDOCK so user can see progress 
        if (mod(molct, flush_int) .eq. 0) then
          call doflush(OUTDOCK)
          if ((options0%minimize .eq. 1) .and. (options0%output_premin .eq. 1)) then
            call doflush(OUTDOCK_premin)
          endif
        endif
      enddo
      if (iend) then
        ! for SDI runs, 'End of file encountered' is already printed by ligread2; YWu 2026.04.07
        if (.not. options0%sdi) then
          write(OUTDOCK, '(a)') ''
          write(OUTDOCK, '(a)') 'End of file encountered'
        endif
        write(OUTDOCK, '(a)')          ''
        write(OUTDOCK, '(a)')          '======================================================'
        !endif
        write(OUTDOCK, '(a,t42,i12)') 'Total minimization steps =',          final_iter
        write(OUTDOCK, '(a,t42,i12)') 'Total number of hierarchies:',         (num_hier-1) ! added one to many
        write(OUTDOCK, '(a,t42,i12)') 'Total number of orients (matches):',   tot_match
        write(OUTDOCK, '(a,t42,i12)') 'Total number of conformations (sets):', tot_sets
        write(OUTDOCK, '(a,t42,i12)') 'Total number of nodes (confs):',        tot_nodes
        write(OUTDOCK, '(a,t42,i12)') 'Total number of complexes:',            tot_complex
      endif
      call gzclose(fdmol, istat) !close ligand output file
      if ((options0%minimize .eq. 1) .and. (options0%output_premin .eq. 1)) then
        call gzclose(fdmol_premin, istat_premin) !close premin ligand output file
      endif
      return
      end subroutine run_score_only_search

      end module score_only_search

!---------------------------------------------------------------------
!
!       Copyright (C) 2001 David M. Lorber and Brian K. Shoichet
!              Northwestern University Medical School
!                         All Rights Reserved.
!----------------------------------------------------------------------
!
!-----------------------------------------------------------------------
!
!       Copyright (C) 1991 Regents of the University of California
!                         All Rights Reserved.
!
