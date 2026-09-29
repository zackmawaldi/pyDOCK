! this file holds the things necessary to write out a bunch of specific
! ligand poses. this is in combination with everything in molecule and hierarchy
! that is read in/set for each ligand. here we only need to save
! the coml, comr, rot matrix and set for each pose we want to output. 
! also save the overall energies of each type (v,e,p,a) (plus internal energy i
! and receptor energy r and receptor desolvation d)
!
! also contains 2 routines to save scores into ligscore type classes
      module ligscoretype

      implicit none

      type ligscoret
        ! whether or not this is good (only used in ligscoreeach incarnation)
        logical, dimension(:), allocatable :: good_pose
        integer, dimension(:), allocatable :: setsave !save the set
        integer, dimension(:), allocatable :: orientsave !save the orientation number
        ! save the flexible receptor combination number
        integer, dimension(:), allocatable :: flexnumsave
        real, dimension(:), allocatable :: pose_score !overall energy
        real, dimension(:), allocatable :: pose_vs !overall van der waals score
        real, dimension(:), allocatable :: pose_es !overall electrostatic score
        real, dimension(:), allocatable :: pose_gi !overall gist energy
        real, dimension(:), allocatable :: pose_ps !overall polar desolvation score
        real, dimension(:), allocatable :: pose_as !overall apolar desolvation score
        real, dimension(:), allocatable :: pose_is !internal energy of each saved pose
        real, dimension(:), allocatable :: pose_rs !receptor energy of each saved pose
        real, dimension(:), allocatable :: pose_ds !receptor desolvation energy of each saved pose
        real, dimension(:), allocatable :: pose_rd !overall rec_d score
        real, dimension(:), allocatable :: pose_hs !hydrophobic effect of receptor
        character (len=255), dimension(:), allocatable :: pose_reccode !
        integer :: savedcount !number saved so far
        integer :: numscored !how many ligand atoms were scored
        ! unbound vdw energy for this ligand (scalar, same for all poses).
        ! read from the 'V' line in the .db2 file via db2lig%vdw_unbound.
        ! used to compute total_with_vdw and total_with_strain_vdw rankings.
        ! YWu, 2026.04.06
        real :: vdw_unbound_lig
      end type ligscoret

      contains

!sets variable so that we know the score is bad for each one. don't write bad ones.
      subroutine reset_ligscore(ligsc)

      type(ligscoret), intent(inout) :: ligsc

      integer :: count

      do count = 1, size(ligsc%good_pose, 1)
        ligsc%good_pose(count) = .false.
      enddo
      return
      end subroutine reset_ligscore

!subroutine allocates the things declared here
      subroutine allocate_ligscore(ligsc, posestosave, OUTDOCK)

      type(ligscoret), intent(inout) :: ligsc
      integer, intent(in) :: posestosave
      integer, intent(in) :: OUTDOCK

      integer alloc_stat

      if (allocated(ligsc%good_pose)) then
        deallocate(ligsc%good_pose)
      endif
      if (allocated(ligsc%setsave)) then
        deallocate(ligsc%setsave)
      endif
      if (allocated(ligsc%orientsave)) then
        deallocate(ligsc%orientsave)
      endif
      if (allocated(ligsc%flexnumsave)) then
        deallocate(ligsc%flexnumsave)
      endif
      if (allocated(ligsc%pose_score)) then
        deallocate(ligsc%pose_score)
      endif
      if (allocated(ligsc%pose_vs)) then
        deallocate(ligsc%pose_vs)
      endif
      if (allocated(ligsc%pose_es)) then
        deallocate(ligsc%pose_es)
      endif
      if (allocated(ligsc%pose_gi)) then
        deallocate(ligsc%pose_gi)
      endif
      if (allocated(ligsc%pose_as)) then
        deallocate(ligsc%pose_as)
      endif
      if (allocated(ligsc%pose_ps)) then
        deallocate(ligsc%pose_ps)
      endif
      if (allocated(ligsc%pose_is)) then
        deallocate(ligsc%pose_is)
      endif
      if (allocated(ligsc%pose_rs)) then
        deallocate(ligsc%pose_rs)
      endif
      if (allocated(ligsc%pose_ds)) then
        deallocate(ligsc%pose_ds)
      endif
      if (allocated(ligsc%pose_rd)) then
        deallocate(ligsc%pose_rd)
      endif
      if (allocated(ligsc%pose_hs)) then
        deallocate(ligsc%pose_hs)
      endif
      if (allocated(ligsc%pose_reccode)) then
        deallocate(ligsc%pose_reccode)
      endif
      allocate(ligsc%good_pose(posestosave), stat=alloc_stat)
      if (alloc_stat .ne. 0) then
        write(OUTDOCK, *) "ERROR ---> Failed to dynamically allocate good_pose"
        stop
      endif
      allocate(ligsc%setsave(posestosave), stat=alloc_stat)
      if (alloc_stat .ne. 0) then
        write(OUTDOCK, *) "ERROR ---> Failed to dynamically allocate setsave"
        stop
      endif
      allocate(ligsc%orientsave(posestosave), stat=alloc_stat)
      if (alloc_stat .ne. 0) then
        write(OUTDOCK, *) "ERROR ---> Failed to dynamically allocate orientsave"
        stop
      endif
      allocate(ligsc%flexnumsave(posestosave), stat=alloc_stat)
      if (alloc_stat .ne. 0) then
        write(OUTDOCK, *) "ERROR ---> Failed to dynamically allocate flexnumsave"
        stop
      endif
      allocate(ligsc%pose_score(posestosave), stat=alloc_stat)
      if (alloc_stat .ne. 0) then
        write(OUTDOCK, *) "ERROR ---> Failed to dynamically allocate pose_score"
        stop
      endif
      allocate(ligsc%pose_vs(posestosave), stat=alloc_stat)
      if (alloc_stat .ne. 0) then
        write(OUTDOCK, *) "ERROR ---> Failed to dynamically allocate pose_vs"
        stop
      endif
      allocate(ligsc%pose_es(posestosave), stat=alloc_stat)
      if (alloc_stat .ne. 0) then
        write(OUTDOCK, *) "ERROR ---> Failed to dynamically allocate pose_es"
        stop
      endif
      allocate(ligsc%pose_gi(posestosave), stat=alloc_stat)
      if (alloc_stat .ne. 0) then
        write(OUTDOCK, *) "ERROR ---> Failed to dynamically allocate pose_gi"
        stop
      endif
      allocate(ligsc%pose_as(posestosave), stat=alloc_stat)
      if (alloc_stat .ne. 0) then
        write(OUTDOCK, *) "ERROR ---> Failed to dynamically allocate pose_as"
        stop
      endif
      allocate(ligsc%pose_ps(posestosave), stat=alloc_stat)
      if (alloc_stat .ne. 0) then
        write(OUTDOCK, *) "ERROR ---> Failed to dynamically allocate pose_ps"
        stop
      endif
      allocate(ligsc%pose_is(posestosave), stat=alloc_stat)
      if (alloc_stat .ne. 0) then
        write(OUTDOCK, *) "ERROR ---> Failed to dynamically allocate pose_is"
        stop
      endif
      allocate(ligsc%pose_rs(posestosave), stat=alloc_stat)
      if (alloc_stat .ne. 0) then
        write(OUTDOCK, *) "ERROR ---> Failed to dynamically allocate pose_rs"
        stop
      endif
      allocate(ligsc%pose_ds(posestosave), stat=alloc_stat)
      if (alloc_stat .ne. 0) then
        write(OUTDOCK, *) "ERROR ---> Failed to dynamically allocate pose_ds"
        stop
      endif
      allocate(ligsc%pose_rd(posestosave), stat=alloc_stat)
      if (alloc_stat .ne. 0) then
        write(OUTDOCK, *) "ERROR ---> Failed to dynamically allocate pose_rd"
        stop
      endif
      allocate(ligsc%pose_hs(posestosave), stat=alloc_stat)
      if (alloc_stat .ne. 0) then
        write(OUTDOCK, *) "ERROR ---> Failed to dynamically allocate pose_hs"
        stop
      endif
      allocate(ligsc%pose_reccode(posestosave), stat=alloc_stat)
      if (alloc_stat .ne. 0) then
        write(OUTDOCK, *) "ERROR ---> Failed to dynamically allocate pose_reccode"
        stop
      endif

      return
      end subroutine allocate_ligscore

! insertion sort (by a user-selected energy term) a ligand into list of saved poses
      subroutine save_set_score(ligsc, currentmatch, setnum, thisvs, thises,thisgi, thisas, &
          thisps, thisis, thisrs, thisds, thisrd, thishs, thisscore, thisreccode, thisrecnum, &
          nsav,dockovalent,save_cov_coords,total_atoms, transfm_coords, rank_by_energy, &
          thisvdw_unbound)

      type(ligscoret), intent(inout) :: ligsc
      integer, intent(in) :: currentmatch !current orientation used to generate this score
      integer, intent(in) :: setnum !current set number used
      real, intent(in) :: thisvs, thises,thisgi, thisas, thisps, thisis, thisrs, thisds, thisrd, &
          thishs, thisscore !scores per set (whole position)
! how many poses to save max
      character (len=255), intent(in) :: thisreccode !code like 1.2.4
      integer, intent(in) :: thisrecnum !which combination this is (1-totalcombinations)
      integer, intent(in) :: nsav !max number to save, length of many arrays
      logical, intent(in) :: dockovalent !is this a covalent run
      real, dimension(:,:,:), intent(inout) :: save_cov_coords ! array o
      integer, intent(in) :: total_atoms !numer of atoms in this ligand for pose copying
      real, dimension(:,:), intent(in) :: transfm_coords !the current set pose coords
      ! which energy term to rank by: total, vdw, electrostatic, gist, polar_desolv,
      ! apolar_desolv, ligand_total_desolv, total_with_strain, total_with_vdw,
      ! total_with_strain_vdw
      ! (is/rs excluded -- strain is per-set constant; YWu 2026.04.06)
      ! (ds/rd/hs excluded -- receptor terms not used for ranking; YWu 2026.04.06)
      ! default 'total' is backward compatible
      character (len=25), intent(in) :: rank_by_energy
      ! unbound vdw energy of this ligand (from db2lig%vdw_unbound, 'V' line in .db2 file).
      ! used for ligand_total_desolv, total_with_vdw, and total_with_strain_vdw rankings.
      ! YWu, 2026.04.06
      real, intent(in) :: thisvdw_unbound

      integer place_to_save !where to insert
      integer tempcount !used to insertion sort
      character (len=255) :: reccodeinsert
      integer count,atcount !use as for loops indices
      integer rank_dbg !explicit rank counter used in debug top-10 loop; YWu 2026.04.06
      real :: rank_score !energy of the incoming pose used for ranking
      real :: rank_score_saved !energy of an already-saved pose used for comparison

      !savedcount is the number saved already. nsav is the array dimesions/size
      ! requested by the user
      ! thisscore, thises etc have data
      !figure out where this one goes
      reccodeinsert = adjustl(thisreccode) !adjustl is builtin function, removes whitespace at left
      place_to_save = 0

      ! -------------------------------------------------------------------
      ! STEP 1: select the scalar rank_score for the incoming pose.
      !   rank_score is the single value that drives the insertion sort.
      !   All other component scores are stored as-is regardless of this
      !   choice, so output data is never truncated.
      !   Valid rank_by_energy values and their source variables:
      !     'vdw'                   -> thisvs                              (van der Waals)
      !     'electrostatic'         -> thises                              (electrostatic)
      !     'gist'                  -> thisgi                              (GIST solvation)
      !     'polar_desolv'          -> thisps                              (polar desolvation)
      !     'apolar_desolv'         -> thisas                              (apolar desolvation)
      !     'ligand_total_desolv'   -> thisps + thisas - thisvdw_unbound
      !     'total_with_strain'     -> thisscore + thisis
      !     'total_with_vdw'        -> thisscore - thisvdw_unbound
      !     'total_with_strain_vdw' -> thisscore + thisis - thisvdw_unbound
      !     'total'                 -> thisscore                           (default)
      !   NOTE: 'is'/'rs' omitted -- strain is a per-set constant. YWu 2026.04.06
      !   NOTE: 'ds'/'rd'/'hs' omitted -- receptor terms not used for ranking. YWu 2026.04.06
      ! -------------------------------------------------------------------

      ! store the per-ligand unbound vdw scalar for use in get_rank_score_saved, YWu 2026.04.06
      ligsc%vdw_unbound_lig = thisvdw_unbound

      if (rank_by_energy .eq. 'vdw') then
        rank_score = thisvs
      else if (rank_by_energy .eq. 'electrostatic') then
        rank_score = thises
      else if (rank_by_energy .eq. 'gist') then
        rank_score = thisgi
      else if (rank_by_energy .eq. 'polar_desolv') then
        rank_score = thisps
      else if (rank_by_energy .eq. 'apolar_desolv') then
        rank_score = thisas
      else if (rank_by_energy .eq. 'ligand_total_desolv') then
        rank_score = thisps + thisas - thisvdw_unbound    ! polar + apolar desolv - vdw_unbound, YWu 2026.04.06
      else if (rank_by_energy .eq. 'total_with_strain') then
        rank_score = thisscore + thisis           ! total + internal/strain, YWu 2026.04.06
      else if (rank_by_energy .eq. 'total_with_vdw') then
        rank_score = thisscore - thisvdw_unbound  ! total minus unbound vdw correction, YWu 2026.04.06
      else if (rank_by_energy .eq. 'total_with_strain_vdw') then
        rank_score = thisscore + thisis - thisvdw_unbound ! total+strain-unbound, YWu 2026.04.06
      else
        rank_score = thisscore !default: total energy (backward compatible)
      endif

!     ---------------------------------------------------------------
!     DEBUG: print the energy term used for ranking and its value for
!            the incoming pose. Uncomment the block below to activate.
!            YWu, 2026.04.06
!     ---------------------------------------------------------------
!      write(6, '(a, a, a, f12.4, a, f12.4)') '[DEBUG save_set_score] ranking by: ', &
!          trim(rank_by_energy), '  rank_score = ', rank_score, &
!          '  vdw_unbound = ', thisvdw_unbound
!      write(6, '(a, i5, a, i5)') '[DEBUG save_set_score] match=', &
!          currentmatch, '  set=', setnum
!     ---------------------------------------------------------------

!     ---------------------------------------------------------------
!     DEBUG: verify ranking variation -- print rank_score alongside the
!            four key energy components that should vary across poses.
!            If rank_score does not change between poses, the chosen
!            rank_by_energy term may be a per-set/per-ligand constant.
!            Uncomment the block below to activate. YWu, 2026.04.06
!     ---------------------------------------------------------------
!      write(6, '(a)') '[DEBUG save_set_score] --- pose energy breakdown ---'
!      write(6, '(a, a, a, f12.4)') &
!          '[DEBUG save_set_score] rank_by_energy=', trim(rank_by_energy), &
!          '  rank_score=', rank_score
!      write(6, '(a, f12.4, a, f12.4, a, f12.4, a, f12.4)') &
!          '[DEBUG save_set_score] total=', thisscore, &
!          '  vdw=', thisvs, &
!          '  electrostatic=', thises, &
!          '  ligand_desolv(ps+as)=', thisps + thisas
!      write(6, '(a, i5, a, i5)') &
!          '[DEBUG save_set_score] match=', currentmatch, '  set=', setnum
!     ---------------------------------------------------------------

      ! -------------------------------------------------------------------
      ! STEP 2: insertion sort.
      !   The sorted list is stored in ascending order (best = lowest energy
      !   at index 1, worst at index savedcount).  place_to_save = 0 means
      !   the incoming pose is discarded (worse than all saved and list full).
      !
      !   Four outcomes:
      !   a) list is empty          -> always insert at position 1
      !   b) rank_score < worst     -> walk backward to find correct slot
      !   c) rank_score > worst but list not full -> append at the end
      !   d) rank_score >= worst and list full   -> discard (place_to_save=0)
      !   YWu, 2026.04.06
      ! -------------------------------------------------------------------
      if (ligsc%savedcount .eq. 0) then
        place_to_save = 1 !always save if nothing here yet (case a)
      else
        ! retrieve the rank score of the worst (last) saved pose for the
        ! initial boundary check
        call get_rank_score_saved(ligsc, rank_by_energy, ligsc%savedcount, rank_score_saved)

!       ---------------------------------------------------------------
!       DEBUG: print boundary comparison before the sort walk.
!              Uncomment to activate. YWu, 2026.04.06
!       ---------------------------------------------------------------
!        write(6, '(a, f12.4, a, f12.4, a, i5)') &
!            '[DEBUG save_set_score] rank_score=', rank_score, &
!            '  worst_saved=', rank_score_saved, &
!            '  savedcount=', ligsc%savedcount
!       ---------------------------------------------------------------

        if (rank_score .lt. rank_score_saved) then
          ! case b: better than worst -- walk backward to find exact slot
          place_to_save = ligsc%savedcount

          !count backwards to find where the energy is better
!         do while ((place_to_save .gt. 1) .and.
          do while (place_to_save .gt. 1)
            call get_rank_score_saved(ligsc, rank_by_energy, place_to_save-1, rank_score_saved)

!           -----------------------------------------------------------
!           DEBUG: trace each backward step of the sort walk.
!                  Uncomment to activate. YWu, 2026.04.06
!           -----------------------------------------------------------
!            write(6, '(a, i5, a, f12.4)') &
!                '[DEBUG save_set_score] walk step place_to_save=', &
!                place_to_save-1, '  score_at_slot=', rank_score_saved
!           -----------------------------------------------------------

            if (rank_score .ge. rank_score_saved) then
                 exit ! found the right slot -- stop walking
            endif
            place_to_save = place_to_save - 1
          enddo
        !put this next to the last saved one
        else if ((rank_score .gt. rank_score_saved) &
            .and. (ligsc%savedcount .lt. nsav)) then
          ! case c: worse than all saved but there is still room -- append
          place_to_save = ligsc%savedcount + 1
        ! else case d: pose is discarded, place_to_save remains 0
        endif
      endif

!     ---------------------------------------------------------------
!     DEBUG: print the final insertion decision.
!            place_to_save = 0 means the pose is discarded.
!            Uncomment to activate. YWu, 2026.04.06
!     ---------------------------------------------------------------
!      write(6, '(a, i5)') '[DEBUG save_set_score] place_to_save = ', &
!          place_to_save
      if (place_to_save .gt. 0) then !0 means don't save
        !move everything back one step
        tempcount = ligsc%savedcount + 1
        if (tempcount .gt. nsav) then
          tempcount = nsav !don't  write over end of array
        endif
        ligsc%savedcount = tempcount !adjust total number saved
        do while (tempcount .gt. place_to_save)
          ligsc%setsave(tempcount) = ligsc%setsave(tempcount - 1)
          ligsc%orientsave(tempcount) = ligsc%orientsave(tempcount - 1)
          ligsc%flexnumsave(tempcount) = ligsc%flexnumsave(tempcount - 1)
          ligsc%pose_score(tempcount) = ligsc%pose_score(tempcount - 1)
          ligsc%pose_vs(tempcount) = ligsc%pose_vs(tempcount - 1)
          ligsc%pose_es(tempcount) = ligsc%pose_es(tempcount - 1)
          ligsc%pose_gi(tempcount) = ligsc%pose_gi(tempcount - 1)
          ligsc%pose_ps(tempcount) = ligsc%pose_ps(tempcount - 1)
          ligsc%pose_as(tempcount) = ligsc%pose_as(tempcount - 1)
          ligsc%pose_is(tempcount) = ligsc%pose_is(tempcount - 1)
          ligsc%pose_rs(tempcount) = ligsc%pose_rs(tempcount - 1)
          ligsc%pose_ds(tempcount) = ligsc%pose_ds(tempcount - 1)
          ligsc%pose_rd(tempcount) = ligsc%pose_rd(tempcount - 1)
          ligsc%pose_hs(tempcount) = ligsc%pose_hs(tempcount - 1)
          ligsc%pose_reccode(tempcount) = ligsc%pose_reccode(tempcount - 1)
!          !if dockovalent also keep track of coords array saved for each pose
          if (dockovalent .eqv. .true.) then
             do count=1,3
                do atcount=1,total_atoms
                   save_cov_coords(tempcount,count,atcount) = save_cov_coords(tempcount-1,count, &
                       atcount)
                enddo
             enddo
          endif
          tempcount = tempcount - 1 !step backwards now, do it again (maybe)
        enddo
        !save the newest ligand data here
        ligsc%setsave(place_to_save) = setnum
        ligsc%orientsave(place_to_save) = currentmatch
        ligsc%flexnumsave(place_to_save) = thisrecnum
        ligsc%pose_score(place_to_save) = thisscore
        ligsc%pose_vs(place_to_save) = thisvs
        ligsc%pose_es(place_to_save) = thises
        ligsc%pose_gi(place_to_save) = thisgi
        ligsc%pose_ps(place_to_save) = thisps
        ligsc%pose_as(place_to_save) = thisas
        ligsc%pose_is(place_to_save) = thisis
        ligsc%pose_rs(place_to_save) = thisrs
        ligsc%pose_ds(place_to_save) = thisds
        ligsc%pose_rd(place_to_save) = thisrd
        ligsc%pose_hs(place_to_save) = thishs
        ligsc%pose_reccode(place_to_save) = reccodeinsert
        !if dockovalent also keep track of coords array saved for each pose
        if (dockovalent .eqv. .true.) then
           do atcount=1,total_atoms
              do count=1,3
                 save_cov_coords(place_to_save,count,atcount) = transfm_coords(count,atcount)
              enddo
           enddo
        endif

!       ---------------------------------------------------------------
!       DEBUG: once the saved list is full (savedcount == nsav), print
!              the final top-N ranked poses to verify sort order and that
!              energies vary across poses.  Printing only at this point
!              reduces output volume -- one block per ligand instead of
!              one block per insertion.
!              The insertion sort is ASCENDING: index 1 holds the best
!              pose (lowest/most-negative rank_score) and index savedcount
!              holds the worst.  Iterating count=1,2,... prints rank 1
!              (best) first. YWu, 2026.04.06
!       ---------------------------------------------------------------
!        if (ligsc%savedcount .eq. nsav) then
!          write(6, '(a, a, a, i5)') &
!              '[DEBUG save_set_score] --- final top poses (rank_by=', &
!              trim(rank_by_energy), ') savedcount=', ligsc%savedcount
!          write(6, '(a)') &
!              '[DEBUG save_set_score]  rank |  rank_score |     total   |' // &
!              '      vdw    |   electrost |  lig_desolv'
!          rank_dbg = 0
!          do count = 1, min(10, ligsc%savedcount)
!            rank_dbg = rank_dbg + 1
!            call get_rank_score_saved(ligsc, rank_by_energy, count, rank_score_saved)
!            write(6, '(a, i4, a, f11.4, a, f11.4, a, f11.4, a, f11.4, a, f11.4)') &
!                '[DEBUG save_set_score] ', rank_dbg, ' |', rank_score_saved, &
!                ' |', ligsc%pose_score(count), &
!                ' |', ligsc%pose_vs(count), &
!                ' |', ligsc%pose_es(count), &
!                ' |', ligsc%pose_ps(count) + ligsc%pose_as(count)
!          enddo
!        endif
!       ---------------------------------------------------------------

      endif
      return
      end subroutine save_set_score

! helper: retrieve the rank-key score from a saved pose at index idx
      subroutine get_rank_score_saved(ligsc, rank_by_energy, idx, score_out)

      type(ligscoret), intent(in) :: ligsc
      character (len=25), intent(in) :: rank_by_energy
      integer, intent(in) :: idx
      real, intent(out) :: score_out

      if (rank_by_energy .eq. 'vdw') then
        score_out = ligsc%pose_vs(idx)
      else if (rank_by_energy .eq. 'electrostatic') then
        score_out = ligsc%pose_es(idx)
      else if (rank_by_energy .eq. 'gist') then
        score_out = ligsc%pose_gi(idx)
      else if (rank_by_energy .eq. 'polar_desolv') then
        score_out = ligsc%pose_ps(idx)
      else if (rank_by_energy .eq. 'apolar_desolv') then
        score_out = ligsc%pose_as(idx)
      ! derived terms added by YWu, 2026.04.06
      else if (rank_by_energy .eq. 'ligand_total_desolv') then
        score_out = ligsc%pose_ps(idx) + ligsc%pose_as(idx) - ligsc%vdw_unbound_lig ! YWu 2026.04.06
      else if (rank_by_energy .eq. 'total_with_strain') then
        score_out = ligsc%pose_score(idx) + ligsc%pose_is(idx)
      else if (rank_by_energy .eq. 'total_with_vdw') then
        score_out = ligsc%pose_score(idx) - ligsc%vdw_unbound_lig
      else if (rank_by_energy .eq. 'total_with_strain_vdw') then
        score_out = ligsc%pose_score(idx) + ligsc%pose_is(idx) - ligsc%vdw_unbound_lig
      else
        score_out = ligsc%pose_score(idx) !default: total energy
      endif
      return
      end subroutine get_rank_score_saved

! save the best score for each combination of flexible receptor.
      subroutine save_set_score_each_flex(ligsceach, currentmatch, setnum, thisvs, thises, thisgi, &
          thisas, thisps, thisis, thisrs, thisds,thisrd, thishs, thisscore, thisreccode, &
          thisrecnum, rank_by_energy, thisvdw_unbound)

      type(ligscoret), intent(inout) :: ligsceach !where all scores are scored
      integer, intent(in) :: currentmatch !current orientation used to generate this score
      integer, intent(in) :: setnum !current set number used
      real, intent(in) :: thisvs, thises, thisgi, thisas, thisps, thisis, thisrs, thisds,thisrd, &
          thishs, thisscore !scores per set (whole position)
! how many poses to save max
      character (len=255), intent(in) :: thisreccode !code like 1.2.4
      integer, intent(in) :: thisrecnum !which combination this is (1-totalcombinations)
      ! which energy term to rank by: total, vdw, es, gist, ps, as,
      ! total_with_strain, total_with_vdw, total_with_strain_vdw
      ! (is/rs excluded -- strain is per-set constant; YWu 2026.04.06)
      ! (ds/rd/hs excluded -- receptor terms not used for ranking; YWu 2026.04.06)
      character (len=25), intent(in) :: rank_by_energy
      ! unbound vdw energy for this ligand (from db2lig%vdw_unbound), YWu 2026.04.06
      real, intent(in) :: thisvdw_unbound

      character (len=255) :: reccodeinsert !make sure code is correct si
      integer rank_dbg !explicit rank counter for debug; always 1 here since only best per flex is kept; YWu 2026.04.06
      real :: rank_score !energy of the incoming pose used for ranking
      real :: rank_score_saved !energy of the previously saved pose for comparison

      ! thisscore, thises etc have data
      reccodeinsert = adjustl(thisreccode) !adjustl is builtin function, removes whitespace at left

      ! -------------------------------------------------------------------
      ! STEP 1: select the scalar rank_score for the incoming pose using the
      !   same mapping as save_set_score (see that routine for the full table).
      !   Unlike save_set_score, this routine keeps only ONE best pose per
      !   flexible receptor combination (thisrecnum), so no sorted list is
      !   needed -- just a single better-than comparison.
      !   YWu, 2026.04.06
      ! -------------------------------------------------------------------

      ! store the per-ligand unbound vdw scalar for use in get_rank_score_saved, YWu 2026.04.06
      ligsceach%vdw_unbound_lig = thisvdw_unbound

      if (rank_by_energy .eq. 'vdw') then
        rank_score = thisvs
      else if (rank_by_energy .eq. 'electrostatic') then
        rank_score = thises
      else if (rank_by_energy .eq. 'gist') then
        rank_score = thisgi
      else if (rank_by_energy .eq. 'polar_desolv') then
        rank_score = thisps
      else if (rank_by_energy .eq. 'apolar_desolv') then
        rank_score = thisas
      ! derived terms added by YWu, 2026.04.06
      else if (rank_by_energy .eq. 'ligand_total_desolv') then
        rank_score = thisps + thisas - thisvdw_unbound    ! polar + apolar desolv - vdw_unbound, YWu 2026.04.06
      else if (rank_by_energy .eq. 'total_with_strain') then
        rank_score = thisscore + thisis
      else if (rank_by_energy .eq. 'total_with_vdw') then
        rank_score = thisscore - thisvdw_unbound
      else if (rank_by_energy .eq. 'total_with_strain_vdw') then
        rank_score = thisscore + thisis - thisvdw_unbound
      else
        rank_score = thisscore !default: total energy (backward compatible)
      endif

!     ---------------------------------------------------------------
!     DEBUG: print the energy term and value for the incoming pose.
!            Uncomment to activate. YWu, 2026.04.06
!     ---------------------------------------------------------------
!      write(6, '(a, a, a, f12.4, a, i5, a, f12.4)') &
!          '[DEBUG save_set_score_each_flex] ranking by: ', &
!          trim(rank_by_energy), '  rank_score=', rank_score, &
!          '  recnum=', thisrecnum, '  vdw_unbound=', thisvdw_unbound
!     ---------------------------------------------------------------

      ! -------------------------------------------------------------------
      ! STEP 2: compare against the previously saved best pose for this
      !   flexible receptor combination (thisrecnum).
      !   If this receptor combination has never been seen, force a save by
      !   setting rank_score_saved artificially higher than rank_score.
      !   YWu, 2026.04.06
      ! -------------------------------------------------------------------
      if (.not. ligsceach%good_pose(thisrecnum)) then
        rank_score_saved = rank_score + 1.0 !force save on first encounter
      else
        call get_rank_score_saved(ligsceach, rank_by_energy, thisrecnum, rank_score_saved)
      endif

!     ---------------------------------------------------------------
!     DEBUG: print the comparison result before deciding whether to save.
!            Uncomment to activate. YWu, 2026.04.06
!     ---------------------------------------------------------------
!      write(6, '(a, f12.4, a, f12.4, a, l1)') &
!          '[DEBUG save_set_score_each_flex] rank_score=', rank_score, &
!          '  prev_best=', rank_score_saved, &
!          '  will_save=', (rank_score .lt. rank_score_saved)
!     ---------------------------------------------------------------

      if (rank_score .lt. rank_score_saved) then
        !save the best ligand data for this receptor combination here
        rank_dbg = 1
        write(6, *) '[DEBUG rank_dbg each_flex] rank_dbg=', rank_dbg, &
            ' recnum=', thisrecnum, ' rank_score=', rank_score, ' total=', thisscore
        ligsceach%good_pose(thisrecnum) = .true.
        ligsceach%setsave(thisrecnum) = setnum
        ligsceach%orientsave(thisrecnum) = currentmatch
        ligsceach%flexnumsave(thisrecnum) = thisrecnum
        ligsceach%pose_score(thisrecnum) = thisscore
        ligsceach%pose_vs(thisrecnum) = thisvs
        ligsceach%pose_es(thisrecnum) = thises
        ligsceach%pose_gi(thisrecnum) = thisgi
        ligsceach%pose_ps(thisrecnum) = thisps
        ligsceach%pose_as(thisrecnum) = thisas
        ligsceach%pose_is(thisrecnum) = thisis
        ligsceach%pose_rs(thisrecnum) = thisrs
        ligsceach%pose_ds(thisrecnum) = thisds
        ligsceach%pose_rd(thisrecnum) = thisrd
        ligsceach%pose_hs(thisrecnum) = thishs
        ligsceach%pose_reccode(thisrecnum) = reccodeinsert
      endif
      return
      end subroutine save_set_score_each_flex

      end module ligscoretype

