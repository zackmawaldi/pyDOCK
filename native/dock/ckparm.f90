!----------------------------------------------------------------------
!
!     check for missing parameters
!     check for incorrect parameters
!     check for parameter compatibility

      subroutine ckparm(OUTDOCK, phimap0, recdes0, ligdes0, gist0, options0, vdwmap0, rec_des_r0, &
          MAXOR, MAXCTR, errflg)

      use errorformats
      use phimaptype
      use gisttype
      use optionstype
      use vdwmaptype
      use spheres

      implicit none

! outdock file specifier, so data can be written out if there are problems
      integer, intent(in) :: OUTDOCK
! these are user-defined types that contain information about grids (usually)
      type(phimap), intent(inout) :: phimap0, recdes0, ligdes0
      type(gistparm), intent(inout) :: gist0, rec_des_r0
      type(options), intent(inout) :: options0
      type(vdwmap), intent(inout) :: vdwmap0
      integer, intent(in) :: MAXOR, MAXCTR
      logical, intent(inout) :: errflg !is there a problem?

      character (len=20) solvtype
      integer which_grid !which flexible receptor grid in examination
      character (len=50) rank_desc !human-readable description of rank_by_energy, YWu 2026.04.06

      if (options0%ldesolv .eq. 1) then
         solvtype = 'full'
      else if (options0%ldesolv .eq. 2) then
         solvtype = 'context-dependent'
      else
         solvtype = 'no'
      endif

      write(OUTDOCK, '(3a)') 'Solvation type           : ', trim(solvtype), ' ligand desolvation'

      if (options0%use_gist) then
        write(OUTDOCK,'(a)') 'GIST scoring             : used (db2 confs sorted by gist)'
      else
        write(OUTDOCK,'(a)') 'GIST scoring             : not used (db2 confs not sorted)'
      endif

      write(OUTDOCK,'(a)') 'Ligand recombination     : no mix-n-match'
      if (options0%check_clash .eqv. .true.) then
        write(OUTDOCK,'(a)') 'Internal dist. clashes   : checked'
      else
        write(OUTDOCK,'(a)') 'Internal dist. clashes   : not checked'
      endif
      if (options0%do_premax .eqv. .true.) then
        write(OUTDOCK,'(a)') 'Premax scoring           : used (experimental)'
      else
        write(OUTDOCK,'(a)') 'Premax scoring           : not used'
      endif
      if (options0%do_clusters .eqv. .true.) then
        write(OUTDOCK,'(a)') 'Cluster/match sph scoring: used'
      else
        write(OUTDOCK,'(a)') 'Cluster/match sph scoring: not used'
      endif
      if (options0%astar .eqv. .true.) then
        write(OUTDOCK,'(a)') 'Search method            : a* (best rigid first, experimental)'
      else
        write(OUTDOCK,'(a)') 'Search method            : normal (no a* search)'
      endif

      if (options0%dislim .lt. 0.0) then !distance tolerance cannot be less than 0
        options0%dislim = 0.05
      endif
      if (options0%maxnodes .lt. 3) then
        options0%maxnodes = 3 !maxnodes must be at least 3
      endif
      if (options0%minnodes .lt. 3) then
        options0%minnodes = 3 !minnodes must be at least 3
      endif
      if (options0%minnodes .gt. options0%maxnodes) then
        options0%minnodes = options0%maxnodes !minnodes cannot be greater than maxnodes
      endif
      write(OUTDOCK, 14) options0%dislim, options0%maxnodes, options0%minnodes
14 format('Distance tolerance       : dislim=', f7.4, '  maxnodes=', i4, '  minnodes=', i4)
      if (options0%maxnodes .gt. maxctr) then
        write(OUTDOCK, HALT1) 'maxnodes higher than maximum allowed.'
        write(OUTDOCK, HALT3) '  Recompile with maxctr >', options0%maxnodes
        write(OUTDOCK, HALT0)
        stop
      endif
      write(OUTDOCK, 23) options0%match_method
23 format('Matching method          : ', i2)
      if (options0%match_method .eq. 2) then
        if (options0%matchgoal .gt. MAXOR) then
          write(OUTDOCK, HALT1) 'matchgoal higher than MAXOR.'
          write(OUTDOCK, HALT3) '  Recompile with MAXOR >', options0%matchgoal
          write(OUTDOCK, HALT0)
          stop
        endif
        write(OUTDOCK, 24) options0%disstep, options0%dismax, options0%matchgoal
24   format('Distance step            : disstep=', f7.4, '  dismax=', f7.4, '  matchgoal=', i8)
        write(OUTDOCK, 25) options0%timeout
25   format('Timeout                  : ', f8.2, ' s')
      endif

      if (options0%clufil(1:1) .eq. char(0)) then
        errflg = .true.
        write(OUTDOCK, HALT1) 'Receptor spheres: missing file name'
      else
        write(OUTDOCK,'(a,a)') 'Receptor spheres         : ', trim(options0%clufil)
      endif

      if (options0%ligfil(1:1) .eq. char(0)) then
        errflg = .true.
        write(OUTDOCK, HALT1) 'Input ligand: missing file name'
      else
        write(OUTDOCK,'(a,a)') 'Input ligand: ', trim(options0%ligfil)
      endif

      if (options0%outfil(1:1) .eq. char(0)) then
        errflg = .true.
        write(OUTDOCK, HALT1) 'missing ligand output file name'
      endif

      write(OUTDOCK, 26) phimap0%nsize
26 format('Grid size (DelPhi/Qnifft): ', i5)
      if (options0%receptor_desolv) then
        write(OUTDOCK, '(a,i5)') 'Receptor desolvation     : used  gridsize=', recdes0%nsize
        if (options0%recdes_valence_penalty) then
          write(OUTDOCK, '(a)') 'Recdes valence penalty   : used'
        else
          write(OUTDOCK, '(a)') 'Recdes valence penalty   : NOT used'
        endif
      else
        write(OUTDOCK, '(a)') 'Receptor desolvation     : not used'
      endif

      if (options0%vdwfil(1:1) .eq. char(0)) then
        errflg = .true.
        write(OUTDOCK, HALT1) 'vdW parms:  missing file name'
      else
        write(OUTDOCK,'(a,a)') 'VdW parameters           : ', trim(options0%vdwfil)
      endif

      write(OUTDOCK, 19) options0%bmpvdw
      write(OUTDOCK, 20) options0%bmpvdwrigid
      write(OUTDOCK, 21) options0%bmptotal
19 format('Max VdW (flexible group) : ', f6.1)
20 format('Max VdW (rigid component): ', f6.1)
21 format('Max total energy (output): ', f6.1)
      if (options0%natmin .le. 0) then
        options0%natmin = 1 !atom minimum must be 1
      endif
      if (options0%natmax .le. 0) then
        options0%natmax = 80 !atom maximum can't be less than 0
      endif
      if (options0%natmax .gt. maxpts) then
        write(OUTDOCK, WARNING0) 'natmax cannot be greater than maxpts'
        write(OUTDOCK, WARNING2) '   resetting natmax to equal maxpts: ', maxpts
        options0%natmax = maxpts
      endif
      write(OUTDOCK, 22) options0%natmin, options0%natmax
22 format('Atom count range         : natmin=', i5, '  natmax=', i5)

      if (options0%nsav .lt. 0) then
        options0%nsav = 1 !must save at least one pose per molecule
      endif

      ! validate rank_by_energy; revert to 'total' if unrecognized, YWu 2026.04.06
      if (options0%rank_by_energy .ne. 'total'                .and. &
          options0%rank_by_energy .ne. 'vdw'                  .and. &
          options0%rank_by_energy .ne. 'electrostatic'                   .and. &
          options0%rank_by_energy .ne. 'gist'                 .and. &
          options0%rank_by_energy .ne. 'polar_desolv'                   .and. &
          options0%rank_by_energy .ne. 'apolar_desolv'                   .and. &
          options0%rank_by_energy .ne. 'ligand_total_desolv' .and. &
          options0%rank_by_energy .ne. 'total_with_strain'   .and. &
          options0%rank_by_energy .ne. 'total_with_vdw'      .and. &
          options0%rank_by_energy .ne. 'total_with_strain_vdw') then
        write(OUTDOCK, '(a)')  ''
        write(OUTDOCK, '(a)')  '======================================================'
        write(OUTDOCK, '(3a)') 'WARNING: unrecognized rank_by_energy value: "', &
            trim(options0%rank_by_energy), '" -- reverting to total'
        write(OUTDOCK, '(a)')  '======================================================'
        write(OUTDOCK, '(a)')  ''
        options0%rank_by_energy = 'total'
      endif

      ! build a human-readable description for the selected energy term, YWu 2026.04.06
      if (options0%rank_by_energy .eq. 'vdw') then
        rank_desc = 'van der Waals (vdw)'
      else if (options0%rank_by_energy .eq. 'electrostatic') then
        rank_desc = 'electrostatic (es)'
      else if (options0%rank_by_energy .eq. 'gist') then
        rank_desc = 'GIST solvation (gist)'
      else if (options0%rank_by_energy .eq. 'polar_desolv') then
        rank_desc = 'polar desolvation (polar_desolv)'
      else if (options0%rank_by_energy .eq. 'apolar_desolv') then
        rank_desc = 'apolar desolvation (apolar_desolv)'
      else if (options0%rank_by_energy .eq. 'ligand_total_desolv') then
        rank_desc = 'polar+apolar desolv - vdw_unbound (ligand_total_desolv)'
      ! derived composite terms, YWu 2026.04.06
      else if (options0%rank_by_energy .eq. 'total_with_strain') then
        rank_desc = 'total + strain (total_with_strain)'
      else if (options0%rank_by_energy .eq. 'total_with_vdw') then
        rank_desc = 'total - vdw_unbound (total_with_vdw)'
      else if (options0%rank_by_energy .eq. 'total_with_strain_vdw') then
        rank_desc = 'total+strain-vdw_unbound (total_with_strain_vdw)'
      else
        rank_desc = 'total energy -- sum of all active terms (total)'
      endif

      ! print the ranking energy banner to OUTDOCK, YWu 2026.04.06
      write(OUTDOCK, '(a)')  ''
      write(OUTDOCK, '(a)')  '======================================================'
      write(OUTDOCK, 27) options0%nsav
27 format('Number of poses saved during processing   = ', i5)
      write(OUTDOCK, 28) options0%nwrite
28 format('Number of poses written    = ', i5)
      write(OUTDOCK, '(2a)') 'Pose ranking energy term : ', trim(rank_desc)
      write(OUTDOCK, '(a)')  'Poses are sorted in ascending order by this term.'
      write(OUTDOCK, '(a)')  'All component scores are still written to output.'
      write(OUTDOCK, '(2a)') 'Output file              : ', trim(options0%outfil)//'mol2.gz'
      if ((options0%minimize .eq. 1) .and. (options0%output_premin .eq. 1)) then
        write(OUTDOCK, '(2a)') 'Output file (premin)     : ', trim(options0%outfil)//'premin.mol2.gz'
      endif
      write(OUTDOCK, '(a)')  '======================================================'
      write(OUTDOCK, '(a)')  ''
      write(OUTDOCK, 29) options0%input_flush_int
29 format('OUTDOCK flush interval   : every ', i5, ' lines')
      ! log open/close messages for each db2 file when using SDI, YWu 2026.04.07
      if (options0%print_ligand_source_file) then
        write(OUTDOCK,'(a)') 'Ligand source file log   : yes'
      else
        write(OUTDOCK,'(a)') 'Ligand source file log   : no'
      endif

      write(OUTDOCK,'(a)') 'Hydrogens                : always written out'
      write(OUTDOCK,'(a)') 'Interpolation            : trilinear (always)'

      if (options0%vscale .ne. 1.0) then
        write(OUTDOCK, '(a,f7.4)') 'VdW scale factor         : ', options0%vscale
      endif
      if (options0%escale .ne. 1.0) then
        write(OUTDOCK, '(a,f7.4)') 'Electrostatic scale      : ', options0%escale
      endif
      if (options0%rec_des_scale .ne. 1.0) then
        write(OUTDOCK, '(a,f7.4)') 'Rec. desolv. scale       : ', options0%rec_des_scale
      endif
      if (options0%gistscale .ne. 1.0) then
        write(OUTDOCK, '(a,f7.4)') 'GIST scale factor        : ', options0%gistscale
      endif
      if (options0%gistvolume .eq. 0.0) then !use dx file information to calculate volume
        write(OUTDOCK, '(a)') 'GIST voxel volume        : auto (calculated from dx file)'
      else if (options0%gistvolume .gt. 0.0) then
        write(OUTDOCK, '(a,f7.4)') 'GIST voxel volume        : ', options0%gistvolume
      else
        errflg = .true.
        write(OUTDOCK, HALT1) 'gist-voxel volume is not resonable.'
      endif

      if (options0%minimize .gt. 0) then
           write(OUTDOCK, '(a10,i10)') "min seed = ", options0%iseed
      endif

!     we should fix this so that it works with min.
      if ((options0%minimize .gt. 0) .and. options0%gistflag(1)) then
          write(OUTDOCK, *) 'Error: gist does not work with minimization currently.'
          write(OUTDOCK, *) 'either turn off minimization or use blurry gist.'
          errflg = .true.
      endif

!     minimization does not work with covalent docking
      if ((options0%minimize .gt. 0) .and. options0%dockovalent) then
          write(OUTDOCK, *) 'Error: covalent does not work with minimization currently.'
          write(OUTDOCK, *) 'Turn off minimization for covalent docking.'
          errflg = .true.
      endif

      if (options0%mc_minimize .gt. 0) then
         write(OUTDOCK, '(a10,i10)') "min_seed = ", options0%mc_iseed
      endif

!     gist also does not work with covalent docking
      if ((options0%dockovalent) .and. options0%gistflag(1)) then
          write(OUTDOCK, *) 'Error: gist does not work with covalent dock currently.'
          write(OUTDOCK, *) 'turn off gist for covalent docking.'
          errflg = .true.
      endif

      if (options0%solvscale .ne. 1.0) then
        write(OUTDOCK, '(a,f7.4)') 'Ligand desolv. scale     : ', options0%solvscale
      endif
      if (options0%iscale .ne. 1.0) then
        write(OUTDOCK, '(a,f7.4)') 'Ligand internal E scale  : ', options0%iscale
      endif

      do which_grid = 1, options0%total_receptors
        write(OUTDOCK, '(a,i2)') 'Receptor group           : ', which_grid
        if (options0%ldesolv .eq. 2) then
          if (options0%solvnames(which_grid)(1:1) .eq. char(0)) then
            errflg = .true.
            write(OUTDOCK, HALT1) 'Desolvation grid: missing file name'
          else
            write(OUTDOCK,'(a,a)') 'Desolvation grid         : ', trim(options0%solvnames(which_grid))
          endif
          options0%hsolflag = .false. !by default, only use one grid for solvation
          if ((options0%hsolvnames(which_grid)(1:1) .ne. char(0)) &
              .and. (options0%hsolvnames(which_grid)(1:1) .ne. ' ')) then !som
            options0%hsolflag = .true.
            write(OUTDOCK,'(a,a)') 'H desolvation grid       : ', &
                trim(options0%hsolvnames(which_grid))
          endif
        else if (options0%ldesolv .eq. 3) then !use qnifft grids
          write(OUTDOCK, '(a,i5)') 'Ligand desolv. grid size : ', ligdes0%nsize
          if (options0%solvnames(which_grid)(1:1) .eq. char(0)) then
            write(OUTDOCK, WARNING0) 'must specify a DelPhi map for ligdes option 3'
            stop
          else
            write(OUTDOCK,'(a,a)') 'Ligand desolv. grid      : ', trim(options0%solvnames(which_grid))
          endif
          options0%hsolflag = .false. !qnifft approximation doesn't need 2 grids
        endif
        if (options0%phinames(which_grid)(1:1) .eq. char(0)) then
          write(OUTDOCK, WARNING0) 'must specify a DelPhi map'
          stop
        else
          write(OUTDOCK,'(a,a)') 'DelPhi grid              : ', trim(options0%phinames(which_grid))
        endif
        if (options0%rec_d_flag(which_grid)) then
          write(OUTDOCK,'(a,a)') 'Heavy rec. desolv. grid  : ', &
              trim(options0%recdesrnames(which_grid))
        else
          write(OUTDOCK,'(a)') 'Rec. desolvation         : not used'
        endif
        if (options0%hrec_d_flag(which_grid)) then
          write(OUTDOCK,'(a,a)') 'H rec. desolv. grid      : ', &
              trim(options0%hrecdesnames(which_grid))
        endif
        if (options0%gistnames(which_grid)(1:1) .eq. '0' .or. options0%gistnames(which_grid)(1:1) &
            .eq. ' ' .or. options0%gistnames(which_grid) == 'NONE') then
          options0%gistflag(which_grid) = .false.
          write(OUTDOCK,'(a)') 'GIST grid                : not used'
        else
          options0%gistflag(which_grid) = .true.
          write(OUTDOCK,'(a,a)') 'GIST grid                : ', trim(options0%gistnames(which_grid))
        endif
        if (options0%receptor_desolv) then
          write(OUTDOCK, '(a,a)') 'Rec. desolv. grid (alt)  : ', &
              trim(options0%recdesnames(which_grid))
        endif
        if (options0%bmpnames(which_grid)(1:1) .eq. char(0)) then
          errflg = .true.
          write(OUTDOCK, HALT1) 'bumpmap filename: missing'
        else
          write(OUTDOCK,'(a,a)') 'Bump map                 : ', trim(options0%bmpnames(which_grid))
        endif
        if (options0%vdwnames(which_grid)(1:1) .eq. char(0)) then
          errflg = .true.
          write(OUTDOCK, HALT1) 'vdw filename: missing'
        else
          write(OUTDOCK,'(a,a)') 'VdW grid                 : ', trim(options0%vdwnames(which_grid))
        endif
        write(OUTDOCK,'(a,f7.4)') 'Receptor energy          : ', options0%rec_energy(which_grid)
      enddo

      if (options0%score_each_flex) then
        write(OUTDOCK, '(a)') 'Flexible receptor scoring: best pose per combination saved'
      endif

      write(OUTDOCK, '(a,es12.4)') 'Score write cutoff       : ', options0%save_limit
      write(OUTDOCK, '(a)') '                           Poses scoring worse than this are not written.'
      write(OUTDOCK, '(a)') '                           Caution: intended for prospective use.'


      return
      END SUBROUTINE ckparm
!----------------------------------------------------------------------
!       Copyright (C) 2001 David M. Lorber and Brian K. Shoichet
!              Northwestern University Medical School
!                         All Rights Reserved.
!----------------------------------------------------------------------
!       Copyright (C) 1992 Regents of the University of California
!                      Brian K. Shoichet and I.D. Kuntz
!                         All Rights Reserved.
