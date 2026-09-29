!----------------------------------------------------------------------
!----------------------------------------------------------------------
! read procedure for ligand from mol2 for rescoring.  Trent E Balius 
! modifed the read procedure for new ligand database format db2 by rgc
!----------------------------------------------------------------------
!----------------------------------------------------------------------
      subroutine ligread_mol2(db2lig, options0, inputend, fdlig, fdsol, fdvdw)

      use db2type
      use optionstype
      use mol2formats
      use filenums
      use spheres
      use transfm_conf

      implicit none

      type(db2), intent(inout) :: db2lig
      type(options), intent(inout) :: options0
      logical, intent(inout) :: inputend !EOF indicator; 1 if EOF reached, returned to call
      integer (kind=8), intent(inout) :: fdlig, fdsol, fdvdw

      character (len=80) line !used to store one read line at a time
      character (len=78) temparbitrary !used to store arbitrary data temporarily
      integer inputstatus !used in gzread functions to get status of rea
      character control !first character used to control program flow
      integer lines_seen !records how many seen within this segment of the file
      logical read_okay !used to keep track of a good ligand read. read until
         !we find a good one or the file is empty
      logical  read_mole, read_atom, read_bond, read_stop !this is denote were in mol2 file we are
      integer lines_count, current, temp_childlen !used in group/conf trees
      integer data_count !used in group/conf trees
      integer temp_start, temp_end !used in reading in confs
      integer tempbond, tempatom, tempotheratom !for valency calculation
      integer molcount,atomcount, bondcount, tempint!,molnum
      character (len=16) molid,molnum
      character (len=20) temp,temp2


       lines_seen = 0
       line = '                   ' !placeholder that forces new line to always be read in
       read_okay      = .true.
       read_mole      = .false.
       read_stop      = .false.
       read_atom      = .false.
       read_bond      = .false.
       molcount       = 0
       atomcount      = 1
       bondcount      = 1

!     set some important values fro output in the header. 

       db2lig%refcod         = ""
       db2lig%protcod        = ""
       db2lig%smiles         = ""
       db2lig%molname        = ""
       options0%ligfil       = ""
       db2lig%total_charge   = 0.0
       db2lig%total_surfarea = 100
       db2lig%total_confs    = 1
       db2lig%total_sets     = 1
       db2lig%total_clusters = 1
       db2lig%total_heavy_atoms = 0


!     do while (read_okay)
        do while (.NOT.read_stop) !detects end of molecule
          !fdlig is always the ligand file, already opened for us already
          !gzread is used since files are always gzipped
          !any errors are indicated by inputstatus
          call gzread(fdlig, line, 80, inputstatus)
          if (inputstatus .le. 0) then !means the end of file has been reached
            inputend = .true.
            exit !break out of do loop
          endif


          if (line(1:1) .ne. " " .and. line(1:1) .ne. "@" .and. line(1:1) .ne. '#') then
            call doflush(OUTDOCK)
            cycle
          endif

          if (line(1:10) .eq. "##########") then
              if (read_bond) then ! if ## is incountered after bonds
                                  ! then exit the loop and return the
                                  ! molecule
                 ! break to loop 
                 read_stop = .true. !if the next mol is incountered then stop reading
              endif
              cycle
          else if (line(1:18) .eq. "@<TRIPOS>MOLECULE") then
              ! loop will terminate when the next molecule is reached. 
              molcount  = 0
              read_mole = .true.
              if (read_bond ) then
                  write (OUTDOCK,*) 'Error: mol2 must have "##########" Between molecules.'
              endif
              read_atom = .false.
              read_bond = .false.
          else if (line(1:13) .eq. "@<TRIPOS>ATOM") then
              atomcount = 1
              read_mole = .false.
              read_atom = .true.
              read_bond = .false.
              cycle !continue next line in file
          else if (line(1:13) .eq. "@<TRIPOS>BOND") then
              bondcount = 1
              read_mole = .false.
              read_bond = .true.
              read_atom = .false.
              cycle !continue to next line in file
          endif

          if (read_mole .and. molcount.eq.1) then !read in atom information
              read(line, MOL2MOLE1) molid, molnum
              db2lig%refcod = molid
              db2lig%protcod = molnum
          else if (read_mole .and. molcount.eq.2) then !read in number of atoms and bonds
              read(line, MOL2MOLE2) db2lig%total_atoms, db2lig%total_bonds, tempint,tempint,tempint
              db2lig%total_coords = db2lig%total_atoms * 3
!             rigid_heavy_count   = db2lig%total_atoms ! this might need to be changed 
              db2lig%mlines       = db2lig%total_atoms + db2lig%total_bonds !this need to be changed


              !want to dynamically allocate storage now
              call allocate_db2(db2lig, OUTDOCK, db2lig%total_sets, db2lig%total_coords, &
                  db2lig%total_atoms, db2lig%total_bonds, db2lig%total_confs, db2lig%mlines, &
                  db2lig%total_clusters, options0%dockovalent, options0%nsav)

              call read_vdw_file(db2lig,db2lig%total_atoms,fdvdw)
              call read_amsol_file(db2lig,db2lig%total_atoms,fdsol)
              tempatom = 1 ! vdwtype index starts at 1 not zero.
              ! calculate heavy atom count. 
              do while (tempatom .le. db2lig%total_atoms)
                if ((db2lig%atom_vdwtype(tempatom) .ne. 6) .and. (db2lig%atom_vdwtype(tempatom) &
                    .ne. 7)) then !tempat
                    db2lig%total_heavy_atoms = db2lig%total_heavy_atoms + 1 ! count heavy atoms
                endif
                tempatom = tempatom + 1
              enddo


              db2lig%set_energy(1)       = 0.0
              db2lig%set_conf_len(1)     = 1
              db2lig%set_conf(1, 1)      = 1
              db2lig%mlines = 5
              db2lig%arbitrary(1)        = "999"
              ! there is only one conformation 
              ! set as all atoms. 
              db2lig%conf_coord(1, 1)    = 1 !atom index of start
              db2lig%conf_coord(2, 1)    = db2lig%total_atoms !same but end (2)
          endif

          if (read_stop) then ! read in number of atoms and bonds


              tempatom = 0
              !intialize the valency
              ! call a function 
              ! move this stuff to that function
              do while (tempatom .le. db2lig%total_atoms)
                db2lig%atom_heavy_valence(tempatom) = 0. !reset to zero
                tempatom = tempatom + 1
              enddo
              !now go through bonds. whenever one atom is heavy, increment
              !the other
              !only do this if we want to use the valence later
              if (options0%recdes_valence_penalty) then
                tempbond = 1
                do while (tempbond .le. db2lig%total_bonds)
                  tempatom = db2lig%bond_start(tempbond)
                  tempotheratom = db2lig%bond_end(tempbond)
                  if ((db2lig%atom_vdwtype(tempatom) .ne. 6) .and. (db2lig%atom_vdwtype(tempatom) &
                      .ne. 7)) then !temp
                    !so tempotheratom gets incremented
                    db2lig%atom_heavy_valence(tempotheratom) &
                        = db2lig%atom_heavy_valence(tempotheratom) + 1
                  endif
                  !now go the other way
                  if ((db2lig%atom_vdwtype(tempotheratom) .ne. 6) &
                      .and. (db2lig%atom_vdwtype(tempotheratom) .ne. 7)) then
                    !so tempatom gets incremented
                    db2lig%atom_heavy_valence(tempatom) = db2lig%atom_heavy_valence(tempatom) + 1
                  endif
                  tempbond = tempbond + 1
                enddo
                !next part caps the heavy atom valence at 3, above this it
                !doesn't get any receptor desolvation anyway.
                tempatom = 1
                do while (tempatom .le. db2lig%total_atoms)
                  if (db2lig%atom_heavy_valence(tempatom) .gt. 5) then
                    db2lig%atom_heavy_valence(tempatom) = 5
                  endif
                  tempatom = tempatom + 1
                enddo
                !output
              endif
          endif

          if (read_mole) then
              molcount = molcount +1
          endif

          if (read_atom) then ! read in atom information
              if (atomcount .gt. db2lig%total_atoms) then
                 cycle
              endif
!      1 N1         46.9071    43.2086    26.9254 N.pl3      1          -0.6036
              read(line, MOL2ATOM) db2lig%atom_num(atomcount), db2lig%atom_name(atomcount), &
                  db2lig%coords(1, atomcount), db2lig%coords(2, atomcount), db2lig%coords(3, &
                  atomcount), db2lig%atom_type(atomcount), temp, db2lig%atom_charge(atomcount)
              db2lig%coord_index(1, atomcount) = atomcount ! coord numbe
              db2lig%coord_index(2, atomcount) = atomcount ! atom number
              db2lig%coord_index(3, atomcount) = 1 !  conformation numbe


              db2lig%total_charge  = db2lig%total_charge + db2lig%atom_charge(atomcount)

! for rescoring transfm_coords will equal the orginal coords
              db2lig%transfm_coords(1, atomcount) = db2lig%coords(1, atomcount)
              db2lig%transfm_coords(2, atomcount) = db2lig%coords(2, atomcount)
              db2lig%transfm_coords(3, atomcount) = db2lig%coords(3, atomcount)

              atomcount = atomcount + 1
          endif

          if (read_bond) then
              if (bondcount .gt. db2lig%total_bonds) then
                 call doflush(OUTDOCK)
                 cycle
              endif
              read(line, MOL2BOND) db2lig%bond_num(bondcount), db2lig%bond_start(bondcount), &
                  db2lig%bond_end(bondcount), db2lig%bond_type(bondcount)


              bondcount = bondcount + 1
          endif

        enddo !read_stop = .true. ! if this is the next mol is incountered then stop reading
        if (inputend) then
          call gzclose(fdlig, inputstatus) !close ligand file since we hit EOF
          call gzclose(fdsol, inputstatus) !close ligand sol file since we hit EOF
          call gzclose(fdvdw, inputstatus) !close ligand vdw file since we hit EOF
        endif
      END SUBROUTINE ligread_mol2
! end subroten ligreadmol2

! Dead code -- YWu
! REMOVE is defined but never called anywhere in the codebase.
!! function to remove a char
!      subroutine REMOVE(ostr,nstr,rchar)
!          character (len=20), intent(in) :: ostr
!          character (len=20), intent(out) :: nstr
!          character, intent(in)  :: rchar ! replace char
!          integer i
!          integer ls1
!          integer ls2
!
!          ls1 = len_trim(ostr)
!          ls2 = 0
!          do i = 1,ls1
!             if(ostr(i:i).ne.rchar) then
!                ls2 = ls2 + 1
!                nstr(ls2:ls2) = ostr(i:i)
!             endif
!          enddo
!          return
!      END SUBROUTINE REMOVE


!     ! this need to be added
!     ! this is if we want to add in code to calculate vdw type on the
!     ! fly and not read them in from a file.  
!     end ! cal_valancy

      subroutine read_vdw_file(db2lig,atom_num,fdvdw)
          use db2type
          use filenums
          integer, intent(in) :: atom_num
          type(db2), intent(inout) :: db2lig
          character (len=80):: tempstr
          integer tempint, stat, i
          integer inputstatus !used in gzread functions to get status of read
          integer (kind=8), intent(inout) :: fdvdw !ligand file handle
          character (len=80) :: line = ''


!         read in the name of the molecule
          call gzread(fdvdw, line, 80, inputstatus)
          if (line(1:1) .ne. '#') then
              write(OUTDOCK, *) line
              write(OUTDOCK, *) "Error: looks like vdw parameters have too meny lines," // &
                  " may not have name line. expects ## name."
              stop
          end if


          do i = 1,atom_num ! note index starts at 1
             !(A6,F7.3,F7.3,F7.3)
             call gzread(fdvdw, line , 80, inputstatus)

             if (line(1:1) .eq. '#') then
                 write(OUTDOCK, *) line
                 write(OUTDOCK, *) "Error: looks like vdw parameters have too few lines"
                 stop
             end if

             read(line,*)  tempint, tempstr,tempstr,db2lig%atom_vdwtype(i)

             if (stat .lt. 0) then
                 WRITE(OUTDOCK,*) "ERROR: rescore vdw type file is not right may be too long"
                 exit
             endif
          enddo

      end ! end function read_vdw_file

      subroutine read_amsol_file(db2lig,atom_num,fdsol)
          use db2type
          use filenums
          integer, intent(in) :: atom_num
          type(db2), intent(inout) :: db2lig
          integer tempint, stat, i
          character (len=8) :: tempstr
          real :: tempreal
          integer, parameter :: AMSOLFILE = 84
          integer inputstatus !used in gzread functions to get status of read
          integer (kind=8), intent(inout) :: fdsol !ligand file handle

          character (len=80) :: line = ''
          character (len=*), parameter :: AMSOLFORMAT = '(i2,1x,a3,f10.3,f11.3,f11.3,f10.3)'


! 1  N1     0.380     -1.210     -0.830     6.230
! 2  C1     0.110      3.300      3.410    12.970
! 3  N2    -3.510     -2.200     -5.710    11.270
! 4  C2    -0.130      0.790      0.660     7.230
! 5  C3    -0.530      0.470     -0.060    10.050
! 6  C4    -0.200      0.470      0.270     9.960
! 7  C5     0.000      0.470      0.470    10.030
! 8  C6    -0.070      0.470      0.400    10.070
! 9  C7     0.030      0.780      0.810     7.310
!10  H1    -2.230     -0.590     -2.820     8.960
!11  H2    -1.610      0.280     -1.330     8.060
!12  H3     0.590      0.280      0.870     8.060
!13  H4    -0.220      0.280      0.060     8.060
!14  H5    -0.600      0.280     -0.320     8.060
!15  H6    -0.430      0.280     -0.150     8.060

!         read in the name of the molecule
          call gzread(fdsol, line, 80, inputstatus)
          if (line(1:1) .ne. '#') then
              write(OUTDOCK, *) line
              write(OUTDOCK, *) "Error: looks like amsol parameters have too meny lines," // &
                  " may not have name line. expects ## name."
              stop
          end if

          if (inputstatus .le. 0) then !means the end of file has been reached
               write(OUTDOCK, *) 'Error: at end of the file.'
               stop
          endif

          do i = 1,atom_num
             call gzread(fdsol, line, 80, inputstatus)
             if (line(1:1) .eq. '#') then
                 write(OUTDOCK, *) line
                 write(OUTDOCK, *) "Error: looks like amsol parameters have too few lines"
                 stop
             end if
             read(line,*) tempint, tempstr, db2lig%atom_polsolv(i), db2lig%atom_apolsolv(i), &
                 db2lig%atom_totalsolv(i), db2lig%atom_surfarea(i)
             if (inputstatus .le. 0) then
                 WRITE(*,*) "ERROR: rescore vdw type file is not right may be  too long"
                 exit
             endif
          enddo


      END SUBROUTINE read_amsol_file

!c this function is to idenify the dock atom type from the sybyl type
!c this function is not working yet. 
!
!
!
!
!
!c          write(*,*) i, at_bo_count(i)
!
!c       do i = 1, numofa
!c          write(*,*) i, atom_type(i), atom_num(i)
!c       end do
!
! 
!c       write(*,*) "In get_vdw_type "
!
!        ! loop over the bonds 
!        ! find the which atoms are bound to atom i 
!        ! count how meny atoms are bound to atom i
!c          write(*,*) i 
!c          write(*,*) "BOND INFO", bond_num(i), bond_start(i), 
!c    &                bond_end(i)
!           endif
!           else 
!           endif
!           else
!           endif
!
!c          write(*,*) "atom ", i, atom_type(i), "has", at_bo_count(i),
!c    &                "bonds"
!               !if (atom_type(atom_atlist(i,1)).eq."C.ar")
!           

!  1        888.79        24.81    sp2 and sp C
!  2       1586.37        35.05    CH3 (united atom)
!  3       1128.12        27.96    CH2 (united atom)
!  4        769.72        21.49    CH (united atom)
!  5        533.20        16.16    sp3 C
!  6          0.37         0.31    H on polar atom
!  7         85.37         4.13    H on C
!  8        735.31        24.25    sp2 and sp N
!  9        725.70        20.26    quaternary sp3 N
! 10        888.79        24.81    sp3 N
! 11        480.19        20.72    sp2 O
! 12        500.18        19.68    sp3 O
! 13       2454.77        46.86    P
! 14       1831.79        40.48    S
! 15        251.02        11.92    F
! 16       2194.13        46.37    Cl
! 17       3885.92        66.31    Br
! 18       6817.37        92.86    I
! 19        235.24        10.15    Na+ (unhydrated), K+
! 20         51.92         5.73    Mg++, Li+, Al+++, M++ (except Ca++)
! 21        339.55        14.65    Ca++
! 22       1971.47        37.63    Cl- (unhydrated)
! 23        762.07        24.38    Lennard-Jones water particle
! 24       3885.92        66.31    Si (same numbers as Br)
! 25          0.00         0.00    Du/LP (same numbers as H on polar atom)
! 26         53.67         7.33    Zn2+ (Austin)


!     ! is_polar()

!        H     !hydrogen
!        H.spc !hydrogen in Single Point Charge (SPC) water model
!        H.t3p !hydrogen in Transferable intermolecular Potential (TIP3P) water model

!        O.3   !oxygen sp3
!        O.2   !oxygen sp2
!        O.co2 !oxygen in carboxylate and phosphate groups
!        O.spc !oxygen in Single Point Charge (SPC) water model
!        O.t3p !oxygen in Transferable Intermolecular Potential (TIP3P) water model

!        N.1   !nitrogen sp
!        N.2   !nitrogen sp2
!        N.3   !nitrogen sp3
!        N.4   !nitrogen sp3 positively charged

!        N.am  !nitrogen amide
!        N.ar  !nitrogen aromatic
!        N.pl3 !nitrogen trigonal planar

!        S.2 !sulfur sp2
!        S.3 !sulfur sp3
!        S.O !sulfoxide sulfur
!        S.O2 !sulfone sulfur
!        
!        C.3   !carbon sp3
!        C.2   !carbon sp2
!        C.1   !carbon sp
!        C.ar  !carbon aromatic
!        C.cat !carbocation (C+) used only in a guadinium group

!        LP    !lone pair
!        Du    !dummy atom
!        Du.C  !dummy carbon
!        Any   !any atom

!        Hal   !halogen
!        F     !fluorine
!        Cl    !chlorine
!        I     !iodine
!        Br    !bromine

!        Het   !heteroatom = N, O, S, P
!        Hev   !heavy atom (non hydrogen)

!        Li    !lithium
!        Se    !selenium
!        Mo    !molybdenum
!        Na    !sodium
!        Mg    !magnesium
!        Al    !aluminum
!        Si    !silicon
!        K     !potassium
!        Ca    !calcium
!        Cr.th !chromium (tetrahedral)
!        Cr.oh !chromium (octahedral)
!        Co.oh ! cobalt (octahedral)
!        Mn    !manganese
!        Fe    !iron 
!        P.3   !phosphorous sp3
!        Cu    !copper
!        Zn    !zinc
!        Sn    !tin 
!    


