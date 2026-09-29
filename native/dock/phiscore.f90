!module for phimap scoring, contains phipdb & charge (also desolvation routines)
      module phiscore

      implicit none
      contains

!***********************************************************************
!   This is Honig et al.'s phitopdb program, turned into a subroutine
!   for dock2 scoring.  Modifications by BKS.
!   Brian K. Shoichet, 08/90.
!   removed group/hierarchy knowledge rgc 12/2009
!   removed global variables rgc 12/2011
!***********************************************************************
      subroutine phipdb(atomstart, atomend, coord_index, transfm_coords, oldmid, phiscale, goff, &
          phimap_precomp, maxatm, maxatmpos, nsize, potent)

! XXX: These need to come first or Gfortran complains (TS)
! max constants, see max.h
      integer, intent(in) :: maxatm !how many atoms max can be in a liga
      integer, intent(in) :: maxatmpos !how many positions all ligand atoms can take
      integer, intent(in) :: nsize !cubic grid size of phimap
! input variables
      integer, intent(in) :: atomstart, atomend !where the atoms and other things are
      integer, intent(in) :: coord_index(3, maxatmpos) !coord#, atom#, conf# for each coord
      real, intent(in) :: transfm_coords(3, maxatm) !ligand atoms coordinates moved into bs
      real, intent(in) :: oldmid(3) !the center of the phimap
      real, intent(in) :: phiscale !angstroms per grid point on phimap
      real, intent(in) :: goff !distance from center to lower grid edges, cubic so all same
      real, intent(in) :: phimap_precomp(8, nsize, nsize, nsize) !actual
! return variable
      real, intent(inout) :: potent(maxatm) !electrostatic potential at each atom

      integer atomindex !actual position used
      integer count !atom position counter
      integer nx, ny, nz
      real xn(3)
      real a1, a2, a3, a4, a5, a6, a7, a8
      real xgr, ygr, zgr

!     loop over all atoms
      do count = atomstart, atomend
        atomindex = coord_index(2, count) !gets actual atom non-consecutive #
!       scale atoms to grid space
        xn(1) = (transfm_coords(1, atomindex) - oldmid(1)) * phiscale + goff
        xn(2) = (transfm_coords(2, atomindex) - oldmid(2)) * phiscale + goff
        xn(3) = (transfm_coords(3, atomindex) - oldmid(3)) * phiscale + goff

!       find lower left bottom grid point
        nx = int(xn(1))
        ny = int(xn(2))
        nz = int(xn(3))
!       $mem prefetch   phimap_precomp(1,nx,ny,nz)

!       calculate fractional cube coordinates of point
        xgr = xn(1) - float(nx)
        ygr = xn(2) - float(ny)
        zgr = xn(3) - float(nz)

!       calculate potential - speed optimized by {MC}
!       pull coefficients of trilinear function from precomp
        a8 = phimap_precomp(8, nx, ny, nz)
        a7 = phimap_precomp(7, nx, ny, nz)
        a6 = phimap_precomp(6, nx, ny, nz)
        a5 = phimap_precomp(5, nx, ny, nz)
        a4 = phimap_precomp(4, nx, ny, nz)
        a3 = phimap_precomp(3, nx, ny, nz)
        a2 = phimap_precomp(2, nx, ny, nz)
        a1 = phimap_precomp(1, nx, ny, nz)

!       determine value of potential
        potent(atomindex) &
            = a1*xgr*ygr*zgr + a2*xgr*ygr + a3*xgr*zgr + a4*ygr*zgr + a5*xgr + a6*ygr + a7*zgr + a8
      enddo

      return
      end subroutine phipdb

!  --calculates electrostatic interaction energy using DelPhi
!    potential and ligand atomic charges.  Units are kT.  BKS
! removed global variables, etc, rgc 12/2011
      function charge(atomstart, atomend, coord_index, atom_charge, potent, maxatm, &
          maxatmpos) result(chargesum)

! XXX: These need to come first or Gfortran complains (TS)
! max constants
      integer, intent(in) :: maxatm !how many atoms max can be in a liga
      integer, intent(in) :: maxatmpos !how many positions all ligand atoms can take

! input variables
      integer, intent(in) :: atomstart, atomend
      integer, intent(in) :: coord_index(3, maxatmpos) !coord#, atom#, conf# for each coord
      real, intent(in) :: atom_charge(maxatm) !partial charge at each at
      real, intent(in) :: potent(maxatm) !electrostatic potential at each atom

! output values
      real :: chargesum

      integer atomindex, count !used to find correct atoms

      chargesum = 0.0 !the returned value
      do count = atomstart, atomend !for every atom
        atomindex = coord_index(2, count) !gets actual atom non-consecutive #
        chargesum = chargesum + (potent(atomindex) * atom_charge(atomindex))
      enddo
      chargesum = chargesum * 0.5924 !const to convert to kcal/mole
      return
      end function charge

!  --calculates electrostatic interaction energy using DelPhi
!    potential and ligand atomic charges.  Units are kT.  
! this uses charge squared, to scale ligand desolvation terms correctly
! removed global variables, etc, rgc 12/2011
      function charge_squared(atomstart, atomend, coord_index, atom_charge, potent, maxatm, &
          maxatmpos) result(chargesum)

! XXX: These need to come first or Gfortran complains (TS)
! max constants
      integer, intent(in) :: maxatm !how many atoms max can be in a liga
      integer, intent(in) :: maxatmpos !how many positions all ligand atoms can take

! input variables
      integer, intent(in) :: atomstart, atomend
      integer, intent(in) :: coord_index(3, maxatmpos) !coord#, atom#, conf# for each coord
      real, intent(in) :: atom_charge(maxatm) !partial charge at each at
      real, intent(in) :: potent(maxatm) !electrostatic potential at each atom

! output values
      real :: chargesum

      integer atomindex, count !used to find correct atoms

      chargesum = 0.0 !the returned value
      do count = atomstart, atomend !for every atom
        atomindex = coord_index(2, count) !gets actual atom non-consecutive #
        chargesum = chargesum + (potent(atomindex) * atom_charge(atomindex) &
            * atom_charge(atomindex)) !this is where
                           !the charged squared term is applied
      enddo
      chargesum = chargesum * 0.5924 !const to convert to kcal/mole
      return
      end function charge_squared

!function basically converts kT units to kcal/mol, used for receptor desolvation
!uses atom_heavy_valence to reduce the effect by 1/3 for each heavy atom
!connected. atom_heavy_valence should be 0..3 inclusive, above 3 makes no sense
!and neither does below 0. no need to reference options0%recdes_valence_penalty
!since if it isn't set then everything will be 0.
      function convert_sum(atomstart, atomend, coord_index, kT_energy, atom_vdwtype, &
          atom_heavy_valence, maxatm, maxatmpos) result(kcal_energy_sum)

! XXX: These need to come first or Gfortran complains (TS)
! max constants
      integer, intent(in) :: maxatm !how many atoms max can be in a liga
      integer, intent(in) :: maxatmpos !how many positions all ligand atoms can take

! input variables
      integer, intent(in) :: atomstart, atomend
      integer, intent(in) :: coord_index(3, maxatmpos) !coord#, atom#, conf# for each coord
      real, intent(in) :: kT_energy(maxatm) !energy in kT at each atom
      integer, intent(in) :: atom_vdwtype(maxatm) !atom dock vdw type
      integer, intent(in) :: atom_heavy_valence(maxatm) !atom heavy valence
! output values
      real :: kcal_energy_sum

      integer atomindex, count !used to find correct atoms
      real this_energy !used to temporarily store energy

      kcal_energy_sum = 0.0 !the returned value
      do count = atomstart, atomend !for every atom
        atomindex = coord_index(2, count) !gets actual atom non-consecutive #
        !ignore hydrogen atoms for receptor desolvation, they don't have enough
        !bulk to desolvate, only the heavy atoms do
        if ((atom_vdwtype(atomindex) .ne. 6) .and. (atom_vdwtype(atomindex) .ne. 7)) then
          this_energy = kT_energy(atomindex)
          this_energy = this_energy * (5 - atom_heavy_valence(atomindex))/5.0
          kcal_energy_sum = kcal_energy_sum + this_energy
        endif
      enddo
      kcal_energy_sum = kcal_energy_sum * 0.5924 !const to convert to kcal/mole
      return
      end function convert_sum

      end module phiscore
!----------------------------------------------------------------------
!
!       Copyright (C) 2001 David M. Lorber and Brian K. Shoichet
!              Northwestern University Medical School
!                         All Rights Reserved.
!----------------------------------------------------------------------
!----------------------------------------------------------------------
!
!       Copyright (C) 1992 Regents of the University of California
!                      Brian K. Shoichet and I.D. Kuntz
!                         All Rights Reserved.
!
!----------------------------------------------------------------------
