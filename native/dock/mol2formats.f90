! this header file just has format lines for use when reading mol2 formate 
! Trent Balius

! XXX: GFortran doesn't know that x means just one space. It requires you 
! provide an explicit number of leading spaces (e.g. 1x). Ran %s/,x/,1x/g

      module mol2formats

      implicit none


!@<TRIPOS>MOLECULE
!           331902        98
!   15    16     0     0     0
!
!
!
!@<TRIPOS>ATOM
!      1 N1         46.9071    43.2086    26.9254 N.pl3      1          -0.6036
!      2 C1         48.2161    43.4687    27.1887 C.2        1           0.2623
!cc    *    *  *          *          *          **    *       *                *
!cc    7    5  3          11         11         11    5       8                17
!cc                                              1
!@<TRIPOS>BOND
!     1    1    9 1
!     5    2   11 1
!     7    4    9 ar
!     8    4    5 ar
!      *    *    * *
!      7    5    5 2
      character (len=*), parameter :: MOL2MOLE1 = '(1x,a16,1x,a9)' ! nam
      character (len=*), parameter :: MOL2MOLE2 = '(i5,i6,i6,i6,i6)' ! n
      character (len=*), &
          ! atom number, atom name, x,y,z coord, atom type, resnum, resname name, charge.
          parameter :: MOL2ATOM = '(i7,a5,3x,3f11.5,1x,a5,a8,6x,f10.5)'
      ! bond format: bond number, atom origin, atom target
      character (len=*), parameter :: MOL2BOND = '(i6,2i5,1x,a2)'

      end module mol2formats
