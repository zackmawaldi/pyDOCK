! makes a hash of the lig spheres and rec spheres. checks this against
! previous hashes, if new (not seen before) add to list andreturn true. 
! if seen before, return false.

      logical function degeneracycheck(nodetotal, sphpairs, hash, hashcount, maxpts, maxctr, maxor)

      implicit none

! XXX: GFortran needs these to come first (TS)
! bunch of maximum parameters
      integer maxpts !maximum number of sphere points
      integer maxctr !maximum number of sphere centers
      integer maxor !maximum number of orientations

! first are all the input parameters
      integer nodetotal !match sphere parameters, how many sphere pairs to use
      integer sphpairs(maxctr, 2) !match sphere parameters, how many sphere pairs to use
      integer hash(maxor, maxctr) !hash of sph numbers
      integer hashcount !how many hashes have been stored

! temporary variables
      integer nodeindex, hashindex, centerindex, tmpindex !temporary counters
      integer tmphash(maxctr) !the temporarily computed hash
      logical match_found, all_matched

      degeneracycheck = .true. !default is true
      do nodeindex = 1, nodetotal !for every node
        ! makes uniq number
        tmphash(nodeindex) = sphpairs(nodeindex, 1) + sphpairs(nodeindex, 2) * maxpts
      enddo
      do hashindex = 1, hashcount !check all previously found matches
        !assume order doesn't matter, check to see if all of tmphash matches
        all_matched = .true.
        do tmpindex = 1, maxctr
          match_found = .false.
          do centerindex = 1, maxctr
            if (tmphash(tmpindex) .eq. hash(hashindex, centerindex)) then
              match_found = .true.
            endif
          enddo
          if (.not. match_found) then
            all_matched = .false.
            exit !break out of the do loop
          endif
        enddo
        if (all_matched) then !whole tmphash matched
          degeneracycheck = .false.
          return !quit and return, match found, nothing to do
        endif
      enddo
      if (degeneracycheck) then !no match found, so add the temps
        hashcount = hashcount + 1
        do centerindex = 1, maxctr !copy them all, even 0s
          hash(hashcount, centerindex) = tmphash(centerindex)
        enddo
      endif

      return !degeneracycheck as the return value, is still true if here
      END FUNCTION degeneracycheck
