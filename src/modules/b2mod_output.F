      module b2mod_output
      use b2mod_types
      implicit none
c     allow output .dat dumps only when selected by b2mndt
      logical, save :: b2diag_iout_now = .true.
      end module b2mod_output
