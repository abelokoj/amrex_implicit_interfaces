!> Write the interface-mode amplitude record of a calculation as plain text.
!>
!> Columns (since 2026-10-07): time, mode amplitude, mean interface radius, signed cos coefficient, signed sin coefficient, mean of r^2. Readers that use only the first three columns (all the plotting scripts) are unaffected; the signed coefficients serve the stable-band analysis (plotting/fit_stable_band.py) and mean(r^2) the volume check.
!>
!> The record is the quantity the dispersion relation predicts, namely the amplitude of the k-Fourier component of the interface radius; see interface_mode_mod for why a field norm is unsuitable for an interfacial instability. Output is three columns: time, mode amplitude, and mean interface radius. The last of these is included because a drifting mean signals a mass-conservation error, which would invalidate the growth rate.
!>
!> Writing plain text rather than plotting directly keeps this implementation free of any Python dependency; the figure scripts in plotting/ read these files, and they may equally be plotted elsewhere.
!>
!> ./bin/dump_amplitude <rundir> <wavelength> <outfile>
program dump_amplitude
   use interface_mode_mod
   use util_mod, only: read_real
   implicit none

   character(len=512) :: rundir, lambda_text, outfile
   real(dp), allocatable :: times(:), amps(:), mean_radius(:)
   real(dp) :: wavelength
   integer :: n, ierr, i, unit_out, ios, nbad
   integer, allocatable :: nmiss(:)
   real(dp), allocatable :: coefs(:,:), meanr2(:)

   if (command_argument_count() < 3) then
      write(*,'(a)') 'usage: dump_amplitude <rundir> <wavelength> <outfile>'
      stop 1
   end if
   call get_command_argument(1, rundir)
   call get_command_argument(2, lambda_text)
   call get_command_argument(3, outfile)
   call read_real(lambda_text, wavelength, ierr)
   if (ierr /= 0 .or. .not. (wavelength > 0.0_dp)) then
      write(*,'(a)') 'ERROR: <wavelength> must be a positive number'
      stop 1
   end if

   ! The level set of the first material, L0101, carries the interface; the first harmonic is the mode imposed by the deck.
   call amplitude_series(trim(rundir), wavelength, 'L0101', 1, &
                         times, amps, mean_radius, n, ierr, nmiss=nmiss, &
                         coefs=coefs, meanr2=meanr2)
   if (ierr /= 0) then
      write(*,'(a,i0)') 'ERROR reading the run, ierr=', ierr
      if (ierr == 1) write(*,'(a)') &
         '  no plotfiles found; the solver writes nddataPLT* directories'
      stop 1
   end if

   open(newunit=unit_out, file=trim(outfile), status='replace', &
        action='write', iostat=ios)
   if (ios /= 0) then
      write(*,'(a,a)') 'ERROR: cannot open for writing: ', trim(outfile)
      stop 1
   end if
   ! A value of -1 in the amplitude or mean-radius column marks a snapshot in which too few columns held an interface to fit the mode; the plotting scripts treat negative values as missing.
   write(unit_out,'(a)') '# time  amplitude  mean_radius  a_cos  a_sin  mean_r2'
   do i = 1, n
      write(unit_out,'(6es24.16)') times(i), amps(i), mean_radius(i), &
         coefs(1,i), coefs(2,i), meanr2(i)
   end do
   close(unit_out)

   write(*,'(a,i0,a,a)') 'wrote ', n, ' rows to ', trim(outfile)

   ! Snapshots whose interface profile had gaps. The amplitude is still a valid least-squares estimate, but a gap usually means the interface reached the axis or the outer wall, which is worth knowing before a growth rate is fitted to the record.
   nbad = count(nmiss > 0)
   if (nbad > 0) then
      write(*,'(a,i0,a,i0,a)') 'WARNING: ', nbad, ' of ', n, &
         ' snapshots had axial columns with no interface (max ' // &
         trim(itoa(maxval(nmiss))) // ' columns); inspect the record'
   end if

contains

   function itoa(k) result(t)
      integer, intent(in) :: k
      character(len=16) :: t
      write(t,'(i0)') k
   end function itoa
end program dump_amplitude
