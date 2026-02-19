!==============================================================================
! SCF Output Parser
! Reads SCF output file (.out) and converts to gnuplot-compatible data (.log)
!
! Usage: ./scf_parser input.out output.log
!==============================================================================
program scf_parser
  implicit none

  integer, parameter :: MAX_LINE = 512
  character(len=MAX_LINE) :: line, trimmed
  character(len=256) :: infile, outfile
  integer :: uin, uout, ios, nargs
  integer :: scf_block, iter_num, global_iter
  logical :: in_scf_block, is_formal_scf

  ! Data fields to extract per SCF iteration
  double precision :: cg_time, ef
  double precision :: dvE, dvE_diff
  double precision :: dv_ave, drho_tot
  double precision :: err_ug
  double precision :: e_ewald, e_alpha, e_extV, e_extV2
  double precision :: e_nsc, e_nsc2
  double precision :: e_rhoVHxc, e_rhoVHxc2
  double precision :: e_Hxc, e_Hxc2
  double precision :: e_mTS, e_mTS2
  double precision :: e_tot, e_tot2
  double precision :: e_ion, e_coul, e_xc
  double precision :: e_ewaldHartion
  double precision :: v0
  double precision :: scf_time

  ! Flags for which fields have been read in current iteration
  logical :: got_iter, got_ef, got_cg, got_dvE, got_dv_ave
  logical :: got_err_ug, got_ewald, got_alpha, got_extV
  logical :: got_nsc, got_rhoVHxc, got_Hxc, got_mTS, got_etot
  logical :: got_eion, got_ewaldHart, got_v0

  integer :: idx

  ! ------ Get command line arguments ------
  nargs = command_argument_count()
  if (nargs < 1) then
    write(*,*) 'Usage: scf_parser input.out [output.log]'
    write(*,*) '  If output.log is omitted, defaults to scf_data.log'
    stop
  end if

  call get_command_argument(1, infile)
  if (nargs >= 2) then
    call get_command_argument(2, outfile)
  else
    outfile = 'scf_data.log'
  end if

  ! ------ Open files ------
  uin = 10
  uout = 20
  open(unit=uin, file=trim(infile), status='old', action='read', iostat=ios)
  if (ios /= 0) then
    write(*,*) 'Error: cannot open input file: ', trim(infile)
    stop
  end if

  open(unit=uout, file=trim(outfile), status='replace', action='write', iostat=ios)
  if (ios /= 0) then
    write(*,*) 'Error: cannot open output file: ', trim(outfile)
    stop
  end if

  ! ------ Write gnuplot header ------
  write(uout, '(A)') '# SCF Iteration Data - gnuplot compatible'
  write(uout, '(A)') '# Extracted from: ' // trim(infile)
  write(uout, '(A)') '#'
  write(uout, '(A)') '#  Col  1: SCF_block       - which SCF cycle (1,2,3,...)'
  write(uout, '(A)') '#  Col  2: iter             - iteration number within block'
  write(uout, '(A)') '#  Col  3: global_iter      - cumulative iteration count'
  write(uout, '(A)') '#  Col  4: CG_time(s)       - CG solver time'
  write(uout, '(A)') '#  Col  5: Ef(eV)           - Fermi energy'
  write(uout, '(A)') '#  Col  6: dvE              - dvE'
  write(uout, '(A)') '#  Col  7: dvE_diff         - dvE(n)-dvE(n-1)'
  write(uout, '(A)') '#  Col  8: dv_ave           - dv_ave'
  write(uout, '(A)') '#  Col  9: drho_tot         - drho_tot'
  write(uout, '(A)') '#  Col 10: err_ug           - err of ug'
  write(uout, '(A)') '#  Col 11: Ewald            - Ewald energy'
  write(uout, '(A)') '#  Col 12: Alpha            - Alpha energy'
  write(uout, '(A)') '#  Col 13: E_extV           - external potential energy'
  write(uout, '(A)') '#  Col 14: E_NSC            - non-self-consistent energy'
  write(uout, '(A)') '#  Col 15: E[-rho*V_Hxc]    - E[-rho*V_Hxc]'
  write(uout, '(A)') '#  Col 16: E_Hxc            - Hartree+XC energy'
  write(uout, '(A)') '#  Col 17: -TS              - entropy term'
  write(uout, '(A)') '#  Col 18: E_tot(eV)        - total energy'
  write(uout, '(A)') '#  Col 19: E_ion            - ionic energy'
  write(uout, '(A)') '#  Col 20: E_coul           - Coulomb energy'
  write(uout, '(A)') '#  Col 21: E_xc             - XC energy'
  write(uout, '(A)') '#  Col 22: Ewald+Hart+ion   - Ewald+Hartree+ion sum'
  write(uout, '(A)') '#  Col 23: v0               - ave(vtot)'
  write(uout, '(A)') '#  Col 24: SCF_wall_time(s) - total wall time for this SCF block'
  write(uout, '(A)') '#'

  ! ------ Initialize state ------
  scf_block = 0
  global_iter = 0
  in_scf_block = .false.
  is_formal_scf = .false.
  scf_time = 0.0d0

  call reset_iter_flags()

  ! ------ Main parsing loop ------
  do
    read(uin, '(A)', iostat=ios) line
    if (ios /= 0) exit  ! EOF or error

    trimmed = adjustl(line)

    ! --- Detect start of an SCF block ---
    if (index(trimmed, 'calculate potential') == 1) then
      scf_block = scf_block + 1
      in_scf_block = .true.
      is_formal_scf = .false.
      call reset_iter_flags()
      cycle
    end if

    ! --- Detect end of an SCF block ---
    if (index(trimmed, 'One SCF use:') > 0) then
      ! Extract SCF wall time
      call extract_after_colon(trimmed, scf_time, ios)
      ! If we have a pending formal iteration, flush it
      if (is_formal_scf .and. got_iter) then
        call write_data_line()
      end if
      in_scf_block = .false.
      is_formal_scf = .false.
      ! Write blank line as block separator for gnuplot
      write(uout, '(A)') ''
      cycle
    end if

    if (.not. in_scf_block) cycle

    ! --- Parse CG time ---
    if (index(trimmed, 'CG time=') > 0) then
      idx = index(trimmed, '=')
      if (idx > 0) then
        read(trimmed(idx+1:), *, iostat=ios) cg_time
        if (ios == 0) got_cg = .true.
      end if
      cycle
    end if

    ! --- Parse Ef => marks start of formal SCF ---
    if (index(trimmed, 'Ef(eV)=') > 0) then
      ! If we had a previous formal iteration pending, flush it
      if (is_formal_scf .and. got_iter) then
        call write_data_line()
      end if
      is_formal_scf = .true.
      call reset_iter_flags()
      got_cg = .true.  ! CG time was already read just above
      idx = index(trimmed, '=')
      if (idx > 0) then
        read(trimmed(idx+1:), *, iostat=ios) ef
        if (ios == 0) got_ef = .true.
      end if
      cycle
    end if

    ! From here, only parse if we are in formal SCF phase
    if (.not. is_formal_scf) cycle

    ! --- Parse iter= ---
    if (index(trimmed, 'iter=') > 0) then
      idx = index(trimmed, '=')
      if (idx > 0) then
        read(trimmed(idx+1:), *, iostat=ios) iter_num
        if (ios == 0) then
          got_iter = .true.
          global_iter = global_iter + 1
        end if
      end if
      cycle
    end if

    ! --- Parse dvE, dvE(n)-dvE(n-1) ---
    if (index(trimmed, 'dvE, dvE(n)-dvE(n-1)') > 0) then
      idx = index(trimmed, '=')
      if (idx > 0) then
        read(trimmed(idx+1:), *, iostat=ios) dvE, dvE_diff
        if (ios == 0) got_dvE = .true.
      end if
      cycle
    end if

    ! --- Parse dv_ave, drho_tot ---
    if (index(trimmed, 'dv_ave, drho_tot') > 0) then
      idx = index(trimmed, '=')
      if (idx > 0) then
        read(trimmed(idx+1:), *, iostat=ios) dv_ave, drho_tot
        if (ios == 0) got_dv_ave = .true.
      end if
      cycle
    end if

    ! --- Parse err of ug ---
    if (index(trimmed, 'err of ug') > 0) then
      idx = index(trimmed, '=')
      if (idx > 0) then
        read(trimmed(idx+1:), *, iostat=ios) err_ug
        if (ios == 0) got_err_ug = .true.
      end if
      cycle
    end if

    ! --- Parse Ewald ---
    ! Be careful: "Ewald" but not "Ewald+Hart+ion"
    if (index(trimmed, 'Ewald ') > 0 .and. &
        index(trimmed, 'Ewald+Hart') == 0) then
      idx = index(trimmed, '=')
      if (idx > 0) then
        read(trimmed(idx+1:), *, iostat=ios) e_ewald
        if (ios == 0) got_ewald = .true.
      end if
      cycle
    end if

    ! --- Parse Alpha ---
    if (index(trimmed, 'Alpha ') > 0) then
      idx = index(trimmed, '=')
      if (idx > 0) then
        read(trimmed(idx+1:), *, iostat=ios) e_alpha
        if (ios == 0) got_alpha = .true.
      end if
      cycle
    end if

    ! --- Parse E_extV ---
    if (index(trimmed, 'E_extV') > 0) then
      idx = index(trimmed, '=')
      if (idx > 0) then
        read(trimmed(idx+1:), *, iostat=ios) e_extV, e_extV2
        if (ios == 0) got_extV = .true.
      end if
      cycle
    end if

    ! --- Parse E_NSC ---
    if (index(trimmed, 'E_NSC') > 0) then
      idx = index(trimmed, '=')
      if (idx > 0) then
        read(trimmed(idx+1:), *, iostat=ios) e_nsc, e_nsc2
        if (ios == 0) got_nsc = .true.
      end if
      cycle
    end if

    ! --- Parse E[-rho*V_Hxc] ---
    if (index(trimmed, 'E[-rho*V_Hxc]') > 0) then
      idx = index(trimmed, '=')
      if (idx > 0) then
        read(trimmed(idx+1:), *, iostat=ios) e_rhoVHxc, e_rhoVHxc2
        if (ios == 0) got_rhoVHxc = .true.
      end if
      cycle
    end if

    ! --- Parse E_Hxc ---
    if (index(trimmed, 'E_Hxc') > 0) then
      idx = index(trimmed, '=')
      if (idx > 0) then
        read(trimmed(idx+1:), *, iostat=ios) e_Hxc, e_Hxc2
        if (ios == 0) got_Hxc = .true.
      end if
      cycle
    end if

    ! --- Parse -TS ---
    if (index(trimmed, '-TS ') > 0) then
      idx = index(trimmed, '=')
      if (idx > 0) then
        read(trimmed(idx+1:), *, iostat=ios) e_mTS, e_mTS2
        if (ios == 0) got_mTS = .true.
      end if
      cycle
    end if

    ! --- Parse E_tot(eV) ---
    if (index(trimmed, 'E_tot(eV)') > 0) then
      idx = index(trimmed, '=')
      if (idx > 0) then
        read(trimmed(idx+1:), *, iostat=ios) e_tot, e_tot2
        if (ios == 0) got_etot = .true.
      end if
      cycle
    end if

    ! --- Parse E_ion,E_coul,E_xc ---
    if (index(trimmed, 'E_ion,E_coul,E_xc') > 0) then
      idx = index(trimmed, '=')
      if (idx > 0) then
        ! There may be extra spaces; read 3 floats after '='
        read(trimmed(idx+1:), *, iostat=ios) e_ion, e_coul, e_xc
        if (ios == 0) got_eion = .true.
      end if
      cycle
    end if

    ! --- Parse Ewald+Hart+ion ---
    if (index(trimmed, 'Ewald+Hart+ion') > 0) then
      ! Format: "Ewald+Hart+ion    -0.1361751368989E+07"
      ! Find the last token
      idx = index(trimmed, 'ion')
      if (idx > 0) then
        read(trimmed(idx+3:), *, iostat=ios) e_ewaldHartion
        if (ios == 0) got_ewaldHart = .true.
      end if
      cycle
    end if

    ! --- Parse ave(vtot) / v0 ---
    if (index(trimmed, 'ave(vtot)') > 0 .and. index(trimmed, 'v0=') > 0) then
      idx = index(trimmed, 'v0=')
      if (idx > 0) then
        read(trimmed(idx+3:), *, iostat=ios) v0
        if (ios == 0) got_v0 = .true.
      end if
      cycle
    end if

  end do

  ! ------ Cleanup ------
  close(uin)
  close(uout)

  write(*,'(A,I0,A)') ' Parsed ', scf_block, ' SCF block(s).'
  write(*,'(A,I0,A)') ' Extracted ', global_iter, ' formal SCF iteration(s).'
  write(*,'(A,A)') ' Output written to: ', trim(outfile)

contains

  !--------------------------------------------------------------------
  subroutine reset_iter_flags()
    implicit none
    got_iter = .false.
    got_ef = .false.
    got_cg = .false.
    got_dvE = .false.
    got_dv_ave = .false.
    got_err_ug = .false.
    got_ewald = .false.
    got_alpha = .false.
    got_extV = .false.
    got_nsc = .false.
    got_rhoVHxc = .false.
    got_Hxc = .false.
    got_mTS = .false.
    got_etot = .false.
    got_eion = .false.
    got_ewaldHart = .false.
    got_v0 = .false.

    ! Reset values to NaN-like sentinel
    cg_time = 0.0d0; ef = 0.0d0
    dvE = 0.0d0; dvE_diff = 0.0d0
    dv_ave = 0.0d0; drho_tot = 0.0d0
    err_ug = 0.0d0
    e_ewald = 0.0d0; e_alpha = 0.0d0
    e_extV = 0.0d0; e_extV2 = 0.0d0
    e_nsc = 0.0d0; e_nsc2 = 0.0d0
    e_rhoVHxc = 0.0d0; e_rhoVHxc2 = 0.0d0
    e_Hxc = 0.0d0; e_Hxc2 = 0.0d0
    e_mTS = 0.0d0; e_mTS2 = 0.0d0
    e_tot = 0.0d0; e_tot2 = 0.0d0
    e_ion = 0.0d0; e_coul = 0.0d0; e_xc = 0.0d0
    e_ewaldHartion = 0.0d0
    v0 = 0.0d0
    iter_num = 0
  end subroutine reset_iter_flags

  !--------------------------------------------------------------------
  subroutine write_data_line()
    implicit none
    character(len=32) :: fmt_str

    write(uout, '(I6, 1X, I6, 1X, I6, 1X, &
         & ES22.14, 1X, ES22.14, 1X, ES22.14, 1X, ES22.14, 1X, &
         & ES22.14, 1X, ES22.14, 1X, ES22.14, 1X, &
         & ES22.14, 1X, ES22.14, 1X, ES22.14, 1X, &
         & ES22.14, 1X, ES22.14, 1X, ES22.14, 1X, &
         & ES22.14, 1X, ES22.14, 1X, &
         & ES22.14, 1X, ES22.14, 1X, ES22.14, 1X, &
         & ES22.14, 1X, ES22.14, 1X, ES22.14)') &
         scf_block, iter_num, global_iter, &        ! 1-3
         cg_time, ef, &                              ! 4-5
         dvE, dvE_diff, &                            ! 6-7
         dv_ave, drho_tot, err_ug, &                 ! 8-10
         e_ewald, e_alpha, e_extV, &                 ! 11-13
         e_nsc, e_rhoVHxc, e_Hxc, &                 ! 14-16
         e_mTS, e_tot, &                             ! 17-18
         e_ion, e_coul, e_xc, &                      ! 19-21
         e_ewaldHartion, v0, scf_time                ! 22-24

    ! Reset for next iteration (keep scf_block, global_iter, cg_time)
    call reset_iter_flags()
  end subroutine write_data_line

  !--------------------------------------------------------------------
  subroutine extract_after_colon(str, val, ierr)
    implicit none
    character(len=*), intent(in) :: str
    double precision, intent(out) :: val
    integer, intent(out) :: ierr
    integer :: ic

    ic = index(str, ':')
    if (ic > 0) then
      read(str(ic+1:), *, iostat=ierr) val
    else
      ierr = 1
    end if
  end subroutine extract_after_colon

end program scf_parser
