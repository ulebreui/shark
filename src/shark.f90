! SHARK program developed by Ugo Lebreuilly. The base hydro solver is largely inspired from DUMSPHERINO (Hennebelle 2021)
! It includes gas + dust + dust growth + self-gravity
program shark
 
  use parameters
  use commons
  implicit none
  integer::clock_rate, clock_max,t1, t2

  ! Hello message to the user
  call prompt

  ! Parameter reading
  call read_params

  if(nrestart>0) restarting=1
  ! Setup initialisation

  call setup

  call system_clock ( t1, clock_rate, clock_max )
  ! Actual time loop
  call time_loop

  call system_clock ( t2, clock_rate, clock_max )

  write ( *, * ) 'Elapsed real time ', real ( t2- t1 ) / real ( clock_rate )  

end program shark
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!Main routine of the code, this is the actual
!time loop were the integration is performed
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
subroutine time_loop
  use parameters
  use commons
  use units
  implicit none
  integer :: icount,i,iout,istep
  logical :: verbose,continue_sim,outputing
  integer::clock_rate, clock_max,t1,t2,t3,t4,t5

  icount = 0
  istep  = 0
  time   = 0.0d0

  ! We dump a first output corresponding to the ICs
  iout=1

  if(nrestart>0)  restarting=1
  if(restarting>0) iout = nrestart !First output to dump defined by nrestart

  if(nrestart>0) then 

    call restart(nrestart)


  endif


  continue_sim = .true.
  outputing    = .false.
  call setup_preloop ! Anything that must be done before the time loop and that is setup dependent

  call check_density_floor ! Warns if the density floor smallr is not negligible compared to the initial density



  !Actual time loop, continues until continue_sim=.false.

  call flag_continue(continue_sim)

  do while(continue_sim)

     verbose= .false.
     icount = icount+1
     istep  = istep+1

     if(restarting.eq.0) then
        call check_output(icount,iout,outputing,verbose)
     else

     endif
     
#if NDUST>0
     if(kernel_type>0) verbose=.true.
#endif     
     !Verify and dump output if needed

     if(verbose) then
        print *, "************************************************************************************"
        print *, "************************************************************************************"
        print *, "************************************************************************************"

        print *, 'Outputing the Time step : ', istep,' Output ', iout-1

        print *, "************************************************************************************"
        print *, "************************************************************************************"
        print *, "************************************************************************************"
        print *, 'time is     ', time
        print *, 'timestep is ', dt
        
     endif
     
     !Actual solving of equations
  
   ! print*,q(1,irhod(:))
   ! print*,q(1,irho)
   ! print*,q(1,ivdx(:))
   ! print*,q(1,ivx)
   ! print*,q(1,ivdy(:))
   ! print*,q(1,ivy)
   ! print*,q(1,ivdz(:))
   ! print*,q(1,ivz)


     call solve(verbose,outputing)

    restarting=0

     !New time
     !print*, 'dt=', dt
     time = time +dt
     call flag_continue(continue_sim)


  enddo
  !Last computation of primitive variables before dumping a last output
  call ctoprim
  !Final dump
  call output(iout)
          
  print *, "The simulation is over. Enjoy your results."


end subroutine time_loop

subroutine prompt
  USE OMP_LIB
  implicit none
    write ( *, * ) '-------------------------------------------------------------'
    write ( *, * ) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
    write ( *, * ) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
    write ( *, * ) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
    write ( *, * ) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
    write ( *, * ) '-------------------------------------------------------------'
    write ( *, * ) '  ssss hh   hh     aaa      rrrrrr   kk   kk                 '
    write ( *, * ) ' sss   hh   hh    aa aa     rr  rrr  kk  kk                  '
    write ( *, * ) '  sss  hhhhhhh   aaaaaaa    rrrrr    kk kk                   '
    write ( *, * ) '   sss hh   hh  aaa    aaa  rr  rr   kk  kk                  '
    write ( *, * ) ' ssss  hh   hh aaa      aaa rr    rr kk   kk                 '
    write ( *, * ) '-------------------------------------------------------------'
    write ( *, * ) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
    write ( *, * ) '!!!!!!!!!000!!!!!!!!!!DDD!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
    write ( *, * ) '!!!!!!!00!!000!!!!!!!!D!!DDD!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
    write ( *, * ) '!!!!!!!!!!!!000!!!!!!!D!!!!DDD!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
    write ( *, * ) '!!!!!!!!!!000!!!!!!!!!D!!!!!!D!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
    write ( *, * ) '!!!!!!!!!00!!!!!!!!!!!D!!!!!!D!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
    write ( *, * ) '!!!!!!!000!!!!!!!!!!!!D!!!DDD!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
    write ( *, * ) '!!!!!!00000000!!!!!!!!DDDD!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
    write ( *, * ) '-------------------------------------------------------------'
    write ( *, * ) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
    write ( *, * ) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!Ugo Lebreuilly            !!!!!!!'
    write ( *, * ) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!CEA SACLAY                !!!!!!!'
    write ( *, * ) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!ugo.lebreuilly@cea.fr     !!!!!!!'
    write ( *, * ) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
    write ( *, * ) '-------------------------------------------------------------'
    write ( *, * ) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
    write ( *, * ) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
    write ( *, * ) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
    write ( *, * ) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
    write ( *, * ) '------------------------------------------------------------'
    write ( *, * ) '                                  /'                                 
    write ( *, * ) '                               ,::|'
    write ( *, * ) '                             /::::|'
    write ( *, * ) '                            ,:::::\                                      _..'
    write ( *, * ) '         ____........-------,..:::::                                   -  /'
    write ( *, * ) ' _.--"""". . . .      .   .  .  .  ""`-._                            -  .;'
    write ( *, * ) '<. - :::::O......  ...   . . .. . .  .  .""--._                  ,- . .;'
    write ( *, * ) ' `-._  ` `":`:`:`::||||:::::::::::::::::.:. .  ""--._ ,/|     ,- .  .;'
    write ( *, * ) '     """_---       // :::.. ````:`:`::::::::::.:.:.:. .`-`._- .   .;'
    write ( *, * ) '         ""--.__      (       \               ` ``:`:``:::: .   .;'
    write ( *, * ) '                "\""--.:-.     `.                             .:'
    write ( *, * ) '                  \  /    `-._   `.""-----.,-..::(--"".\""`.  `:\'
    write ( *, * ) '                   `/         `-._ \          `-:\          `. `:\             '
    write ( *, * ) '                                   ""            "            `-._)            '


#if OPENMP==1
    write (*,*) ' You are using ',OMP_GET_MAX_THREADS(),' threads'
#endif    
end subroutine prompt



!Warns the user if the density floor smallr is too close to the initial gas density.
!When rho reaches smallr, ctoprim floors q(irho) but not u_prim(irho): mass and momentum are no longer conserved
!and the run can blow up (e.g. strong rarefactions in driven isothermal turbulence).
subroutine check_density_floor
  use parameters
  use commons
  implicit none
  integer  :: i
  real(dp) :: rho_min_ini

  if (smallr_warn <= 0.0d0) return

  rho_min_ini = huge(1.0d0)
  do i=1,ncells
    if (active_cell(i)==1) rho_min_ini = min(rho_min_ini,u_prim(i,irho))
  end do

  if (smallr > smallr_warn*rho_min_ini) then
    print *, '########################################################################################################################################'
    print *, 'WARNING: the density floor smallr = ',smallr,' is too close to the minimum initial gas density ',rho_min_ini
    print *, '         smallr/rho_min = ',smallr/rho_min_ini,' > smallr_warn = ',smallr_warn
    print *, '         Mass and momentum are not conserved in cells that reach the floor. Consider setting in &GRID_PARAMS:'
    print *, '         smallr = ',1.0d-10*rho_min_ini
    print *, '         (set smallr_warn <= 0 to disable this check)'
    print *, '########################################################################################################################################'
  end if

end subroutine check_density_floor
