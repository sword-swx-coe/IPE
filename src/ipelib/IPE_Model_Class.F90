!nm20240918 version 4 of IPE_Model_Class
!with separate subroutines for cold vs warm start

MODULE IPE_Model_Class

  USE IPE_Precision
  USE IPE_Constants_Dictionary, ONLY : NORTH, SOUTH
  USE IPE_Model_Parameters_Class
  USE IPE_Time_Class
  USE IPE_Grid_Class
  USE IPE_Neutrals_Class
  USE IPE_Forcing_Class
  USE IPE_Plasma_Class
  USE IPE_Electrodynamics_Class
  USE IPE_MPI_Layer_Class
  USE ipe_error_module

  USE COMIO

  use ModMile
  
  IMPLICIT NONE

  ! The IPE_Model serves as a wrapper for all of the underlying attributes.
  ! This class should be used to orchestrate model setup, updating, and
  ! breakdown. At this level, we define the API for interacting with the
  ! deeper attributes within IPE.

  TYPE IPE_Model

     TYPE( IPE_Time )              :: time_tracker
     TYPE( IPE_Model_Parameters )  :: parameters
     TYPE( IPE_Grid )              :: grid
     TYPE( IPE_Forcing )           :: forcing
     TYPE( IPE_Neutrals )          :: neutrals
     TYPE( IPE_Plasma )            :: plasma
     TYPE( IPE_Electrodynamics )   :: eldyn
     TYPE( IPE_MPI_Layer )         :: mpi_layer
     CLASS( COMIO_T ), ALLOCATABLE :: io

   CONTAINS

     PROCEDURE :: Build => Build_IPE_Model
     PROCEDURE :: Trash => Trash_IPE_Model

     PROCEDURE :: Update => Update_IPE_Model
     PROCEDURE :: Initialize => Initialize_IPE_Model
     PROCEDURE :: WriteStates => Write_IPE_State
     PROCEDURE :: Write2d => Write_IPE_2d
     PROCEDURE :: Read => Read_IPE_State

     ! logfile subroutines:
     PROCEDURE :: WriteLogfile => Write_IPE_Logfile
     PROCEDURE :: OpenLogfile => open_IPE_Logfile
     PROCEDURE :: CloseLogfile => close_IPE_Logfile

  END TYPE IPE_Model

  INTEGER, PARAMETER :: num_ion_densities = 9
  CHARACTER(LEN=*), DIMENSION(num_ion_densities), PARAMETER :: ion_densities = &
       (/ &
       "o_plus_density   ", &
       "h_plus_density   ", &
       "he_plus_density  ", &
       "n_plus_density   ", &
       "no_plus_density  ", &
       "o2_plus_density  ", &
       "n2_plus_density  ", &
       "o_plus_2D_density", &
       "o_plus_2P_density"  &
       /)

  INTEGER, PARAMETER :: num_ion_velocities = 3
  CHARACTER(LEN=*), DIMENSION(num_ion_velocities), PARAMETER :: ion_velocities = &
       (/ &
       "o_plus_velocity ", &
       "h_plus_velocity ", &
       "he_plus_velocity"  &
       /)

  INTEGER, PARAMETER :: num_plasma_datasets = 2
  CHARACTER(LEN=*), DIMENSION(num_plasma_datasets), PARAMETER :: plasma_datasets = &
       (/ &
       "ion_temperature     ", &
       "electron_temperature"  &
       /)

  INTEGER, PARAMETER :: num_apex_velocities = 3
  CHARACTER(LEN=*), DIMENSION(num_apex_velocities), PARAMETER :: apex_velocities = &
       (/ &
       "neutral_apex1_velocity", &
       "neutral_apex2_velocity", &
       "neutral_apex3_velocity"  &
       /)

  INTEGER, PARAMETER :: num_geo_datasets = 3
  CHARACTER(LEN=*), DIMENSION(num_geo_datasets), PARAMETER :: geo_datasets = &
       (/ &
       "neutral_geographic_velocity1", &
       "neutral_geographic_velocity2", &
       "neutral_geographic_velocity3"  &
       /)

  INTEGER, PARAMETER :: nCoords = 3
  CHARACTER(LEN=*), DIMENSION(nCoords), PARAMETER :: exb_geo = &
       (/ &
       "ExB_geographic_velocity_e", &
       "ExB_geographic_velocity_n", &
       "ExB_geographic_velocity_v"  &
       /)

  integer :: iLogFileUnit_ = 79

CONTAINS

  ! -------------------------------------------------------------------------
  ! -------------------------------------------------------------------------
  
  SUBROUTINE Build_IPE_Model( ipe, comm, rc )

    IMPLICIT NONE

    CLASS( IPE_Model ), INTENT(inout) :: ipe
    integer, OPTIONAL,  INTENT(in)    :: comm
    INTEGER, OPTIONAL,  INTENT(out)   :: rc

    ! Local
    INTEGER :: localrc

    IF (PRESENT(rc)) rc = IPE_SUCCESS

    CALL ipe % mpi_layer % Initialize( comm = comm )

    CALL ipe % parameters % Build( ipe % mpi_layer, rc=localrc )
    IF ( ipe_error_check( localrc, line=__LINE__, file=__FILE__, rc=rc ) ) &
         RETURN

    ! Initialize I/O
    IF ( ipe % mpi_layer % enabled ) THEN
       call COMIO_Create(ipe % io, COMIO_FMT_PNETCDF, &
            comm=ipe % mpi_layer % mpi_communicator, &
            info=ipe % mpi_layer % mpi_info, &
            rc=localrc)
       IF ( ipe_error_check( localrc, &
            msg="Failed to initialize I/O layer", &
            line=__LINE__, file=__FILE__, rc=rc ) ) RETURN
    ELSE
       call COMIO_Create(ipe % io, COMIO_FMT_PNETCDF, &
            rc=localrc)
       IF ( ipe_error_check( localrc, &
            msg="Failed to initialize I/O layer", &
            line=__LINE__, file=__FILE__, rc=rc ) ) RETURN
    END IF

    ! Initialize the clock
    CALL ipe % time_tracker % Build( &
         ipe % parameters % initial_timestamp, &
         ipe % mpi_layer % rank_id )

    ! ////// Forcing ////// !

    CALL ipe % forcing % Build( ipe % parameters, rc=localrc )
    IF ( ipe_error_check( localrc, msg="Failed to initialize model forcing", &
         line=__LINE__, file=__FILE__, rc=rc ) ) RETURN

    ! ////// grid ////// !

    CALL ipe % grid % Build( &
         ipe % io, &
         ipe % mpi_layer, &
         ipe % parameters, &
         rc=localrc )
    IF ( ipe_error_check( localrc, msg="Failed to initialize model grid", &
         line=__LINE__, file=__FILE__, rc=rc ) ) RETURN

    ! ////// neutrals ////// !

    CALL ipe % neutrals % Build( &
         nFluxtube = ipe % grid % nFluxTube, &
         NLP = ipe % grid % NLP, &
         NMP = ipe % grid % NMP, &
         mp_low = ipe % mpi_layer % mp_low, &
         mp_high = ipe % mpi_layer % mp_high, &
         parameters = ipe % parameters, &
         rc = localrc )
    IF ( ipe_error_check( localrc, msg="Failed to initialize neutrals", &
         line=__LINE__, file=__FILE__, rc=rc ) ) RETURN

    ! ////// electric field /////// !

    CALL ipe % eldyn % Build( &
         nFluxTube = ipe % grid % nFluxTube,&
         NLP = ipe % grid % NLP, &
         NMP = ipe % grid % NMP, &
         dynamo = ipe % parameters % dynamo_efield, &
         mp_low = ipe % mpi_layer % mp_low, &
         mp_high = ipe % mpi_layer % mp_high, &
         halo = ipe % mpi_layer % mp_halo_size, &
         parameters = ipe % parameters, &
         rc = localrc )
    IF ( ipe_error_check( localrc, &
         msg="Failed to initialize electrodynamics", &
         line=__LINE__, file=__FILE__, rc=rc ) ) RETURN

    ! ////// plasma ////// !

    CALL ipe % plasma % Build( &
         nFluxTube = ipe % grid % nFluxTube, &
         NLP       = ipe % grid % NLP, &
         NMP       = ipe % grid % NMP, &
         mp_low    = ipe % mpi_layer % mp_low, &
         mp_high   = ipe % mpi_layer % mp_high, &
         halo      = ipe % mpi_layer % mp_halo_size, &
         rc        = localrc )
    IF ( ipe_error_check( localrc, msg="Failed to initialize plasma", &
         line=__LINE__, file=__FILE__, rc=rc ) ) RETURN

    call ipe % openLogFile(localrc)
    
  END SUBROUTINE Build_IPE_Model

  ! -------------------------------------------------------------------------
  ! -------------------------------------------------------------------------

  SUBROUTINE Trash_IPE_Model( ipe, rc )

    IMPLICIT NONE
    
    CLASS( IPE_Model ), INTENT(inout) :: ipe
    INTEGER, OPTIONAL,  INTENT(out)   :: rc
    
    INTEGER :: localrc

    IF ( PRESENT( rc ) ) rc = IPE_SUCCESS

    CALL ipe % forcing  % Trash( rc=localrc )
    IF ( ipe_error_check( localrc, msg="Failed to shutdown forcing", &
         line=__LINE__, file=__FILE__, rc=rc ) ) RETURN
    CALL ipe % grid     % Trash( rc=localrc )
    IF ( ipe_error_check( localrc, msg="Failed to shutdown grid", &
         line=__LINE__, file=__FILE__, rc=rc ) ) RETURN
    CALL ipe % neutrals % Trash( rc=localrc )
    IF ( ipe_error_check( localrc, msg="Failed to shutdown neutrals", &
         line=__LINE__, file=__FILE__, rc=rc ) ) RETURN
    CALL ipe % plasma   % Trash( rc=localrc )
    IF ( ipe_error_check( localrc, msg="Failed to shutdown plasma", &
         line=__LINE__, file=__FILE__, rc=rc ) ) RETURN
    CALL ipe % eldyn    % Trash( rc=localrc )
    IF ( ipe_error_check( localrc, msg="Failed to shutdown electrodynamics", &
         line=__LINE__, file=__FILE__, rc=rc ) ) RETURN

    call ipe % closeLogFile(localrc)
    
    CALL ipe % io % Shutdown( )

    CALL ipe % mpi_layer % Finalize( )

  END SUBROUTINE Trash_IPE_Model

  ! -------------------------------------------------------------------------
  ! -------------------------------------------------------------------------

  SUBROUTINE Update_IPE_Model( ipe, t0, t1, rc )

    IMPLICIT NONE

    CLASS( IPE_Model ),   INTENT(inout) :: ipe
    REAL(prec), OPTIONAL, INTENT(in)    :: t0, t1
    INTEGER, OPTIONAL,    INTENT(out)   :: rc

    ! Local
    INTEGER    :: i, nSteps, localrc

    IF ( PRESENT( rc ) ) rc = IPE_SUCCESS

    IF ( PRESENT( t0 ) .AND. PRESENT(t1) ) THEN
       nSteps = INT((t1-t0)/ipe % parameters % time_step)
    ELSE
       nSteps = 1
    ENDIF

    DO i = 1, nSteps

#ifdef HAVE_MILE
       if (useMile) then
          call IEModel_ % time_ymdhms( &
               ipe % time_tracker % year, &
               ipe % time_tracker % month, &
               ipe % time_tracker % day, &
               ipe % time_tracker % hour, &
               ipe % time_tracker % minute, &
               0)
       endif
#endif
       
       call ipe % forcing % Update_Current_Index( &
            ipe % parameters, &
            ipe % time_tracker, &
            rc = localrc )
       IF ( ipe_error_check( &
            localrc, msg="Failed to update driver index", &
            line=__LINE__, file=__FILE__, rc=rc ) ) RETURN

       CALL ipe % neutrals % Update( &
            ipe % parameters, &
            ipe % grid, &
            ipe % time_tracker, &
            ipe % forcing, &
            ipe % mpi_layer, &
            ipe % parameters % vertical_wind_limit, &
            rc = localrc )
       IF ( ipe_error_check( localrc, msg="Failed to update neutrals", &
            line=__LINE__, file=__FILE__, rc=rc ) ) RETURN

       CALL ipe % eldyn % Update( &
            ipe % parameters, &
            ipe % grid, &
            ipe % forcing, &
            ipe % time_tracker, &
            ipe % plasma, &
            ipe % mpi_layer, &
            rc = localrc )
       IF ( ipe_error_check( localrc, msg="Failed to update electrodynamics", &
            line=__LINE__, file=__FILE__, rc=rc ) ) RETURN

       CALL ipe % plasma % Update( &
            ipe % grid, &
            ipe % neutrals, &
            ipe % forcing, &
            ipe % time_tracker, &
            ipe % mpi_layer, &
            ipe % eldyn % v_ExB_apex, &
            ipe % parameters % time_step, &
            ipe % parameters % colfac, &
            ipe % parameters % hpeq, &
            ipe % parameters % transport_highlat_lp, &
            ipe % parameters % perp_transport_max_lp, &
            rc = localrc )
       IF ( ipe_error_check( localrc, msg="Failed to update plasma", &
            line=__LINE__, file=__FILE__, rc=rc ) ) RETURN

       ! Write a logfile to keep track of some large-scale quantities:
       call ipe % WriteLogfile( rc )

       ! Update the timer
       CALL ipe % time_tracker % Increment( ipe % parameters % time_step )
       
    ENDDO

  END SUBROUTINE Update_IPE_Model

  ! -------------------------------------------------------------------------
  ! -------------------------------------------------------------------------

  SUBROUTINE Initialize_IPE_Model( ipe, filename, rc )

    IMPLICIT NONE

    CLASS( IPE_Model ), INTENT(inout) :: ipe
    CHARACTER(*),       INTENT(in)    :: filename
    INTEGER, OPTIONAL,  INTENT(out)   :: rc

    ! Local
    INTEGER :: localrc

    ! Begin
    IF (PRESENT(rc)) rc = IPE_SUCCESS

    CALL ipe % Read( filename, rc=localrc )
    IF ( ipe_error_check( localrc, &
         msg="Failed to read file " // filename, &
         line=__LINE__, file=__FILE__, rc=rc ) ) RETURN

    CALL ipe % plasma % Calculate_Field_Line_Integrals( &
         ipe % grid, &
         ipe % neutrals, &
         ipe % parameters % colfac, &
         ipe % mpi_layer )

  END SUBROUTINE Initialize_IPE_Model

  ! -------------------------------------------------------------------------
  ! -------------------------------------------------------------------------

  SUBROUTINE Read_IPE_State( ipe, filename, rc )

    IMPLICIT NONE

    CLASS( IPE_Model ), INTENT(inout) :: ipe
    CHARACTER(*),       INTENT(in)    :: filename
    INTEGER, OPTIONAL,  INTENT(out)   :: rc

    ! Local variables
    logical :: is_cold_start
    integer :: localrc

    IF ( PRESENT( rc ) ) rc = IPE_FAILURE

    ! Determine initialization type from parameters
    IF (ipe % parameters % read_apex_neutrals) THEN
      is_cold_start = .false.
    else
      is_cold_start = .true.
    endif

    IF ( ipe % mpi_layer % rank_id == 0 ) &
      write(*,*) ' -> Checking for cold start : ', is_cold_start

    if (is_cold_start) then
       call Cold_Start_Initialize(ipe, localrc)
    else
       call Warm_Start_Initialize(ipe, filename, localrc)
    endif !is_cold_start
        
    if (present(rc)) rc = localrc
    
  END SUBROUTINE Read_IPE_State

  ! -------------------------------------------------------------------------
  ! -------------------------------------------------------------------------

  SUBROUTINE Cold_Start_Initialize(ipe, rc)

    IMPLICIT NONE

    CLASS( IPE_Model ), INTENT(inout) :: ipe
    INTEGER, OPTIONAL,  INTENT(out)   :: rc

    ! Local variables
    INTEGER :: item

    IF ( PRESENT( rc ) ) rc = IPE_FAILURE

    IF ( ipe % mpi_layer % rank_id == 0 ) THEN
       PRINT*, '  initializing ipe profiles for cold start'
    ENDIF

    ! --  set up neutral datasets if requested
    !IF ( ipe % mpi_layer % rank_id == 0 ) 
    !print*, ' neutral properties'
    IF( ipe % parameters % read_apex_neutrals )THEN
      call Initialize_Neutral_Properties(ipe)
    END IF !( ipe % parameters % read_apex_neutrals )THEN

    ! (1) Set up individual datasets: plasma
    call Initialize_Plasma_Temperatures(ipe)

    ! -- Ion densities
    ! Cold start densities
    itemLoop1: DO item = 1, num_ion_densities
      ipe % plasma % ion_densities(item,:,:,:) = 1.0e6
    END DO itemLoop1

    ! -- Ion velocities
    ! Initialize ion velocities
    call Initialize_Ion_Velocities(ipe)

    ! -- (2) Compute plasma electron density from ion densities
    ipe % plasma % electron_density2(:,:,:) = &
         SUM(ipe % plasma % ion_densities(1:9, :, :, :), dim=1)

    ! set up neutral velocities on geographic grid, if requested
    IF( ipe % parameters % read_geographic_neutrals )THEN
      itemLoop2: DO item = 1, num_geo_datasets
        ipe % neutrals % velocity_geographic(item,:,:,:) = 10.0
      END DO itemLoop2
    END IF

    ! set up initial profiles finished succesfully
    IF ( PRESENT( rc ) ) rc = IPE_SUCCESS

    IF ( ipe % mpi_layer % rank_id == 0 ) &
         print*, 'sub-ipe_initialization for cold start finished'
    
  END SUBROUTINE Cold_Start_Initialize

  ! -------------------------------------------------------------------------
  ! -------------------------------------------------------------------------

  subroutine Initialize_Ion_Velocities(ipe)
  
    IMPLICIT NONE
  
    class(IPE_Model), intent(inout) :: ipe
    !local
    integer :: item
        
        do item = 1, NUM_ION_VELOCITIES
            ipe%plasma%ion_velocities(item,:,:,:) = 10.0
        end do
  end subroutine Initialize_Ion_Velocities

  ! -------------------------------------------------------------------------
  ! -------------------------------------------------------------------------

  subroutine Initialize_Plasma_Temperatures(ipe)
  
    IMPLICIT NONE
  
    class(IPE_Model), intent(inout) :: ipe

    ipe % plasma % ion_temperature(:,:,:) = 1800.0
    ipe % plasma % electron_temperature(:,:,:) = 3000.0

  end subroutine Initialize_Plasma_Temperatures

  ! -------------------------------------------------------------------------
  ! -------------------------------------------------------------------------

  subroutine Initialize_Neutral_Properties(ipe)
     IMPLICIT NONE
  
    class(IPE_Model), intent(inout) :: ipe
    !local
    integer :: item

    !o_density
    ipe % neutrals % oxygen(:,:,:) = 1.0E+11

    !h_density
    ipe % neutrals % hydrogen(:,:,:) = 1.0E+5

    !he_density
    ipe % neutrals % helium(:,:,:) = 1.0E+5
      
    !n_density
    ipe % neutrals % nitrogen(:,:,:) = 1.0E+5
    
    !o2_density
    ipe % neutrals % molecular_oxygen(:,:,:) = 1.0E+10
     
    !n2_density
    ipe % neutrals % molecular_nitrogen(:,:,:) = 1.0E+11
      

    !neutral_temperature
    !IF ( ipe % mpi_layer % rank_id == 0 ) 
    !print*, ' neutral temperature'
    ipe % neutrals % temperature(:,:,:) = 600.0

    ! set up neutral velocities on apex grid
    !IF ( ipe % mpi_layer % rank_id == 0 ) 
    !print*, ' neutral wind apex'
    itemLoop: DO item = 1, num_apex_velocities
      ipe % neutrals % velocity_apex(item,:,:,:) = 10.0
    END DO itemLoop
 
  END subroutine Initialize_Neutral_Properties !(ipe)

  ! -------------------------------------------------------------------------
  ! -------------------------------------------------------------------------

  SUBROUTINE Warm_Start_Initialize(ipe, filename, rc)  

    IMPLICIT NONE

    CLASS( IPE_Model ), INTENT(inout) :: ipe
    CHARACTER(*),       INTENT(in)    :: filename
    INTEGER, OPTIONAL,  INTENT(out)   :: rc

 
!    INTEGER, PARAMETER :: num_ion_densities = 9
!    CHARACTER(LEN=*), DIMENSION(num_ion_densities), PARAMETER :: ion_densities = &
!      (/ &
!        "o_plus_density   ", &
!        "h_plus_density   ", &
!        "he_plus_density  ", &
!        "n_plus_density   ", &
!        "no_plus_density  ", &
!        "o2_plus_density  ", &
!        "n2_plus_density  ", &
!        "o_plus_2D_density", &
!        "o_plus_2P_density"  &
!      /)

!    INTEGER, PARAMETER :: num_ion_velocities = 3
!    CHARACTER(LEN=*), DIMENSION(num_ion_velocities), PARAMETER :: ion_velocities = &
!      (/ &
!        "o_plus_velocity ", &
!        "h_plus_velocity ", &
!        "he_plus_velocity"  &
!      /)

!    INTEGER, PARAMETER :: num_plasma_datasets = 2
!    CHARACTER(LEN=*), DIMENSION(num_plasma_datasets), PARAMETER :: plasma_datasets = &
!      (/ &
!        "ion_temperature     ", &
!        "electron_temperature"  &
!      /)

!    INTEGER, PARAMETER :: num_apex_velocities = 3
!    CHARACTER(LEN=*), DIMENSION(num_apex_velocities), PARAMETER :: apex_velocities = &
!      (/ &
!        "neutral_apex1_velocity", &
!        "neutral_apex2_velocity", &
!        "neutral_apex3_velocity"  &
!      /)


!    INTEGER, PARAMETER :: num_geo_datasets = 3
!    CHARACTER(LEN=*), DIMENSION(num_geo_datasets), PARAMETER :: geo_datasets = &
!      (/ &
!        "neutral_geographic_velocity1", &
!        "neutral_geographic_velocity2", &
!        "neutral_geographic_velocity3"  &
!      /)

    ! Local
    INTEGER :: item

    ! Begin
    IF ( PRESENT( rc ) ) rc = IPE_FAILURE

    IF( ipe % mpi_layer % rank_id == 0 )THEN
      write(*,*) '> Reading output file : '//TRIM(filename)
    ENDIF

    ! Open HDF5 input file
    CALL ipe % io % open(filename, "r")
    IF (ipe % io % err % check(msg="Failed to open file "//filename, &
      file=__FILE__, line=__LINE__)) RETURN

    ! Setup common data decomposition for datasets
    CALL ipe % io % domain( (/ ipe % grid % nFluxtube, ipe % grid % NLP, ipe % grid % NMP /), &
      (/ 1, 1, ipe % mpi_layer % mp_low /), &
      (/ ipe % grid % nFluxtube, ipe % grid % NLP, ipe % mpi_layer % mp_high - ipe % mpi_layer % mp_low + 1 /) )
    IF (ipe % io % err % check(msg="Failed to setup I/O data decomposition", &
      file=__FILE__, line=__LINE__)) RETURN

    ! Read individual datasets
    ! -- Ion densities
    DO item = 1, num_ion_densities
      CALL ipe % io % read(ion_densities(item), &
        ipe % plasma % ion_densities(item,:,:,       &
        ipe % mpi_layer % mp_low:ipe % mpi_layer % mp_high))
      IF (ipe % io % err % check(msg="Failed to read dataset "//ion_densities(item), &
        file=__FILE__, line=__LINE__)) RETURN
    END DO
    ! -- Ion velocities
    DO item = 1, num_ion_velocities
      CALL ipe % io % read(ion_velocities(item), &
        ipe % plasma % ion_velocities(item,:,:,        &
        ipe % mpi_layer % mp_low:ipe % mpi_layer % mp_high))
      IF (ipe % io % err % check(msg="Failed to read dataset "//ion_velocities(item), &
        file=__FILE__, line=__LINE__)) RETURN
    END DO
    ! -- Plasma temperatures
    DO item = 1, num_plasma_datasets
      SELECT CASE (item)
      CASE (1)
        CALL ipe % io % read(plasma_datasets(item), &
          ipe % plasma % ion_temperature(:,:,            &
          ipe % mpi_layer % mp_low:ipe % mpi_layer % mp_high))
        IF (ipe % io % err % check(msg="Failed to read dataset "//plasma_datasets(item), &
          file=__FILE__, line=__LINE__)) RETURN
      CASE (2)
        CALL ipe % io % read(plasma_datasets(item), &
          ipe % plasma % electron_temperature(:,:,            &
          ipe % mpi_layer % mp_low:ipe % mpi_layer % mp_high))
        IF (ipe % io % err % check(msg="Failed to read dataset "//plasma_datasets(item), &
          file=__FILE__, line=__LINE__)) RETURN
      END SELECT
    END DO

    ! -- Compute plasma electron density from ion densities
    ipe % plasma % electron_density2(:,:,ipe % mpi_layer % mp_low:ipe % mpi_layer % mp_high) = &
      SUM(ipe % plasma % ion_densities(1:9, :, :, ipe % mpi_layer % mp_low:ipe % mpi_layer % mp_high), dim=1)

    ! -- Read neutral datasets if requested
    IF( ipe % parameters % read_apex_neutrals )THEN
      CALL ipe % io % read("o_density", &
        ipe % neutrals % oxygen(:,:,                &
        ipe % mpi_layer % mp_low:ipe % mpi_layer % mp_high))
      IF (ipe % io % err % check(msg="Failed to read dataset o_density", &
        file=__FILE__, line=__LINE__)) RETURN

      CALL ipe % io % read("h_density", &
        ipe % neutrals % hydrogen(:,:,              &
        ipe % mpi_layer % mp_low:ipe % mpi_layer % mp_high))
      IF (ipe % io % err % check(msg="Failed to read dataset h_density", &
        file=__FILE__, line=__LINE__)) RETURN

      CALL ipe % io % read("he_density", &
        ipe % neutrals % helium(:,:,                 &
        ipe % mpi_layer % mp_low:ipe % mpi_layer % mp_high))
      IF (ipe % io % err % check(msg="Failed to read dataset he_density", &
        file=__FILE__, line=__LINE__)) RETURN

      CALL ipe % io % read("n_density", &
        ipe % neutrals % nitrogen(:,:,              &
        ipe % mpi_layer % mp_low:ipe % mpi_layer % mp_high))
      IF (ipe % io % err % check(msg="Failed to read dataset n_density", &
        file=__FILE__, line=__LINE__)) RETURN

      CALL ipe % io % read("o2_density", &
        ipe % neutrals % molecular_oxygen(:,:,       &
        ipe % mpi_layer % mp_low:ipe % mpi_layer % mp_high))
      IF (ipe % io % err % check(msg="Failed to read dataset o2_density", &
        file=__FILE__, line=__LINE__)) RETURN

      CALL ipe % io % read("n2_density", &
        ipe % neutrals % molecular_nitrogen(:,:,       &
        ipe % mpi_layer % mp_low:ipe % mpi_layer % mp_high))
      IF (ipe % io % err % check(msg="Failed to read dataset n2_density", &
        file=__FILE__, line=__LINE__)) RETURN

      CALL ipe % io % read("neutral_temperature", &
        ipe % neutrals % temperature(:,:,                     &
        ipe % mpi_layer % mp_low:ipe % mpi_layer % mp_high))
      IF (ipe % io % err % check(msg="Failed to read dataset neutral_temperature", &
        file=__FILE__, line=__LINE__)) RETURN

      ! Read neutral velocities on apex grid
      DO item = 1, num_apex_velocities
        CALL ipe % io % read(apex_velocities(item), &
          ipe % neutrals % velocity_apex(item,:,:,         &
          ipe % mpi_layer % mp_low:ipe % mpi_layer % mp_high))
        IF (ipe % io % err % check(msg="Failed to read dataset "//apex_velocities(item), &
          file=__FILE__, line=__LINE__)) RETURN
      END DO
    END IF

    ! Read neutral velocities on geographic grid, if requested
    IF( ipe % parameters % read_geographic_neutrals )THEN
      DO item = 1, num_geo_datasets
        CALL ipe % io % read(geo_datasets(item), &
          ipe % neutrals % velocity_geographic(item,:,:, &
          ipe % mpi_layer % mp_low:ipe % mpi_layer % mp_high))
        IF (ipe % io % err % check(msg="Failed to read dataset "//geo_datasets(item), &
          file=__FILE__, line=__LINE__)) RETURN
      END DO
    END IF

    ! Close HDF5 file
    CALL ipe % io % close()
    IF (ipe % io % err % check(msg="Failed to close file "//filename, &
      file=__FILE__, line=__LINE__)) RETURN

    IF ( PRESENT( rc ) ) rc = IPE_SUCCESS
   END SUBROUTINE Warm_Start_Initialize !(ipe, filename, rc)  


  ! -------------------------------------------------------------------------
  ! -------------------------------------------------------------------------

  SUBROUTINE Write_IPE_2d( ipe, rc )

    IMPLICIT NONE

    CLASS( IPE_Model ), INTENT(inout) :: ipe
    INTEGER, OPTIONAL,  INTENT(out)   :: rc

    ! Local
    CHARACTER(215)  :: filename
    INTEGER, PARAMETER :: num_groups = 1
    CHARACTER(LEN=*), DIMENSION(num_groups), PARAMETER :: groups = (/ "apex" /)

    INTEGER :: item
    CHARACTER(LEN=28) :: dset_name

    ! Begin

    IF ( PRESENT( rc ) ) rc = IPE_FAILURE

    filename = "ipe_2d." // &
               ipe % time_tracker % DateStamp ( ) // &
               ipe % parameters % file_extension

    IF( ipe % mpi_layer % rank_id == 0 )THEN
      write(*,*) '-> Writing output file : '//TRIM(filename)
    ENDIF

    ! Create HDF5 input file
    CALL ipe % io % open(filename, "c")
    IF (ipe % io % err % check(msg="Unable to open file "//filename, &
      file=__FILE__, line=__LINE__)) RETURN

    ! Setup common data decomposition for datasets
    CALL ipe % io % domain( &
         (/ ipe % grid % NLP, ipe % grid % NMP /), &
         (/ 1, ipe % mpi_layer % mp_low /), &
         (/ ipe % grid % NLP, ipe % mpi_layer % mp_high - ipe % mpi_layer % mp_low + 1 /) )
    IF (ipe % io % err % check(msg = &
         "Failed to setup I/O data decomposition", &
         file=__FILE__, line=__LINE__)) RETURN

    ! Write out electric field stuff:
    CALL ipe % io % write("ElectricPotential", &
        ipe % eldyn % electric_potential(1:ipe % grid % NLP, ipe % mpi_layer % mp_low:ipe % mpi_layer % mp_high, NORTH))
    IF (ipe % io % err % check(msg="Unable to write dataset ElectricPotential", &
        file=__FILE__, line=__LINE__)) RETURN
    ! Southern-hemisphere footpoint slot of the same potential [V]
    ! (electric_potential(:,:,SOUTH)); equal to ElectricPotential when
    ! exb_hemispheric = 0. Lets NH/SH potential asymmetry be diagnosed directly.
    CALL ipe % io % write("ElectricPotential_S", &
        ipe % eldyn % electric_potential(1:ipe % grid % NLP, ipe % mpi_layer % mp_low:ipe % mpi_layer % mp_high, SOUTH))
    IF (ipe % io % err % check(msg="Unable to write dataset ElectricPotential_S", &
        file=__FILE__, line=__LINE__)) RETURN
    CALL ipe % io % write("ExB_apex_e1_N", &
        ipe % eldyn % v_ExB_apex(1, 1:ipe % grid % NLP, ipe % mpi_layer % mp_low:ipe % mpi_layer % mp_high, NORTH))
    IF (ipe % io % err % check(msg="Unable to write dataset ExB_apex_e1_N", &
        file=__FILE__, line=__LINE__)) RETURN
    CALL ipe % io % write("ExB_apex_e2_N", &
        ipe % eldyn % v_ExB_apex(2, 1:ipe % grid % NLP, ipe % mpi_layer % mp_low:ipe % mpi_layer % mp_high, NORTH))
    IF (ipe % io % err % check(msg="Unable to write dataset ExB_apex_e2_N", &
        file=__FILE__, line=__LINE__)) RETURN
    ! Southern-hemisphere leg of the apex ExB drift [m/s], same components as
    ! ExB_apex_e1_N/ExB_apex_e2_N (v_ExB_apex(1:2,...,SOUTH)); equal to them when
    ! exb_hemispheric = 0.
    CALL ipe % io % write("ExB_apex_e1_S", &
        ipe % eldyn % v_ExB_apex(1, 1:ipe % grid % NLP, ipe % mpi_layer % mp_low:ipe % mpi_layer % mp_high, SOUTH))
    IF (ipe % io % err % check(msg="Unable to write dataset ExB_apex_e1_S", &
        file=__FILE__, line=__LINE__)) RETURN
    CALL ipe % io % write("ExB_apex_e2_S", &
        ipe % eldyn % v_ExB_apex(2, 1:ipe % grid % NLP, ipe % mpi_layer % mp_low:ipe % mpi_layer % mp_high, SOUTH))
    IF (ipe % io % err % check(msg="Unable to write dataset ExB_apex_e2_S", &
        file=__FILE__, line=__LINE__)) RETURN

    CALL ipe % io % write("EFlux", &
        ipe % plasma % aurora_eflux2d(1:ipe % grid % NLP, ipe % mpi_layer % mp_low:ipe % mpi_layer % mp_high))
    IF (ipe % io % err % check(msg="Unable to write dataset Eflux", &
        file=__FILE__, line=__LINE__)) RETURN
    CALL ipe % io % write("AveE", &
        ipe % plasma % aurora_avee2d(1:ipe % grid % NLP, ipe % mpi_layer % mp_low:ipe % mpi_layer % mp_high))
    IF (ipe % io % err % check(msg="Unable to write dataset AveE", &
        file=__FILE__, line=__LINE__)) RETURN
    ! Southern-hemisphere foot-point drivers:
    CALL ipe % io % write("EFlux_S", &
        ipe % plasma % aurora_eflux2d_s(1:ipe % grid % NLP, ipe % mpi_layer % mp_low:ipe % mpi_layer % mp_high))
    IF (ipe % io % err % check(msg="Unable to write dataset EFlux_S", &
        file=__FILE__, line=__LINE__)) RETURN
    CALL ipe % io % write("AveE_S", &
        ipe % plasma % aurora_avee2d_s(1:ipe % grid % NLP, ipe % mpi_layer % mp_low:ipe % mpi_layer % mp_high))
    IF (ipe % io % err % check(msg="Unable to write dataset AveE_S", &
        file=__FILE__, line=__LINE__)) RETURN

    ! Close HDF5 file
    CALL ipe % io % close()
    IF (ipe % io % err % check(msg="Unable to close file "//filename, &
      file=__FILE__, line=__LINE__)) RETURN

    IF ( PRESENT( rc ) ) rc = IPE_SUCCESS

  end subroutine Write_IPE_2d

  ! -------------------------------------------------------------------------
  ! -------------------------------------------------------------------------

  SUBROUTINE Write_IPE_State( ipe, rc )

    IMPLICIT NONE

    CLASS( IPE_Model ), INTENT(inout) :: ipe
    INTEGER, OPTIONAL,  INTENT(out)   :: rc

    ! Local
    CHARACTER(215)  :: filename
    INTEGER, PARAMETER :: num_groups = 1
    CHARACTER(LEN=*), DIMENSION(num_groups), PARAMETER :: groups = (/"apex"/)

    !INTEGER, PARAMETER :: num_ion_densities = 9
    !CHARACTER(LEN=*), DIMENSION(num_ion_densities), PARAMETER :: ion_densities = &
    !  (/ &
    !    "o_plus_density   ", &
    !    "h_plus_density   ", &
    !    "he_plus_density  ", &
    !    "n_plus_density   ", &
    !    "no_plus_density  ", &
    !    "o2_plus_density  ", &
    !    "n2_plus_density  ", &
    !    "o_plus_2D_density", &
    !    "o_plus_2P_density"  &
    !  /)

    !INTEGER, PARAMETER :: num_ion_velocities = 3
    !CHARACTER(LEN=*), DIMENSION(num_ion_velocities), PARAMETER :: ion_velocities = &
    !  (/ &
    !    "o_plus_velocity ", &
    !    "h_plus_velocity ", &
    !    "he_plus_velocity"  &
    !  /)

    !INTEGER, PARAMETER :: num_plasma_datasets = 2
    !CHARACTER(LEN=*), DIMENSION(num_plasma_datasets), PARAMETER :: plasma_datasets = &
    !  (/ &
    !    "ion_temperature     ", &
    !    "electron_temperature"  &
    !  /)

    !INTEGER, PARAMETER :: num_apex_velocities = 3
    !CHARACTER(LEN=*), DIMENSION(num_apex_velocities), PARAMETER :: apex_velocities = &
    !  (/ &
    !    "neutral_apex1_velocity", &
    !    "neutral_apex2_velocity", &
    !    "neutral_apex3_velocity"  &
    !  /)

    !INTEGER, PARAMETER :: num_geo_datasets = 3
    !CHARACTER(LEN=*), DIMENSION(num_geo_datasets), PARAMETER :: geo_datasets = &
    !  (/ &
    !    "neutral_geographic_velocity1", &
    !    "neutral_geographic_velocity2", &
    !    "neutral_geographic_velocity3"  &
    !  /)

    INTEGER :: item
    CHARACTER(LEN=28) :: dset_name

    integer :: nAlts, nLats, nMltsTotal, iMltLow, iMltHigh
    
    ! Begin

    IF ( PRESENT( rc ) ) rc = IPE_FAILURE

    filename = TRIM(ipe % parameters % file_prefix) // &
               ipe % time_tracker % DateStamp ( ) // &
               ipe % parameters % file_extension

    IF( ipe % mpi_layer % rank_id == 0 )THEN
      write(*,*) '-> Writing output file : '//TRIM(filename)
    ENDIF

    nAlts = ipe % grid % nFluxtube
    nLats = ipe % grid % NLP
    nMltsTotal = ipe % grid % NMP
    iMltLow = ipe % mpi_layer % mp_low
    iMltHigh = ipe % mpi_layer % mp_high
    
    ! Create HDF5 input file
    CALL ipe % io % open(filename, "c")
    IF (ipe % io % err % check(msg="Unable to open file "//filename, &
      file=__FILE__, line=__LINE__)) RETURN
     
    ! Setup common data decomposition for datasets
    CALL ipe % io % domain( (/ nAlts, nLats, nMltsTotal /), &
      (/ 1, 1, iMltLow /), &
      (/ nAlts, nLats, iMltHigh - iMltLow + 1 /) )
    IF (ipe % io % err % check(msg="Failed to setup I/O data decomposition", &
      file=__FILE__, line=__LINE__)) RETURN

    ! Write individual datasets
    ! -- Ion densities
    DO item = 1, num_ion_densities
       CALL ipe % io % write(ion_densities(item), &
            ipe % plasma % ion_densities(item, :, :, iMltLow:iMltHigh))
       IF (ipe % io % err % check( &
            msg = "Unable to write dataset " // ion_densities(item), &
            file=__FILE__, line=__LINE__)) RETURN
    END DO
    ! -- Ion velocities
    DO item = 1, num_ion_velocities
       CALL ipe % io % write(ion_velocities(item), &
            ipe % plasma % ion_velocities(item, :, :, iMltLow:iMltHigh))
       IF (ipe % io % err % check( &
            msg="Unable to write dataset " // ion_velocities(item), &
            file=__FILE__, line=__LINE__)) RETURN
    END DO

    ! -- ExB drift in geographic coordinates
    do item = 1, nCoords
       CALL ipe % io % write(exb_geo(item), &
            ipe % eldyn % v_ExB_geographic(item,:,:, iMltLow:iMltHigh))
    enddo
    
    ! -- Plasma temperatures
    DO item = 1, num_plasma_datasets
       SELECT CASE (item)
       CASE (1)
          CALL ipe % io % write(plasma_datasets(item), &
               ipe % plasma % ion_temperature(:, :, iMltLow:iMltHigh))
          IF (ipe % io % err % check( &
               msg = "Unable to write dataset " // plasma_datasets(item), &
               file=__FILE__, line=__LINE__)) RETURN
       CASE (2)
          CALL ipe % io % write(plasma_datasets(item), &
               ipe % plasma % electron_temperature(:,:, iMltLow:iMltHigh))
          IF (ipe % io % err % check( &
               msg = "Unable to write dataset " // plasma_datasets(item), &
               file=__FILE__, line=__LINE__)) RETURN
       END SELECT
    END DO

    ! -- Write neutral datasets if requested
    IF (ipe % parameters % write_apex_neutrals) THEN

       dset_name = "o_density"
       CALL ipe % io % write(dset_name, &
            ipe % neutrals % oxygen(:, :, iMltLow:iMltHigh))
       IF (ipe % io % err % check( &
            msg="Unable to write dataset "//dset_name, &
            file=__FILE__, line=__LINE__)) RETURN

       dset_name = "h_density"
       CALL ipe % io % write(dset_name, &
            ipe % neutrals % hydrogen(:, :, iMltLow:iMltHigh))
       IF (ipe % io % err % check( &
            msg="Unable to write dataset "//dset_name, &
            file=__FILE__, line=__LINE__)) RETURN

       dset_name = "he_density"
       CALL ipe % io % write(dset_name, &
            ipe % neutrals % helium(:, :, iMltLow:iMltHigh))
       IF (ipe % io % err % check( &
            msg="Unable to write dataset "//dset_name, &
            file=__FILE__, line=__LINE__)) RETURN

       dset_name = "n_density"
       CALL ipe % io % write(dset_name, &
            ipe % neutrals % nitrogen(:, :, iMltLow:iMltHigh))
       IF (ipe % io % err % check( &
            msg="Unable to write dataset "//dset_name, &
            file=__FILE__, line=__LINE__)) RETURN

       dset_name = "o2_density"
       CALL ipe % io % write(dset_name,    &
            ipe % neutrals % molecular_oxygen(:, :, iMltLow:iMltHigh))
       IF (ipe % io % err % check( &
            msg="Unable to write dataset "//dset_name, &
            file=__FILE__, line=__LINE__)) RETURN

       dset_name = "n2_density"
       CALL ipe % io % write(dset_name,      &
            ipe % neutrals % molecular_nitrogen(:, :, iMltLow:iMltHigh))
       IF (ipe % io % err % check( &
            msg="Unable to write dataset "//dset_name, &
            file=__FILE__, line=__LINE__)) RETURN

       dset_name = "neutral_temperature"
       CALL ipe % io % write(dset_name, &
            ipe % neutrals % temperature(:, :, iMltLow:iMltHigh))
       IF (ipe % io % err % check( &
            msg="Unable to write dataset "//dset_name, &
            file=__FILE__, line=__LINE__)) RETURN

       ! Write neutral velocities on apex grid
       DO item = 1, num_apex_velocities
          CALL ipe % io % write(apex_velocities(item), &
               ipe % neutrals % velocity_apex(item, :, :, iMltLow:iMltHigh))
          IF (ipe % io % err % check( &
               msg="Unable to write dataset "//apex_velocities(item), &
               file=__FILE__, line=__LINE__)) RETURN
       END DO
    END IF

    ! Write neutral velocities on geographic grid, if requested
    IF( ipe % parameters % write_geographic_neutrals )THEN
       DO item = 1, num_geo_datasets
          CALL ipe % io % write(geo_datasets(item), &
               ipe % neutrals % velocity_geographic(item, :, :, iMltLow:iMltHigh))
          IF (ipe % io % err % check( &
               msg="Unable to write dataset "//geo_datasets(item), &
               file=__FILE__, line=__LINE__)) RETURN
       END DO
    END IF

    ! Close HDF5 file
    CALL ipe % io % close()
    IF (ipe % io % err % check(msg="Unable to close file "//filename, &
         file=__FILE__, line=__LINE__)) RETURN

    IF ( PRESENT( rc ) ) rc = IPE_SUCCESS

  END SUBROUTINE Write_IPE_State

  ! -------------------------------------------------------------------------
  ! All of these functions below this are for writing log files
  ! -------------------------------------------------------------------------


  ! -------------------------------------------------------------------------
  ! -------------------------------------------------------------------------

   subroutine get_max_across_processors(mpi_layer, value, iError)

     implicit none

     type( IPE_MPI_Layer ), intent(in) :: mpi_layer
     real(prec), intent(inout) :: value
     integer, intent(out) :: iError
     real(prec), dimension(1) :: localValue, receiveValue

     localValue(1) = value
     iError = 0
     CALL MPI_ALLREDUCE( &
          localValue, &
          receiveValue, &
          1, &
          mpi_layer % mpi_prec, &
          MPI_MAX, &
          mpi_layer % mpi_communicator, &
          iError )
     value = receiveValue(1)
   end subroutine get_max_across_processors
      
  ! -------------------------------------------------------------------------
  ! -------------------------------------------------------------------------

   subroutine get_min_across_processors(mpi_layer, value, iError)

     implicit none
     
     type( IPE_MPI_Layer ), intent(in) :: mpi_layer
     real(prec), intent(inout) :: value
     integer, intent(out) :: iError
     real(prec), dimension(1) :: localValue, receiveValue

     localValue(1) = value
     iError = 0
     CALL MPI_ALLREDUCE( &
          localValue, &
          receiveValue, &
          1, &
          mpi_layer % mpi_prec, &
          MPI_MIN, &
          mpi_layer % mpi_communicator, &
          iError )
     value = receiveValue(1)

   end subroutine get_min_across_processors
      
  ! -------------------------------------------------------------------------
  ! -------------------------------------------------------------------------

   subroutine get_sum_across_processors(mpi_layer, value, iError)

     implicit none
     
     type( IPE_MPI_Layer ), intent(in) :: mpi_layer
     real(prec), intent(inout) :: value
     integer, intent(out) :: iError
     real(prec), dimension(1) :: localValue, receiveValue

     localValue(1) = value
     iError = 0
     CALL MPI_ALLREDUCE( &
          localValue, &
          receiveValue, &
          1, &
          mpi_layer % mpi_prec, &
          MPI_SUM, &
          mpi_layer % mpi_communicator, &
          iError )
     value = receiveValue(1)

   end subroutine get_sum_across_processors
      
  ! -------------------------------------------------------------------------
  ! -------------------------------------------------------------------------

   subroutine open_IPE_logfile( ipe, rc)

     IMPLICIT NONE

     CLASS( IPE_Model ), INTENT(inout) :: ipe
     INTEGER, OPTIONAL,  INTENT(out)   :: rc
     CHARACTER(215) :: filename

     filename = &
          'ipelog_' // &
          ipe % time_tracker % DateStamp ( ) // &
          '.txt'

     if (ipe % mpi_layer % rank_id == 0 ) then
        write(*,*) '-> Writing output file : '//TRIM(filename)

        open(unit = iLogFileUnit_, file = trim(filename), status = 'replace')
        write(iLogFileUnit_, '(a)') ""
        write(iLogFileUnit_, '(a)') "IPE log file"
        write(iLogFileUnit_, '(a)') ""
        write(iLogFileUnit_, '(a)') "#START"
        write(iLogFileUnit_, '(a)') &
             "   iStep yyyy mm dd HH MM SS  ms      dt" // &
             "     min(e-)    mean(e-)     max(e-)" // &
             "   min(Ti)  mean(Ti)   max(Ti)" // &
             "     CPCPn     CPCPs"
     endif
     
   end subroutine open_IPE_logfile
   
  ! -------------------------------------------------------------------------
  ! -------------------------------------------------------------------------

   subroutine close_IPE_logfile( ipe, rc)

     IMPLICIT NONE

     CLASS( IPE_Model ), INTENT(inout) :: ipe
     INTEGER, OPTIONAL,  INTENT(out)   :: rc

     if (ipe % mpi_layer % rank_id.eq.0) &
          close(iLogFileUnit_)
     
   end subroutine close_IPE_logfile
   
  ! -------------------------------------------------------------------------
  ! -------------------------------------------------------------------------

   SUBROUTINE Write_IPE_Logfile( ipe, rc )

     IMPLICIT NONE

     CLASS( IPE_Model ), INTENT(inout) :: ipe
     INTEGER, OPTIONAL,  INTENT(out)   :: rc

     CHARACTER(215) :: filename
     integer :: nLats
     integer :: iLonStart, iLonEnd
     real(prec) :: cpcpN, cpcpS, potMin, potMax
     real(prec) :: minDen, maxDen, meanDen, eDen
     real(prec) :: minTemp, maxTemp, meanTemp, iTemp
     integer :: nPts, iLon, iLat, iAlt
     real(prec) :: nPtsReal
     integer :: iSecond, iMsecond
     real(prec) :: dt

     nLats = ipe % grid % NLP
     iLonStart = ipe % mpi_layer % mp_low
     iLonEnd = ipe % mpi_layer % mp_high
    
     potMin = minval(ipe % eldyn % electric_potential(1:nLats, iLonStart:iLonEnd, NORTH))
     potMax = maxval(ipe % eldyn % electric_potential(1:nLats, iLonStart:iLonEnd, NORTH))
     call get_min_across_processors(ipe % mpi_layer, potMin, iError)
     call get_max_across_processors(ipe % mpi_layer, potMax, iError)
     cpcpN = (potMax - potMin)/1000.0
        
     potMin = minval(ipe % eldyn % electric_potential(1:nLats, iLonStart:iLonEnd, South))
     potMax = maxval(ipe % eldyn % electric_potential(1:nLats, iLonStart:iLonEnd, South))
     call get_min_across_processors(ipe % mpi_layer, potMin, iError)
     call get_max_across_processors(ipe % mpi_layer, potMax, iError)
     cpcpS = (potMax - potMin)/1000.0
    
     nPts = 0
     minDen = 1e32
     maxDen = -1e32
     meanDen = 0.0
     minTemp = 1e32
     maxTemp = -1e32
     meanTemp = 0.0
     DO iLon = iLonStart, iLonEnd
        DO iLat = 1, nLats
           DO iAlt = 1, ipe % grid % flux_tube_max(iLat)
              eDen = ipe % plasma % electron_density(iAlt, iLat, iLon)
              if (eDen > maxDen) maxDen = eDen
              if (eDen < minDen) minDen = eDen
              meanDen = meanDen + eDen
              iTemp = ipe % plasma % ion_temperature(iAlt, iLat, iLon)
              if (iTemp > maxTemp) maxTemp = iTemp
              if (iTemp < minTemp) minTemp = iTemp
              meanTemp = meanTemp + iTemp
              nPts = nPts + 1
           enddo
        enddo
     enddo
     call get_min_across_processors(ipe % mpi_layer, minDen, iError)
     call get_min_across_processors(ipe % mpi_layer, minTemp, iError)
     call get_max_across_processors(ipe % mpi_layer, maxDen, iError)
     call get_max_across_processors(ipe % mpi_layer, maxTemp, iError)
     nPtsReal = nPts
     call get_sum_across_processors(ipe % mpi_layer, meanDen, iError)
     call get_sum_across_processors(ipe % mpi_layer, meanTemp, iError)
     call get_sum_across_processors(ipe % mpi_layer, nPtsReal, iError)
     meanDen = meanDen / nPtsReal
     meanTemp = meanTemp / nPtsReal
     
     if (ipe % mpi_layer % rank_id.eq.0) then
        
        ! Format: (i8,i5,5i3,i4,f8.3,26f10.3)
        !   i8        — iStep
        !   i5,5i3,i4 — yyyy mm dd HH MM SS ms (SS and ms = 0)
        !   f8.3      — dt
        !   3e10.4    — min/max/mean e-density (/m3)
        !   3f10.3    — min/max/mean temperature (K)
     
        iSecond = 0
        iMsecond = 0
        dt = ipe % parameters % time_step
     
        write(iLogFileUnit_, "(i8,i5,5i3,i4,f8.2,1p,3e12.4,0p,3f10.2,2f10.2)") &
             ipe % time_tracker % iStep, &
             ipe % time_tracker % year, &
             ipe % time_tracker % month, &
             ipe % time_tracker % day, &
             ipe % time_tracker % hour, &
             ipe % time_tracker % minute, &
             iSecond, iMsecond, &
             dt, &
             minDen, meanDen, maxDen, &
             minTemp, meanTemp, maxTemp, &
             cpcpN, cpcpS
        flush(iLogFileUnit_)
        
     endif
     
   end subroutine Write_IPE_Logfile

  
END MODULE IPE_Model_Class
