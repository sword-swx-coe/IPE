MODULE IPE_Model_Parameters_Class

  USE IPE_Precision
  USE IPE_Constants_Dictionary
  USE IPE_Common_Routines
  USE IPE_MPI_Layer_Class
  USE ipe_error_module

  use ModMile
  
  IMPLICIT NONE

  ! Max characters per line. In component mode, must match
  ! share/Library/src/ModReadParam.f90 :: lStringLine
  integer, parameter :: iCharLen_ = 600
  integer, parameter :: nLinesMax_ = 10000
  integer :: nLines, iError
  integer, parameter :: nAmieFilesMax = 10

  character(iCharLen_), dimension(nLinesMax_) :: cInputFileBuffer
  character(iCharLen_) :: line
  
  TYPE IPE_Model_Parameters

     ! SpaceManagement
     CHARACTER(200) :: grid_file

     ! TimeStepping
     REAL(prec)    :: time_step
     REAL(prec)    :: start_time
     REAL(prec)    :: end_time
     REAL(prec)    :: msis_time_step
     CHARACTER(12) :: initial_timestamp
     CHARACTER(12) :: end_timestamp

     ! Forcing
     REAL(prec)     :: solar_forcing_time_step
     INTEGER        :: f107_kp_size
     INTEGER        :: f107_kp_interval
     INTEGER        :: f107_kp_skip_size
     INTEGER        :: f107_kp_data_size
     INTEGER        :: f107_kp_read_in_start
     INTEGER        :: f107_kp_realtime_interval
     LOGICAL        :: use_f107_kp_file
     CHARACTER(200) :: f107_kp_file

     ! IPECAP
     REAL(prec) :: mesh_height_min
     REAL(prec) :: mesh_height_max
     INTEGER    :: mesh_fill
     INTEGER    :: mesh_write
     INTEGER    :: import_write
     INTEGER    :: export_write
     LOGICAL    :: ipe_has_import
     CHARACTER(200) :: mesh_write_file

     ! >> Fixed parameters
     REAL(prec) :: f107
     INTEGER    :: f107_flag
     REAL(prec) :: f107_81day_avg
     REAL(prec) :: kp
     INTEGER    :: kp_flag
     REAL(prec) :: kp_1day_avg
     REAL(prec) :: ap
     INTEGER    :: ap_flag
     REAL(prec) :: ap_1day_avg
     REAL(prec) :: nhemi_power
     INTEGER    :: nhemi_power_index
     REAL(prec) :: shemi_power
     INTEGER    :: shemi_power_index
     REAL(prec) :: solarwind_By
     REAL(prec) :: solarwind_angle
     REAL(prec) :: solarwind_velocity
     REAL(prec) :: solarwind_Bz
     REAL(prec) :: solarwind_density

     !FileIO
     LOGICAL        :: read_apex_neutrals
     LOGICAL        :: msis_on_restart
     LOGICAL        :: read_geographic_neutrals
     LOGICAL        :: write_apex_neutrals
     LOGICAL        :: write_geographic_neutrals
     LOGICAL        :: write_geographic_eldyn
     LOGICAL        :: write_apex_eldyn
     REAL(prec)     :: file_output_frequency
     CHARACTER(200) :: file_prefix
     CHARACTER(3)   :: file_extension
     CHARACTER(200) :: input_file_dir

     !ElDyn
     LOGICAL :: dynamo_efield

     INTEGER :: n_model_updates

     ! >> Operations
     REAL(prec) :: colfac
     REAL(prec) :: offset1_deg
     REAL(prec) :: offset2_deg
     INTEGER    :: potential_model
     INTEGER    :: exb_hemispheric ! 0 = one NH-footpoint ExB drift per flux tube (legacy, default); 1 = separate NH/SH drifts (split-tube transport)
     REAL(prec) :: hpeq
     INTEGER    :: transport_highlat_lp
     INTEGER    :: perp_transport_max_lp
     REAL(prec) :: vertical_wind_limit

     ! MILE settings:
     integer :: mile_verbose
     character(len=iCharLen_) :: mile_efield
     character(len=iCharLen_) :: mile_aurora
     character(len=iCharLen_) :: mile_dir
     character(len=iCharLen_) :: amiefilenorth
     character(len=iCharLen_) :: amiefilesouth
     character(len=iCharLen_), dimension(nAmieFilesMax) :: cAmieListNorth
     character(len=iCharLen_), dimension(nAmieFilesMax) :: cAmieListSouth
     integer :: nAmieFilesNorth
     integer :: nAmieFilesSouth

     ! Index File settings:     
     character(len=iCharLen_) :: f107IndexFile
     character(len=iCharLen_) :: imfIndexFile
     character(len=iCharLen_) :: aeIndexFile
     logical :: useF107File
     logical :: useImfFile
     logical :: useAeFile

   CONTAINS

     PROCEDURE :: Build => Build_IPE_Model_Parameters

  END TYPE IPE_Model_Parameters

CONTAINS

  ! -------------------------------------------------------------------------
  ! -------------------------------------------------------------------------
  
  SUBROUTINE Build_IPE_Model_Parameters( params, mpi_layer, rc )

    IMPLICIT NONE

    CLASS( IPE_Model_Parameters ), INTENT(out) :: params
    TYPE( IPE_MPI_Layer ),         INTENT(in)  :: mpi_layer
    INTEGER, OPTIONAL,             INTENT(out) :: rc

    ! Local
    CHARACTER(200) :: grid_file
    INTEGER        :: fUnit, ierr, iostatus
    LOGICAL        :: fileExists
    REAL(prec)     :: solar_forcing_time_step
    REAL(prec)     :: time_step, start_time, end_time, msis_time_step
    CHARACTER(12)  :: initial_timestamp
    CHARACTER(12)  :: end_timestamp
    INTEGER        :: f107_kp_size
    INTEGER        :: f107_kp_interval
    INTEGER        :: f107_kp_skip_size
    INTEGER        :: f107_kp_realtime_interval
    INTEGER        :: f107_kp_data_size
    INTEGER        :: f107_kp_read_in_start
    CHARACTER(200) :: f107_kp_file
    LOGICAL        :: read_apex_neutrals
    LOGICAL        :: msis_on_restart
    LOGICAL        :: read_geographic_neutrals
    LOGICAL        :: write_apex_neutrals
    LOGICAL        :: write_geographic_neutrals
    LOGICAL        :: write_geographic_eldyn
    LOGICAL        :: write_apex_eldyn
    REAL(prec)     :: file_output_frequency
    CHARACTER(200) :: file_prefix
    CHARACTER(3)   :: file_extension
    CHARACTER(200) :: input_file_dir
    REAL(prec)     :: mesh_height_min
    REAL(prec)     :: mesh_height_max
    INTEGER        :: mesh_fill
    INTEGER        :: mesh_write
    INTEGER        :: import_write
    INTEGER        :: export_write
    LOGICAL        :: ipe_has_import
    CHARACTER(200) :: mesh_write_file
    LOGICAL        :: dynamo_efield
    ! >> Fixed parameters
    REAL(prec) :: f107
    REAL(prec) :: f107_81day_avg
    INTEGER    :: f107_flag
    REAL(prec) :: kp
    INTEGER    :: kp_flag
    REAL(prec) :: kp_1day_avg
    REAL(prec) :: ap
    INTEGER    :: ap_flag
    REAL(prec) :: ap_1day_avg
    REAL(prec) :: nhemi_power
    INTEGER    :: nhemi_power_index
    REAL(prec) :: shemi_power
    INTEGER    :: shemi_power_index
    REAL(prec) :: solarwind_By
    REAL(prec) :: solarwind_angle
    REAL(prec) :: solarwind_velocity
    REAL(prec) :: solarwind_Bz
    REAL(prec) :: solarwind_density
    ! >> Ops
    REAL(prec) :: colfac
    REAL(prec) :: offset1_deg
    REAL(prec) :: offset2_deg
    INTEGER    :: potential_model
    INTEGER    :: exb_hemispheric
    REAL(prec) :: hpeq
    INTEGER    :: transport_highlat_lp
    INTEGER    :: perp_transport_max_lp
    REAL(prec) :: vertical_wind_limit

    ! MILE settings:
    integer :: mile_verbose
    character(len=iCharLen_) :: mile_efield
    character(len=iCharLen_) :: mile_aurora
    character(len=iCharLen_) :: mile_dir
    character(len=iCharLen_) :: amiefilenorth
    character(len=iCharLen_) :: amiefilesouth
    ! These are not used yet...
    integer :: nAmieFilesNorth
    integer :: nAmieFilesSouth
    character(len=iCharLen_), dimension(nAmieFilesMax) :: cAmieListNorth
    character(len=iCharLen_), dimension(nAmieFilesMax) :: cAmieListSouth
    integer :: iFile

    ! Index File settings:     
    character(len=iCharLen_) :: f107IndexFile
    character(len=iCharLen_) :: imfIndexFile
    character(len=iCharLen_) :: aeIndexFile

    ! Communication buffers
    CHARACTER(LEN=200), DIMENSION(25) :: sbuf
    INTEGER, DIMENSION(30) :: ibuf
    REAL(prec), DIMENSION(26) :: rbuf

    ! This is communication buffer for MILE strings
    CHARACTER(LEN=iCharLen_), DIMENSION(5 + nAmieFilesMax * 2) :: sbufMile

    integer :: year, month, day, hour, minute
    integer(8) :: unixtimeStartDay
    integer(8) :: unixtimeStartTime
    integer(8) :: unixtimeEndTime
    
    NAMELIST / SpaceManagement / grid_file
    NAMELIST / TimeStepping / &
         time_step, start_time, end_time, msis_time_step, &
         initial_timestamp, end_timestamp
    NAMELIST / Forcing / &
         solar_forcing_time_step, &
         f107_kp_size, f107_kp_interval, f107_kp_skip_size, &
         f107_kp_realtime_interval, f107_kp_data_size, &
         f107_kp_read_in_start, f107_kp_file, f107, &
         f107_flag, f107_81day_avg, &
         kp, kp_flag, kp_flag, kp_1day_avg, ap, ap_flag, ap_1day_avg, &
         nhemi_power, nhemi_power_index, shemi_power, shemi_power_index, &
         solarwind_By, solarwind_angle, &
         solarwind_velocity, solarwind_Bz, solarwind_density
    NAMELIST / FileIO / &
         read_apex_neutrals, msis_on_restart, read_geographic_neutrals, &
         write_apex_neutrals, write_geographic_neutrals, &
         write_geographic_eldyn, write_apex_eldyn, &
         file_output_frequency, file_prefix, file_extension, &
         input_file_dir
    NAMELIST / IPECAP / &
         mesh_height_min, mesh_height_max, mesh_fill, mesh_write, &
         mesh_write_file, import_write, export_write, ipe_has_import
    NAMELIST / ElDyn / dynamo_efield
    NAMELIST / OPERATIONAL / &
         colfac, offset1_deg, offset2_deg, potential_model, hpeq, &
         transport_highlat_lp, perp_transport_max_lp, vertical_wind_limit, &
         exb_hemispheric
    NAMELIST / MILE / &
         mile_verbose, mile_efield, mile_aurora, mile_dir, &
         amiefilenorth, amiefilesouth
    NAMELIST / INDICESFILES / &
         f107IndexFile, imfIndexFile, aeIndexFile
    
    ! Begin
    IF (PRESENT(rc)) rc = IPE_SUCCESS

    ! Default Parameters !

    ! SpaceManagement
    grid_file = 'UA/dataIn/IPE_Grid.nc'

    ! TimeStepping !
    time_step   = 180.0_prec
    start_time  = 0.0_prec
    end_time    = 360.0_prec
    msis_time_step = 900.0_prec
    initial_timestamp = "201303160000"
    end_timestamp = "201303160100"

    ! Forcing !
    solar_forcing_time_step = 60.0_prec
    f107_kp_size      = 1
    f107_kp_interval  = 60
    f107_kp_skip_size = 0
    f107_kp_data_size = 1
    f107_kp_read_in_start = 0
    f107_kp_realtime_interval = -1
    f107_kp_file      = ''

    ! Default settings
    f107              = 120.0_prec
    f107_flag         = 1
    f107_81day_avg    = 120.0_prec
    kp                = 3.0_prec
    kp_flag           = 3
    kp_1day_avg       = 3.0_prec
    ap                = 0.0_prec
    ap_1day_avg       = 0.0_prec
    nhemi_power       = 21.0_prec
    nhemi_power_index = 6
    shemi_power       = 21.0_prec
    shemi_power_index = 6

    solarwind_angle    = 0.0_prec
    solarwind_velocity = 400.0_prec
    solarwind_Bz       = -5.0_prec
    solarwind_By       = 0.0_prec
    solarwind_density  = 3.0_prec

    ! FileIO !
    read_apex_neutrals        = .TRUE.
    ! When restarting from a state file with read_apex_neutrals = T, call MSIS/HWM at the first
    ! step (elapsed_sec = 0) as an uninterrupted run would have, so that a checkpoint restart is
    ! bit-identical to the continuous run. Default F keeps the historical behaviour (the file's
    ! neutrals are used until the first MSIS_TIME_STEP boundary).
    msis_on_restart           = .FALSE.
    read_geographic_neutrals  = .TRUE.
    write_apex_neutrals       = .TRUE.
    write_geographic_neutrals = .TRUE.
    write_geographic_eldyn    = .TRUE.
    write_apex_eldyn          = .TRUE.
    file_output_frequency     = 180.0_prec
    file_prefix               = "IPE_State.apex."
    file_extension            = ".nc"
    input_file_dir = "./"

    ! IPECAP !
    mesh_height_min =   0.
    mesh_height_max = 782.
    mesh_fill  = 1
    mesh_write = 0
    import_write = 0
    export_write = 0
    ipe_has_import = .TRUE.
    mesh_write_file = 'ipemesh'

    ! ElDyn !
    dynamo_efield       = .TRUE.

    ! Operational
    colfac                = 1.3_prec
    offset1_deg           = 5.0_prec
    offset2_deg           = 20.0_prec
    potential_model       = 2
    exb_hemispheric       = 0   ! 0 = legacy NH-footpoint drift for whole tube; 1 = split-tube NH/SH drifts
    hpeq                  = 0.0_prec
    transport_highlat_lp  = 30
    perp_transport_max_lp = 151
    vertical_wind_limit   = 100.0_prec

    ! Initialize buffers
    sbuf = ""
    sbufMile = ""
    ibuf = 0
    rbuf = 0._prec

    ! Initialize MILE Settings
    nAmieFilesNorth = 0
    nAmieFilesSouth = 0
    do iFile = 1, nAmieFilesMax
       cAmieListNorth(iFile) = 'none'
       cAmieListSouth(iFile) = 'none'
    enddo
    mile_verbose = -100
    mile_efield = 'none'
    mile_aurora = 'none'
    mile_dir = './extIE/'
    amiefilenorth = 'none'
    amiefilesouth = 'none'

    f107IndexFile = 'none'
    imfIndexFile = 'none'
    aeIndexFile = 'none'

    ! Read in namelist parameters
    IF ( mpi_layer % rank_id == 0 ) THEN

      INQUIRE( FILE = 'IPE.inp', EXIST = fileExists, IOSTAT = iostatus )
      IF ( ipe_iostatus_check( iostatus, &
           msg="Failed to retrieve IPE.inp status", &
           line=__LINE__, file=__FILE__, rc=rc ) ) RETURN
      IF ( ipe_status_check( fileExists, &
           msg="Input file IPE.inp not found", &
           line=__LINE__, file=__FILE__, rc=rc ) ) RETURN

      OPEN( UNIT = NewUnit(fUnit), &
           FILE = 'IPE.inp', ACTION = 'READ', IOSTAT = iostatus )
      IF ( ipe_iostatus_check( iostatus, &
           msg="Unable to open file IPE.inp for reading", &
           line=__LINE__, file=__FILE__, rc=rc ) ) RETURN

      REWIND( UNIT = fUnit, IOSTAT = iostatus )
      IF ( ipe_iostatus_check( iostatus, &
           line=__LINE__, file=__FILE__, rc=rc ) ) RETURN

     ! --------------------------------------------------------
     ! Test hack to see if we can read in a whole file into
     ! a character string and then read the namelists from
     ! there, so we don't have to make a bunch of buffer arrays

     do nLines = 1, nLinesMax_
          cInputFileBuffer(nLines) = ""
     enddo

     iError = 0
     nLines = 1
     do while (iError == 0)

          read(fUnit, '(a)', iostat=iError) line

          if (nLines > nLinesMax_) then
               write(*,*) "Reading input file is bad... Too many lines"
          endif
          cInputFileBuffer(nLines) = line
          nLines = nLines + 1

     enddo

      REWIND( UNIT = fUnit, IOSTAT = iostatus )
      IF ( ipe_iostatus_check( iostatus, &
           line=__LINE__, file=__FILE__, rc=rc ) ) RETURN

      CLOSE( fUnit, IOSTAT = iostatus )
      IF ( ipe_iostatus_check( iostatus, &
           line=__LINE__, file=__FILE__, rc=rc ) ) RETURN
           
   ENDIF

#ifdef HAVE_MPI
   CALL MPI_BCAST( &
        cInputFileBuffer, iCharLen_ * nLinesMax_, MPI_CHAR, 0, &
        mpi_layer % mpi_communicator, ierr )
   IF ( ipe_status_check( ierr == 0, &
        line=__LINE__, file=__FILE__, rc=rc ) ) RETURN
#endif

      ! Every namelist READ is checked. A malformed group (e.g. an unquoted
      ! string value such as FILE_EXTENSION = .nc) used to abort the READ
      ! silently, leaving every variable listed after the bad token at its
      ! default; MSIS_ON_RESTART was lost that way (2026-10-30). A positive
      ! IOSTAT is now fatal. A group that is absent from IPE.inp is allowed,
      ! since decks legitimately omit some groups (srcData/IPE.inp has no
      ! &INDICESFILES); compilers that report it (IOSTAT < 0) get a note,
      ! gfortran returns 0 for an absent group in an internal file.
      READ(cInputFileBuffer, NML = SpaceManagement, IOSTAT = iostatus )
      IF ( namelist_read_failed( iostatus, "SpaceManagement", __LINE__, rc ) ) RETURN
      READ(cInputFileBuffer, NML = TimeStepping, IOSTAT = iostatus )
      IF ( namelist_read_failed( iostatus, "TimeStepping", __LINE__, rc ) ) RETURN
      READ(cInputFileBuffer, NML = Forcing, IOSTAT = iostatus )
      IF ( namelist_read_failed( iostatus, "Forcing", __LINE__, rc ) ) RETURN
      READ(cInputFileBuffer, NML = FileIO, IOSTAT = iostatus )
      IF ( namelist_read_failed( iostatus, "FileIO", __LINE__, rc ) ) RETURN
      READ(cInputFileBuffer, NML = IPECAP, IOSTAT = iostatus )
      IF ( namelist_read_failed( iostatus, "IPECAP", __LINE__, rc ) ) RETURN
      READ(cInputFileBuffer, NML = ElDyn, IOSTAT = iostatus )
      IF ( namelist_read_failed( iostatus, "ElDyn", __LINE__, rc ) ) RETURN
      READ(cInputFileBuffer, NML = Operational, IOSTAT = iostatus )
      IF ( namelist_read_failed( iostatus, "Operational", __LINE__, rc ) ) RETURN
      READ(cInputFileBuffer, NML = MILE, IOSTAT = iostatus )
      IF ( namelist_read_failed( iostatus, "MILE", __LINE__, rc ) ) RETURN
      READ(cInputFileBuffer, NML = INDICESFILES, IOSTAT = iostatus )
      IF ( namelist_read_failed( iostatus, "INDICESFILES", __LINE__, rc ) ) RETURN

      !READ( UNIT = fUnit, NML = SpaceManagement, IOSTAT = iostatus )
      !IF ( ipe_iostatus_check( iostatus, &
      !     line=__LINE__, file=__FILE__, rc=rc ) ) RETURN

      !READ( UNIT = fUnit, NML = TimeStepping, IOSTAT = iostatus )
      !IF ( ipe_iostatus_check( iostatus, &
      !     line=__LINE__, file=__FILE__, rc=rc ) ) RETURN

      !READ( UNIT = fUnit, NML = Forcing, IOSTAT = iostatus )
      !IF ( ipe_iostatus_check( iostatus, &
      !     line=__LINE__, file=__FILE__, rc=rc ) ) RETURN

      !READ( UNIT = fUnit, NML = FileIO, IOSTAT = iostatus )
      !IF ( ipe_iostatus_check( iostatus, &
      !     line=__LINE__, file=__FILE__, rc=rc ) ) RETURN

      !READ( UNIT = fUnit, NML = IPECAP, IOSTAT = iostatus )
      !IF ( ipe_iostatus_check( iostatus, &
      !     line=__LINE__, file=__FILE__, rc=rc ) ) RETURN

      !READ( UNIT = fUnit, NML = ElDyn, IOSTAT = iostatus )
      !IF ( ipe_iostatus_check( iostatus, &
      !     line=__LINE__, file=__FILE__, rc=rc ) ) RETURN

      !READ( UNIT = fUnit, NML = Operational, IOSTAT = iostatus )
      !IF ( ipe_iostatus_check( iostatus, &
      !     line=__LINE__, file=__FILE__, rc=rc ) ) RETURN

      !READ( UNIT = fUnit, NML = MILE, IOSTAT = iostatus )
      !IF ( ipe_iostatus_check( iostatus, &
      !     line=__LINE__, file=__FILE__, rc=rc ) ) RETURN

      IF ( LEN_TRIM( f107_kp_file ) > 0 ) THEN
         INQUIRE( FILE = TRIM( f107_kp_file ), &
              EXIST = params % use_f107_kp_file, IOSTAT = iostatus )
         IF ( ipe_iostatus_check( iostatus, &
              msg="Failed to inquire file "//f107_kp_file, &
              line=__LINE__, file=__FILE__, rc=rc ) ) RETURN
      ENDIF

      ! -- reals
      rbuf = &
           (/ time_step, start_time, end_time, msis_time_step, &
           solar_forcing_time_step, &
           mesh_height_min, mesh_height_max, &
           f107, f107_81day_avg, kp, kp_1day_avg, ap,   &
           ap_1day_avg, nhemi_power, shemi_power, &
           solarwind_By, solarwind_angle,          &
           solarwind_velocity, solarwind_Bz, solarwind_density, &
           file_output_frequency, &
           colfac, offset1_deg, offset2_deg, hpeq, vertical_wind_limit /)

!   ENDIF
!
!#ifdef HAVE_MPI
!   CALL MPI_BCAST( &
!        sbuf, 200 * size(sbuf), MPI_CHAR, 0, &
!        mpi_layer % mpi_communicator, ierr )
!   IF ( ipe_status_check( ierr == 0, &
!        line=__LINE__, file=__FILE__, rc=rc ) ) RETURN
!#endif

   params % grid_file = grid_file
   params % initial_timestamp = initial_timestamp
   params % end_timestamp = end_timestamp
   params % f107_kp_file = f107_kp_file
   params % mesh_write_file = mesh_write_file
   params % file_prefix = file_prefix
   params % file_extension = file_extension
   params % input_file_dir = input_file_dir
   if ( mpi_layer % rank_id == 0 ) &
     write(*,*) '-> Setting input directory to -->', &
     trim(params % input_file_dir), '<--'

!#ifdef HAVE_MPI
!   CALL MPI_BCAST( &
!        sbufMile, iCharLen_ * size(sbufMile), MPI_CHAR, 0, &
!        mpi_layer % mpi_communicator, ierr )
!   IF ( ipe_status_check( ierr == 0, &
!        line=__LINE__, file=__FILE__, rc=rc ) ) RETURN
!#endif

   ! Put MILE settings into params:
   params % mile_efield = mile_efield
   params % mile_aurora = mile_aurora
   params % mile_dir = mile_dir
   params % amiefilenorth = amiefilenorth
   params % amiefilesouth = amiefilesouth
   do iFile = 1, nAmieFilesMax
      params % cAmieListNorth(iFile) = cAmieListNorth(iFile)
      params % cAmieListSouth(iFile) = cAmieListSouth(iFile)
   enddo

   ! Assign file names into the param class
   params % f107IndexFile = f107IndexFile
   params % imfIndexFile = imfIndexFile
   params % aeIndexFile = aeIndexFile

   ! Now check to see if they are actually real files:
   if (trim(f107IndexFile) .ne. 'none') then
     params % useF107File = .true.
   else
     params % useF107File = .false.
   endif
   if (trim(imfIndexFile) .ne. 'none') then
     params % useImfFile = .true.
   else
     params % useImfFile = .false.
   endif
   if (trim(aeIndexFile) .ne. 'none') then
     params % useAeFile = .true.
   else
     params % useAeFile = .false.
   endif

!#ifdef HAVE_MPI
!   CALL MPI_BCAST( &
!        ibuf, size(ibuf), MPI_INTEGER, 0, &
!        mpi_layer % mpi_communicator, ierr )
!   IF ( ipe_status_check( ierr == 0, &
!        line=__LINE__, file=__FILE__, rc=rc ) ) RETURN
!#endif

   params % f107_kp_size              = 100000 ! IGNORE -> f107_kp_size
   params % f107_kp_interval          = f107_kp_interval
   params % f107_kp_skip_size         = 0 ! IGNORE -> f107_kp_skip_size
   params % f107_kp_realtime_interval = f107_kp_realtime_interval
   params % f107_kp_data_size         = 100000 ! f107_kp_data_size
   params % f107_kp_read_in_start     = 0 ! IGNORE -> f107_kp_read_in_start
   params % mesh_fill                 = mesh_fill
   params % mesh_write                = mesh_write
   params % import_write              = import_write
   params % export_write              = export_write
   params % f107_flag                 = f107_flag
   params % kp_flag                   = kp_flag
   params % ap_flag                   = ap_flag
   params % nhemi_power_index         = nhemi_power_index
   params % shemi_power_index         = shemi_power_index
   params % read_apex_neutrals        = read_apex_neutrals
   params % msis_on_restart           = msis_on_restart
   params % read_geographic_neutrals  = read_geographic_neutrals
   params % write_apex_neutrals       = write_apex_neutrals
   params % write_geographic_neutrals = write_geographic_neutrals
   params % write_geographic_eldyn    = write_geographic_eldyn
   params % write_apex_eldyn          = write_apex_eldyn
   params % use_f107_kp_file          = .true.
   params % dynamo_efield             = dynamo_efield
   params % ipe_has_import            = ipe_has_import
   params % potential_model           = potential_model
   params % exb_hemispheric           = exb_hemispheric
   params % transport_highlat_lp      = transport_highlat_lp
   params % perp_transport_max_lp     = perp_transport_max_lp
   IF ( mpi_layer % rank_id == 0 ) THEN
      params % mile_verbose = mile_verbose
      iMileVerbose = mile_verbose
   else
      params % mile_verbose = -1
      iMileVerbose = -1
   endif
   params % nAmieFilesNorth = nAmieFilesNorth
   params % nAmieFilesSouth = nAmieFilesSouth
   
!#ifdef HAVE_MPI
!   CALL MPI_BCAST( &
!        rbuf, size(rbuf), mpi_layer % mpi_prec, 0, &
!        mpi_layer % mpi_communicator, ierr )
!   IF ( ipe_status_check( ierr == 0, &
!        line=__LINE__, file=__FILE__, rc=rc ) ) RETURN
!#endif

   params % time_step = time_step

   ! Modifying how start time and end time are calculated:

   call convert_time_from_datestamp( &
        params % initial_timestamp, &
        year, month, day, hour, minute )
   
   call convert_ymdhms_to_unix( &
        year, month, day, hour, minute, 0, &
        unixtimeStartTime)
   call convert_ymdhms_to_unix( &
        year, month, day, 0, 0, 0, &
        unixtimeStartDay)

   call convert_time_from_datestamp( &
        params % end_timestamp, &
        year, month, day, hour, minute )
   
   call convert_ymdhms_to_unix( &
        year, month, day, hour, minute, 0, &
        unixtimeEndTime)

   ! Set the start time to the ut time in seconds from the start
   ! of the day:
   IF ( mpi_layer % rank_id == 0 ) THEN
      write(*,*) ' *** Warning! Warning! Warning! Warning! ***'
      write(*,*) '   --> IPE Behavior has changed!'
      write(*,*) '   --> Setting start / end times based on:'
      write(*,*) '   --> initial_timestamp : ', &
           params % initial_timestamp
      write(*,*) '   --> end_timestamp : ', &
           params % end_timestamp
      write(*,*) ' *** Warning! Warning! Warning! Warning! ***'
   endif

   params % start_time = unixtimeStartTime - unixtimeStartDay
   params % end_time = unixtimeEndTime - unixtimeStartDay
   params % msis_time_step = msis_time_step
   params % solar_forcing_time_step = solar_forcing_time_step
   params % mesh_height_min         = km_to_m * mesh_height_min
   params % mesh_height_max         = km_to_m * mesh_height_max
   params % f107                    = f107
   params % f107_81day_avg          = f107_81day_avg
   params % kp                      = kp
   params % kp_1day_avg             = kp_1day_avg
   params % ap                      = ap
   params % ap_1day_avg             = ap_1day_avg
   params % nhemi_power             = nhemi_power
   params % shemi_power             = shemi_power
   params % solarwind_By            = solarwind_By
   params % solarwind_angle         = solarwind_angle
   params % solarwind_velocity      = solarwind_velocity
   params % solarwind_Bz            = solarwind_Bz
   params % solarwind_density       = solarwind_density
   params % file_output_frequency   = file_output_frequency
   params % colfac                  = colfac
   params % offset1_deg             = offset1_deg
   params % offset2_deg             = offset2_deg
   params % hpeq                    = hpeq
   params % vertical_wind_limit     = vertical_wind_limit

   ! ExB hemisphere mode: 0 = one drift per flux tube taken at the NH
   ! footpoint (legacy, default), 1 = separate NH/SH drifts (split-tube).
   IF ( ipe_status_check( params % exb_hemispheric == 0 .OR. &
        params % exb_hemispheric == 1, &
        msg="exb_hemispheric must be 0 (legacy) or 1 (split-tube)", &
        line=__LINE__, file=__FILE__, rc=rc ) ) RETURN

   params % n_model_updates = &
        INT( ( params % end_time - params % start_time ) / &
        params % file_output_frequency )

   ! We need to manipulate the potential_model here if we are using MILE:

   if (params % mile_verbose < -1 .and. useMile) then
      IF ( mpi_layer % rank_id == 0 ) then
         write(*,*) '--> MAJOR ISSUE!!!'
         write(*,*) '    You asked for MILE, but mile_verbose was not'
         write(*,*) '    read in.  This means input file is bad!!'
      endif
   endif

         
   if (trim(params % mile_efield) == 'none' .and. &
        trim(params % mile_aurora) == 'none') then
      IF ( mpi_layer % rank_id == 0 ) &
           write(*,*) '-> Not using MILE! Going old-school!'
      if (params % potential_model == 10) then
         params % potential_model = 2
         IF ( mpi_layer % rank_id == 0 ) then
            write(*,*) '--> potential_model was set to 10 (MILE!)'
            write(*,*) '    resetting it to 2!'
            write(*,*) '    is this is wrong, change it in the IPE.inp file!'
         endif
      endif         
      useMile = .false.
   else
      if (iMileVerbose >= 0) &
           write(*,*) '-> Using MILE for electrodynamics!'
      params % potential_model = 10   
      useMile = .true.
   endif
   
  CONTAINS

    LOGICAL FUNCTION namelist_read_failed( status, group, line, rc )
      ! .TRUE. (and rc set) when the namelist READ of GROUP hit a syntax
      ! error (IOSTAT > 0). An absent group is only noted on rank 0, and only
      ! by compilers that flag it with IOSTAT < 0 (Intel); gfortran gives 0.
      INTEGER,          INTENT(in)  :: status
      CHARACTER(len=*), INTENT(in)  :: group
      INTEGER,          INTENT(in)  :: line
      INTEGER, OPTIONAL, INTENT(out) :: rc

      namelist_read_failed = .FALSE.
      IF ( status > 0 ) THEN
        namelist_read_failed = ipe_status_check( .FALSE., &
             msg="Syntax error in namelist group &"//TRIM(group)// &
                 " of IPE.inp (check for unquoted strings or misspelt names)", &
             line=line, file=__FILE__, rc=rc )
      ELSE IF ( status < 0 ) THEN
        IF ( mpi_layer % rank_id == 0 ) &
          WRITE(*,*) "-> namelist group &"//TRIM(group)// &
                     " not found in IPE.inp; using defaults"
      ENDIF
    END FUNCTION namelist_read_failed

 END SUBROUTINE Build_IPE_Model_Parameters

END MODULE IPE_Model_Parameters_Class
