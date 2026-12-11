!> UserVSCont dual-rotor opposed-rotation variable-speed torque controller.
!!
!! Path丙 (#195): UserVSCont routine implementing a turning-frame-internal
!! proportional-plus-integral generator-torque loop for a mirrored dual-rotor
!! opposed-rotation OpenFAST configuration.
!!
!! Design notes (see audit §9.6 #195-b):
!!   * Entry: SD VSContrl=3 (ControlMode_USER), ServoDyn.f90:4199-4202.
!!   * Routine signature has no rotor index, no RotDir, no gain/setpoint
!!     arguments. The rotation sign is carried by HSS_Spd (R1 positive,
!!     R2 negative). State is split by sign into two slots so the two rotor
!!     instances do not share integral/filter state.
!!   * Loop is closed in the turning frame on the high-speed shaft (HSS), the
!!     same torque convention the SD/ED chain expects (GenTrq in HSS N·m; ED
!!     multiplies it by GBRatio to act on the LSS shaft):
!!       wLoc      = sign(HSS_Spd) * HSS_Spd            (HSS rad/s, positive)
!!       OmegaRef  = OmegaRef_LSS * GBRatio            (HSS rad/s)
!!       e         = wLoc - OmegaRef
!!       T_loc     = Kp*e + Integral(slot)             (HSS N·m, positive drag)
!!       GenTrq    = sign(HSS_Spd) * T_loc + DelGenTrq (HSS N·m)
!!   * DelGenTrq is the linearization perturbation and must be added back.
!!   * The negative-speed ProgAbort lives only in the SIMPLE VS branch; this
!!     USER routine does not trigger it.
!!
!! Parameters are read from <DirRoot>/vs_dual.dat on first call; defaults are
!! baked in if the file is absent.

module UserVSCont_Dual
   USE Precision
   IMPLICIT NONE
   PRIVATE
   PUBLIC :: UserVSCont, UserGen, SetContext

   ! ---- configuration (saved, loaded once) ----
   LOGICAL, SAVE :: cfgLoaded = .FALSE.
   REAL(ReKi), SAVE :: gbratio = 97.0_ReKi
   REAL(ReKi), SAVE :: omegaRef = 0.0_ReKi     ! reference speed, LSS rad/s
   REAL(ReKi), SAVE :: kp = 0.0_ReKi           ! HSS N·m/(rad/s)
   REAL(ReKi), SAVE :: ki = 0.0_ReKi           ! HSS N·m/(rad/s·s)
   REAL(ReKi), SAVE :: tmax = 0.0_ReKi         ! HSS N·m (drag torque limit)
   REAL(ReKi), SAVE :: tauLp = 0.0_ReKi        ! torque low-pass time constant, s
   REAL(ReKi), SAVE :: spdOn = 0.0_ReKi       ! connect threshold, LSS rad/s

   ! ---- per-slot controller state (1 = positive-spin R1, 2 = negative-spin R2) ----
   REAL(ReKi), SAVE :: intg(2) = 0.0_ReKi
   REAL(ReKi), SAVE :: tlp(2)  = 0.0_ReKi
   LOGICAL, SAVE  :: stInit = .FALSE.

   ! ---- authoritative rotation context injected by the glue/SD layer (#211) ----
   ! NOTE: the two SD instances share this module, so a single SAVE direction
   ! would be overwritten instance-to-instance. The real-time slot split still
   ! keys off the signed HSS speed (proven in #195/#207); rotDir/rotNum are
   ! stored for diagnostics and a future per-rotor context array.
   INTEGER(IntKi), SAVE :: rotDirAuth = 0_IntKi
   INTEGER(IntKi), SAVE :: rotNum = -1_IntKi

   REAL(ReKi), PARAMETER :: PI = 3.14159265358979323846_ReKi

CONTAINS

!=======================================================================
SUBROUTINE SetContext( rotorNum, rotDir )
   ! Inject the authoritative rotor index / direction from the glue layer.
   IMPLICIT NONE
   INTEGER(IntKi), INTENT(IN) :: rotorNum, rotDir
   rotNum    = rotorNum
   rotDirAuth = rotDir
END SUBROUTINE SetContext

!=======================================================================
SUBROUTINE UserGen ( HSS_Spd, LSS_Spd, NumBl, ZTime, DT, GenEff, DelGenTrq, DirRoot, GenTrq, ElecPwr )
   ! GenModel=3 entry: same behavior as UserVSCont (mirrors the KP module).
   IMPLICIT NONE
   INTEGER(IntKi), INTENT(IN ) :: NumBl
   REAL(ReKi),    INTENT(IN ) :: DelGenTrq
   REAL(DbKi),    INTENT(IN ) :: DT
   REAL(ReKi),    INTENT(OUT) :: ElecPwr
   REAL(ReKi),    INTENT(IN ) :: GenEff
   REAL(ReKi),    INTENT(OUT) :: GenTrq
   REAL(ReKi),    INTENT(IN ) :: LSS_Spd
   REAL(ReKi),    INTENT(IN ) :: HSS_Spd
   REAL(DbKi),    INTENT(IN ) :: ZTime
   CHARACTER(1024),INTENT(IN ) :: DirRoot

   CALL UserVSCont( HSS_Spd, LSS_Spd, NumBl, ZTime, DT, GenEff, DelGenTrq, DirRoot, GenTrq, ElecPwr )
   RETURN
END SUBROUTINE UserGen

!=======================================================================
SUBROUTINE UserVSCont ( HSS_Spd, LSS_Spd, NumBl, ZTime, DT, GenEff, DelGenTrq, DirRoot, GenTrq, ElecPwr )

   IMPLICIT NONE

   ! Passed variables:
   INTEGER(IntKi), INTENT(IN ) :: NumBl
   REAL(ReKi),    INTENT(IN ) :: DelGenTrq      ! linearization perturbation, N·m
   REAL(DbKi),    INTENT(IN ) :: DT              ! integration time step, s
   REAL(ReKi),    INTENT(OUT) :: ElecPwr         ! electrical power, W
   REAL(ReKi),    INTENT(IN ) :: GenEff          ! generator efficiency (-)
   REAL(ReKi),    INTENT(OUT) :: GenTrq         ! generator torque, HSS N·m
   REAL(ReKi),    INTENT(IN ) :: LSS_Spd         ! LSS speed, rad/s
   REAL(ReKi),    INTENT(IN ) :: HSS_Spd         ! HSS speed, rad/s (signed)
   REAL(DbKi),    INTENT(IN ) :: ZTime           ! current time, s
   CHARACTER(1024),INTENT(IN ) :: DirRoot

   ! Local variables:
   INTEGER(IntKi) :: slot, ios, i
   REAL(ReKi) :: s, wLoc, e, tLoc, alphaLp, spdOnRpm, omegaRefHss, spdOnHss, pmech
   CHARACTER(1024) :: inFileName, line
   CHARACTER(1024) :: cfgVals(7)
   REAL(ReKi) :: cfgNum(7)
   LOGICAL :: fileOk

   !--------------------------------------------------------------------
   ! Load configuration on first call.
   !--------------------------------------------------------------------
   IF ( .NOT. cfgLoaded ) THEN
      CALL LoadConfig( DirRoot, fileOk, cfgNum )
      IF ( fileOk ) THEN
         gbratio = cfgNum(1)
         spdOnRpm = cfgNum(2)
         omegaRef = cfgNum(3) * 2.0_ReKi*PI/60.0_ReKi
         kp = cfgNum(4)
         ki = cfgNum(5)
         tmax = cfgNum(6)
         tauLp = cfgNum(7)
      ELSE
         ! Baked-in defaults: 12.1 rpm rotor, GBRatio 97.
         gbratio = 97.0_ReKi
         spdOnRpm = 1.0_ReKi
         omegaRef = 12.1_ReKi * 2.0_ReKi*PI/60.0_ReKi
         kp = 800.0_ReKi
         ki = 200.0_ReKi
         tmax = 45000.0_ReKi
         tauLp = 0.05_ReKi
      END IF
      spdOn = spdOnRpm * 2.0_ReKi*PI/60.0_ReKi
      intg = 0.0_ReKi
      tlp  = 0.0_ReKi
      stInit = .TRUE.
      cfgLoaded = .TRUE.
   END IF

   !--------------------------------------------------------------------
   ! Turn the measured speed into the turning frame (rotor side, positive).
   !--------------------------------------------------------------------
   ! Split the two instances by the signed HSS speed (R1 positive slot 1,
   ! R2 negative slot 2). The authoritative RotDir injected by the glue layer
   ! is stored in rotDirAuth for diagnostics; per-rotor state isolation already
   ! holds through this speed-sign slot.
   IF ( HSS_Spd >= 0.0_ReKi ) THEN
      s = 1.0_ReKi
      slot = 1
   ELSE
      s = -1.0_ReKi
      slot = 2
   END IF

   ! Convert LSS reference/connect thresholds to the HSS frame.
   omegaRefHss = omegaRef * gbratio
   spdOnHss = spdOn * gbratio

   wLoc = s * HSS_Spd

   ! Generator off-line below the connect speed: no drag torque, hold state.
   IF ( wLoc < spdOnHss ) THEN
      GenTrq = DelGenTrq
      ElecPwr = 0.0_ReKi
      RETURN
   END IF

   e = wLoc - omegaRefHss

   ! Integral with anti-windup clamp.
   intg(slot) = intg(slot) + ki * e * REAL(DT, ReKi)
   IF ( intg(slot) >  tmax ) intg(slot) =  tmax
   IF ( intg(slot) < -tmax ) intg(slot) = -tmax

   tLoc = kp * e + intg(slot)
   IF ( tLoc >  tmax ) tLoc =  tmax
   IF ( tLoc < -tmax ) tLoc = -tmax

   ! Torque low-pass (tauLp = 0 -> direct).
   IF ( tauLp > 0.0_ReKi ) THEN
      alphaLp = REAL(DT, ReKi) / ( tauLp + REAL(DT, ReKi) )
      tlp(slot) = tlp(slot) + alphaLp * ( tLoc - tlp(slot) )
   ELSE
      tlp(slot) = tLoc
   END IF

   ! Drag torque in the HSS frame; sign follows rotation.
   GenTrq = s * tlp(slot) + DelGenTrq

   ! Electrical power. The built-in SD/KP branch keys the efficiency off
   ! GenTrq alone, which assumes a positive HSS speed; the opposed-rotation
   ! R2 carries a negative HSS speed, so the generating/motoring split must
   ! be keyed off the mechanical-power sign instead: GenTrq and HSS_Spd
   ! share a sign (pmech > 0) = generation, multiply by efficiency;
   ! opposite signs (pmech < 0) = motoring, divide by efficiency.
   pmech = GenTrq * HSS_Spd
   IF ( pmech >= 0.0_ReKi ) THEN
      ElecPwr = pmech * GenEff
   ELSE
      ElecPwr = pmech / GenEff
   END IF

   RETURN
END SUBROUTINE UserVSCont

!=======================================================================
SUBROUTINE LoadConfig( DirRoot, fileOk, vals )
   CHARACTER(1024), INTENT(IN)  :: DirRoot
   LOGICAL,         INTENT(OUT) :: fileOk
   REAL(ReKi),      INTENT(OUT) :: vals(7)

   CHARACTER(1024) :: inFileName, line
   INTEGER(IntKi) :: ios, unit, i, n
   REAL(ReKi) :: num
   LOGICAL :: exists

   fileOk = .FALSE.
   vals = 0.0_ReKi

   ! Build <DirRoot>/vs_dual.dat
   i = INDEX( DirRoot, '/', BACK=.TRUE. )
   IF ( i <= 0 ) i = INDEX( DirRoot, '\', BACK=.TRUE. )
   IF ( i > 0 ) THEN
      inFileName = DirRoot(1:i) // 'vs_dual.dat'
   ELSE
      inFileName = 'vs_dual.dat'
   END IF

   INQUIRE( FILE=TRIM(inFileName), EXIST=exists )
   IF ( .NOT. exists ) RETURN

   unit = 98
   OPEN( UNIT=unit, FILE=TRIM(inFileName), STATUS='OLD', ACTION='READ', IOSTAT=ios )
   IF ( ios /= 0 ) RETURN

   n = 0
   DO
      READ( unit, '(A)', IOSTAT=ios ) line
      IF ( ios /= 0 ) EXIT
      line = ADJUSTL(line)
      IF ( LEN_TRIM(line) == 0 ) CYCLE
      IF ( line(1:1) == '!' ) CYCLE
      READ( line, *, IOSTAT=ios ) num
      IF ( ios /= 0 ) CYCLE
      n = n + 1
      IF ( n <= 7 ) vals(n) = num
   END DO
   CLOSE( unit )

   IF ( n >= 7 ) fileOk = .TRUE.
END SUBROUTINE LoadConfig

END MODULE UserVSCont_Dual
