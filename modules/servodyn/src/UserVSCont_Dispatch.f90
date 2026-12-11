!> Runtime dispatch between the KP look-up-table VS controller and the
!! dual-rotor opposed-rotation PI VS controller.
!!
!! #211 (controller engineering follow-up to #195):
!! The FAST framework calls a single `UserVSCont`/`UserGen` entry for every
!! VSContrl=3 (ControlMode_USER) case. Both the KP example and the Dual
!! routine export the same bare names, so a single `USE` statement masks one
!! of them: previously the ServoDyn module USEd the Dual module directly,
!! which made single-rotor KP look-up cases (e.g. SWRT) fall onto the Dual
!! routine. This module keeps both implementations linked and selects the
!! active one at run time:
!!
!!   * Selection mode `auto` (default): the working directory is probed for
!!     the Dual configuration file `vs_dual.dat`. Present -> Dual PI loop;
!!     absent -> KP speed/torque look-up (`spd_trq.dat`).
!!   * `SetDispatchCtrl` forces a fixed choice (1 = KP, 2 = Dual) for cases
!!     that need an explicit override.
!!
!! The framework 10-argument signature is preserved unchanged (no ABI
!! impact). The authoritative rotor index / direction from the glue layer is
!! forwarded to the Dual implementation via `SetDualContext`; the KP routine
!! is left untouched.

module UserVSCont_Dispatch
   USE Precision
   USE NWTC_Library

   ! Alias-import both implementations so the bare module names do not clash.
   USE UserVSCont_KP, only: KP_UserVSCont => UserVSCont, KP_UserGen => UserGen
   USE UserVSCont_Dual, only: DL_UserVSCont => UserVSCont, DL_UserGen => UserGen, &
                              DL_SetContext => SetContext

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: UserVSCont, UserGen, SetDispatchCtrl, SetDualContext

   ! 0 = auto (resolve once on first call), 1 = KP, 2 = Dual.
   INTEGER(IntKi), SAVE :: whichCtrl = 0_IntKi
   LOGICAL,        SAVE :: ctrlResolved = .FALSE.
   INTEGER(IntKi), SAVE :: ctrlAuto = 1_IntKi

   INTEGER(IntKi), PARAMETER :: CTRL_KP   = 1_IntKi
   INTEGER(IntKi), PARAMETER :: CTRL_DUAL = 2_IntKi

CONTAINS

!=======================================================================
SUBROUTINE SetDispatchCtrl( which )
   ! Explicitly pin the controller: 1 = KP look-up, 2 = Dual PI, 0 = auto.
   IMPLICIT NONE
   INTEGER(IntKi), INTENT(IN) :: which
   whichCtrl = which
   ctrlResolved = .FALSE.
END SUBROUTINE SetDispatchCtrl

!=======================================================================
SUBROUTINE SetDualContext( rotorNum, rotDir )
   ! Forward the authoritative rotor index / direction to the Dual routine.
   IMPLICIT NONE
   INTEGER(IntKi), INTENT(IN) :: rotorNum, rotDir
   CALL DL_SetContext( rotorNum, rotDir )
END SUBROUTINE SetDualContext

!=======================================================================
FUNCTION ResolveCtrl( DirRoot ) RESULT( which )
   IMPLICIT NONE
   CHARACTER(*), INTENT(IN) :: DirRoot
   INTEGER(IntKi) :: which
   CHARACTER(1024) :: inFileName
   INTEGER(IntKi) :: i
   LOGICAL :: exists

   IF ( whichCtrl /= 0_IntKi ) THEN
      which = whichCtrl
      RETURN
   END IF

   IF ( .NOT. ctrlResolved ) THEN
      i = INDEX( DirRoot, PathSep, BACK=.TRUE. )
      IF ( i > 0 ) THEN
         inFileName = DirRoot(1:i) // 'vs_dual.dat'
      ELSE
         inFileName = 'vs_dual.dat'
      END IF
      INQUIRE( FILE=TRIM(inFileName), EXIST=exists )
      ctrlAuto = MERGE( CTRL_DUAL, CTRL_KP, exists )
      ctrlResolved = .TRUE.
   END IF

   which = ctrlAuto
END FUNCTION ResolveCtrl

!=======================================================================
SUBROUTINE UserGen ( HSS_Spd, LSS_Spd, NumBl, ZTime, DT, GenEff, DelGenTrq, DirRoot, GenTrq, ElecPwr )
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

   IF ( ResolveCtrl(DirRoot) == CTRL_DUAL ) THEN
      CALL DL_UserGen ( HSS_Spd, LSS_Spd, NumBl, ZTime, DT, GenEff, DelGenTrq, DirRoot, GenTrq, ElecPwr )
   ELSE
      CALL KP_UserGen ( HSS_Spd, LSS_Spd, NumBl, ZTime, DT, GenEff, DelGenTrq, DirRoot, GenTrq, ElecPwr )
   END IF
   RETURN
END SUBROUTINE UserGen

!=======================================================================
SUBROUTINE UserVSCont ( HSS_Spd, LSS_Spd, NumBl, ZTime, DT, GenEff, DelGenTrq, DirRoot, GenTrq, ElecPwr )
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

   IF ( ResolveCtrl(DirRoot) == CTRL_DUAL ) THEN
      CALL DL_UserVSCont ( HSS_Spd, LSS_Spd, NumBl, ZTime, DT, GenEff, DelGenTrq, DirRoot, GenTrq, ElecPwr )
   ELSE
      CALL KP_UserVSCont ( HSS_Spd, LSS_Spd, NumBl, ZTime, DT, GenEff, DelGenTrq, DirRoot, GenTrq, ElecPwr )
   END IF
   RETURN
END SUBROUTINE UserVSCont

end module UserVSCont_Dispatch
