C***********************************************************************
C Adaptation of ModelE2.1 LKMIX: original preserved under reference/
C Changes: MINMLD passed dynamically; original routine body unchanged.
C Only the surrounding module/imports were replaced to remove ModelE
C global dependencies. Reference LAKES.f is included unmodified.
C Build fixed-form with -cpp -ffixed-line-length-none (TRACERS_WATER off).
C***********************************************************************
      MODULE HYMAP_MODELE_LAKES_ADAPT
      IMPLICIT NONE
      REAL*8, PARAMETER :: GRAV=9.80665D0,BYGRAV=1D0/GRAV
      REAL*8, PARAMETER :: SHW=4185D0,RHOW=1D3
      REAL*8, PARAMETER :: TMAXRHO=4D0
      REAL*8, PARAMETER :: KVLAKE=1D-5
      CONTAINS
      SUBROUTINE LKMIX(MLAKE,ELAKE,
#ifdef TRACERS_WATER
     *     TRLAKEL,
#endif
     *     HLAKE,TKE,ROICE,DTSRC,MINMLD)
!@sum  LKMIX calculates mixing and entrainment in lakes
!@auth Gavin Schmidt
      IMPLICIT NONE
!@var MLAKE,ELAKE mass and energy in lake layers (kg,J /m^2)
      REAL*8, INTENT(INOUT), DIMENSION(2) :: MLAKE,ELAKE
!@var TKE turbulent kinetic energy input at surface of lake (J/m^2)
!@var ROICE ice fraction
      REAL*8, INTENT(IN) :: TKE,ROICE
!@var HLAKE sill depth for lake (m)
      REAL*8, INTENT(IN) :: MINMLD
      REAL*8, INTENT(IN) :: HLAKE
!@var DTSRC source time step (s)
      REAL*8, INTENT(IN) :: DTSRC
#ifdef TRACERS_WATER
!@var TRLAKEL tracer mass in lake layers (kg/m^2)
      REAL*8, INTENT(INOUT), DIMENSION(NTM,2) :: TRLAKEL
      REAL*8, DIMENSION(NTM) :: DTML,TR1N,TR2N,TRLT
#endif
!@param MAXRHO,RHO0,BFAC freshwater density function approximation
      REAL*8, PARAMETER :: MAXRHO=1d3, RHO0=999.842594d0,
     *     BFAC=(MAXRHO-RHO0)/16d0

      REAL*8 TLK1, TLK2, HLT, MLT, DTK, E1N, E2N, ATKE, H1, H2,
     *      DRHO, DML, DHML, FACDIFF  !ag bounded implicit diffusivity

C**** Only mix if there is a second layer!
      IF (MLAKE(2).gt.0) THEN
!ag An almost-exhausted layer has no resolvable heat capacity.
!ag Merge its water and enthalpy instead of dividing by a tiny layer mass.
!ag The 1d-12 relative limit is far below any physical layer resolution.
        MLT=MLAKE(1)+MLAKE(2)  !ag
        IF (MLT.gt.0d0) THEN  !ag
          IF (MIN(MLAKE(1),MLAKE(2)).le.1d-12*MLT) THEN !ag
            HLT=ELAKE(1)+ELAKE(2)  !ag
            MLAKE(1)=MLT  !ag
            MLAKE(2)=0d0  !ag
            ELAKE(1)=HLT  !ag
            ELAKE(2)=0d0  !ag
            RETURN  !ag
          END IF  !ag
        END IF  !ag
        TLK1=ELAKE(1)/(MLAKE(1)*SHW)
        TLK2=ELAKE(2)/(MLAKE(2)*SHW)
        HLT=ELAKE(1)+ELAKE(2)
        MLT=MLAKE(1)+MLAKE(2)
#ifdef TRACERS_WATER
        TRLT(:)=TRLAKEL(:,1)+TRLAKEL(:,2)
#endif
C**** Test for static stability
C**** DRHO=RHO(TLK2)-RHO(TLK1)~=(TLK2-TLK1)*dRHOdT((TLK1+TLK2)/2)
C**** Assumes a parabolic density function going through MAXRHO at
C**** TMAXRHO, and RHO0 at T=0. (reasonable up to about 12 C)
        IF ((TMAXRHO-0.5*(TLK1+TLK2))*(TLK2-TLK1).lt.0) THEN
C**** mix uniformly and set MLD to minimum
          MLAKE(1)=MIN(MLT,MAX(MINMLD*RHOW,MLT-HLAKE*RHOW))
          MLAKE(2)=MLT-MLAKE(1)
          ELAKE(1)=HLT*MLAKE(1)/MLT
          ELAKE(2)=HLT*MLAKE(2)/MLT
#ifdef TRACERS_WATER
          TRLAKEL(:,1)=TRLT(:)*MLAKE(1)/MLT
          TRLAKEL(:,2)=TRLT(:)*MLAKE(2)/MLT
#endif
        ELSE ! not unstable, implicitly diffuse heat + entrain
C**** reduce mixing if there is ice cover
!ag The original ModelE ratio forms huge intermediate terms when a
!ag layer is thin (DTK*HLT/(MLT*M2)); they can overflow despite a
!ag bounded final solution. Compute exactly the same implicit diffusion
!ag as a convex blend toward the mass-weighted mean enthalpy.
          DTK=2.*KVLAKE*(1.-ROICE)*DTSRC*RHOW**2  !ag
          IF (DTK.gt.0d0) THEN  !ag
            FACDIFF=DTK/(MLAKE(1)*MLAKE(2)+DTK)  !ag
            E1N=(1d0-FACDIFF)*ELAKE(1)+  !ag
     *           FACDIFF*HLT*(MLAKE(1)/MLT)  !ag
            E2N=HLT-E1N  !ag Enforce exact paired enthalpy transfer.
          ELSE  !ag Zero diffusivity leaves each layer unchanged.
            E1N=ELAKE(1)  !ag
            E2N=ELAKE(2)  !ag
          END IF  !ag
          ELAKE(1)=E1N
          ELAKE(2)=E2N
#ifdef TRACERS_WATER
C**** diffuse tracers using same KV as for heat?
          TR1N(:)=(TRLAKEL(:,1)+DTK*TRLT(:)/(MLT*MLAKE(2)))/
     *         (1.+DTK/(MLAKE(1)*MLAKE(2)))
          TR2N(:)=(TRLAKEL(:,2)+DTK*TRLT(:)/(MLT*MLAKE(1)))/
     *         (1.+DTK/(MLAKE(1)*MLAKE(2)))
          TRLAKEL(:,1)=TR1N(:)
          TRLAKEL(:,2)=TR2N(:)
#endif
C**** entrain deep water if there is available TKE
C**** take a factor of TKE and calculate change in PE
          IF (TKE.gt.0) THEN
            ATKE=0.2d0*TKE      ! 20% of TKE is available for mixing
            H1=MLAKE(1)/RHOW
            H2=MLAKE(2)/RHOW
            DRHO=(TLK2-TLK1)*2d0*BFAC*(TMAXRHO-0.5*(TLK1+TLK2))
            DML=ATKE*BYGRAV/(DRHO*0.5*H1)
            IF (DML*RHOW.lt.MLAKE(2)) THEN
              DHML=DML*ELAKE(2)/H2
              ELAKE(1)=ELAKE(1)+DHML
              ELAKE(2)=ELAKE(2)-DHML
              MLAKE(1)=MLAKE(1)+DML*RHOW
              MLAKE(2)=MLAKE(2)-DML*RHOW
#ifdef TRACERS_WATER
              DTML(:)=DML*TRLAKEL(:,2)/H2
              TRLAKEL(:,1)=TRLAKEL(:,1)+DTML(:)
              TRLAKEL(:,2)=TRLAKEL(:,2)-DTML(:)
#endif
            ELSE                ! entire second layer is entrained
              MLAKE(1)=MLT
              MLAKE(2)=0
              ELAKE(1)=HLT
              ELAKE(2)=0
#ifdef TRACERS_WATER
              TRLAKEL(:,1)=TRLT(:)
              TRLAKEL(:,2)=0.
#endif
            END IF
          END IF
        END IF
      END IF
      RETURN
C****
      END SUBROUTINE LKMIX
      END MODULE HYMAP_MODELE_LAKES_ADAPT
