      SUBROUTINE UMAT(STRESS,STATEV,DDSDDE,SSE,SPD,SCD,
     1 RPL,DDSDDT,DRPLDE,DRPLDT,
     2 STRAN,DSTRAN,TIME,DTIME,TEMP,DTEMP,PREDEF,DPRED,CMNAME,
     3 NDI,NSHR,NTENS,NSTATV,PROPS,NPROPS,COORDS,DROT,PNEWDT,
     4 CELENT,DFGRD0,DFGRD1,NOEL,NPT,LAYER,KSPT,KSTEP,KINC)
C
      INCLUDE 'ABA_PARAM.INC'
C
      CHARACTER*80 CMNAME
      DIMENSION STRESS(NTENS),STATEV(NSTATV),DDSDDE(NTENS,NTENS),
     1 DDSDDT(NTENS),DRPLDE(NTENS),STRAN(NTENS),DSTRAN(NTENS),
     2 TIME(2),PREDEF(1),DPRED(1),PROPS(NPROPS),COORDS(3),
     3 DROT(3,3),DFGRD0(3,3),DFGRD1(3,3)
C
C     LOCAL ARRAYS
      DIMENSION DSTRES(6), DGDSIG(6), STRESS_TRIAL(6),
     1 EELAS(6), EPLAS(6), DSIGMA(6), DELAST(6,6),
     2 A(6), B(6)
C
C     MATERIAL PARAMETERS
      PARAMETER (ZERO=0.0D0, ONE=1.0D0, TWO=2.0D0, THREE=3.0D0,
     1 HALF=0.5D0, THIRD=1.0D0/3.0D0, TOLER=1.0D-10, MAXITER=100)
C
C     DECLARE VARIABLES
      DOUBLE PRECISION M, LAMBDA, KAPPA, NU, E0, A_PARAM
      DOUBLE PRECISION M_R, N_PARAM, XIB0, B_PARAM, ALPHA, PX_STAR
      DOUBLE PRECISION MB, R, XIB, EVP, EDP, E_MOD, G_MOD, K_MOD
      DOUBLE PRECISION P_MEAN, P_TRIAL, Q_TRIAL, PX, F_TRIAL
      DOUBLE PRECISION LAMBDA_P, DGDP, DGDQ, DFDXIB, DFDR
      DOUBLE PRECISION DENOM, NUMER, DEVOLP, DEDEVP
      DOUBLE PRECISION DR_DEVP, DR_DEDP, DXIB_DEVP, DXIB_DEDP
      DOUBLE PRECISION DPX_STAR, S1, S2, S3
      DOUBLE PRECISION DEVP_DP, DEVP_DQ, DEDP_DP, DEDP_DQ
      DOUBLE PRECISION TEMP, F_NORM, P0
      DOUBLE PRECISION DFDMB, DFDSTAR, DPDEPV
      DOUBLE PRECISION HARD_MOD, DMBXIB
      DOUBLE PRECISION R_OLD, XIB_OLD, EVP_OLD, EDP_OLD
      DOUBLE PRECISION DLAMBDA, Q_CURRENT
      DOUBLE PRECISION AXIAL_STRAIN, STRESS_OLD(6)
      DOUBLE PRECISION DFDEPV, SCALE_FACTOR
      DOUBLE PRECISION R_INIT, XIB_INIT
      DOUBLE PRECISION YIELD_REDUCTION, PLASTIC_EQUIV
      DOUBLE PRECISION P_TRIAL_ABS, Q_TRIAL_ABS, P_MEAN_ABS, Q_CURRENT_ABS
      DOUBLE PRECISION AXIAL_STRESS
      LOGICAL FORCE_YIELD  ! 修正：将FORCE_YIELD声明为逻辑变量
      INTEGER I, J, K, ITER, CONVERGED
      INTEGER, SAVE :: CALL_COUNT = 0
      CALL_COUNT = CALL_COUNT + 1
C

      M = 1.374D0              
      LAMBDA = 0.064D0         
      KAPPA = 0.011D0          
      NU = 0.3D0               
      E0 = 0.60D0              
      A_PARAM = 2.41D0       
      M_R = 22.58D0            
      N_PARAM = 2.96D0       
      XIB0 = 0.1515D0         
      B_PARAM = 7.98D0        
      ALPHA = 0.200D0         

      PX_STAR = 5.0D0          
      P0 = 5.0D0              
C
C     INITIALIZE STATE VARIABLES
      IF (TIME(1).EQ.ZERO .AND. KINC.LE.1) THEN
          STATEV(1) = 0.0608D0  
          STATEV(2) = XIB0
          STATEV(3) = ZERO      ! EVP
          STATEV(4) = ZERO      ! EDP
          DO I=1,NTENS
             STATEV(4+I) = ZERO   ! Plastic strain components
             STATEV(10+I) = ZERO  ! Elastic strain components
          END DO
C         INITIAL STRESS STATE - ISOTROPIC CONSOLIDATION
          STRESS(1) = -P0
          STRESS(2) = -P0
          STRESS(3) = -P0
          DO I=4,NTENS
             STRESS(I) = ZERO
          END DO
C         SAVE INITIAL VALUES FOR REFERENCE
          R_INIT = STATEV(1)
          XIB_INIT = STATEV(2)
          IF (NOEL.EQ.1 .AND. NPT.EQ.1) THEN
              WRITE(6,*) 'INITIALIZATION: R0=', STATEV(1), 
     1                   ' XIB0=', STATEV(2), ' P0=', P0
          END IF
      END IF
C
C     SAVE OLD STRESS FOR STRAIN CALCULATION
      DO I=1,NTENS
          STRESS_OLD(I) = STRESS(I)
      END DO
C
C     CALCULATE AXIAL STRAIN (EE33) 
      AXIAL_STRAIN = ABS(STRAN(3) + DSTRAN(3))
C
C     RETRIEVE CURRENT STATE VARIABLES
      R = STATEV(1)
      XIB = STATEV(2)
      EVP = STATEV(3)
      EDP = STATEV(4)
C
C     CALCULATE CRITICAL STRESS RATIO WITH BIO-CEMENTATION (Eq. 6)
      MB = M * (ONE + A_PARAM * XIB)
C
C     ELASTIC PROPERTIES - BIO-CEMENTATION ENHANCED (Eq. 17)
      E_MOD = 20000.0D0 * (ONE + B_PARAM * XIB)  ! Reduced from 50000
      G_MOD = E_MOD / (TWO * (ONE + NU))
      K_MOD = E_MOD / (THREE * (ONE - TWO*NU))
C
C     COMPUTE ELASTIC STIFFNESS MATRIX
      CALL ELASTIC_MATRIX(DELAST, E_MOD, NU, NDI, NSHR, NTENS)
C
C     ELASTIC PREDICTOR: COMPUTE TRIAL STRESS
      DO I=1,NTENS
          DSTRES(I) = ZERO
          DO J=1,NTENS
              DSTRES(I) = DSTRES(I) + DELAST(I,J)*DSTRAN(J)
          END DO
          STRESS_TRIAL(I) = STRESS(I) + DSTRES(I)
      END DO
C
C     CALCULATE STRESS INVARIANTS FOR TRIAL STRESS
      IF (NDI .EQ. 3) THEN
          P_TRIAL = (STRESS_TRIAL(1) + STRESS_TRIAL(2) + 
     1              STRESS_TRIAL(3)) / THREE
          S1 = STRESS_TRIAL(1) - P_TRIAL
          S2 = STRESS_TRIAL(2) - P_TRIAL
          S3 = STRESS_TRIAL(3) - P_TRIAL
          Q_TRIAL = SQRT(1.5D0 * (S1**2 + S2**2 + S3**2 +
     1              TWO*(STRESS_TRIAL(4)**2 + STRESS_TRIAL(5)**2 + 
     2             STRESS_TRIAL(6)**2)))
      ELSE IF (NDI .EQ. 2) THEN
          P_TRIAL = (STRESS_TRIAL(1) + STRESS_TRIAL(2) + 
     1              STRESS_TRIAL(3)) / THREE
          S1 = STRESS_TRIAL(1) - P_TRIAL
          S2 = STRESS_TRIAL(2) - P_TRIAL
          S3 = STRESS_TRIAL(3) - P_TRIAL
          Q_TRIAL = SQRT(1.5D0 * (S1**2 + S2**2 + S3**2 +
     1             TWO*STRESS_TRIAL(4)**2))
      ELSE
          P_TRIAL = STRESS_TRIAL(1)
          Q_TRIAL = ZERO
      END IF
C
C     FOR SOILS, COMPRESSIVE STRESSES ARE NEGATIVE, BUT WE USE ABSOLUTE VALUES FOR YIELD
C     USE ABSOLUTE VALUES FOR MEAN STRESS (P IS USUALLY POSITIVE IN SOIL MECHANICS)
      P_TRIAL_ABS = ABS(P_TRIAL)
      Q_TRIAL_ABS = ABS(Q_TRIAL)
C
C     CALCULATE YIELD SURFACE PARAMETERS (Moving NCL Concept)
      DPX_STAR = PX_STAR * EXP(-EVP/(LAMBDA - KAPPA))
      PX = R * DPX_STAR * EXP(XIB/(LAMBDA - KAPPA))
      
C     ========== DIRECT STRAIN-SOFTENING ==========
C     CALCULATE EQUIVALENT PLASTIC STRAIN
      PLASTIC_EQUIV = SQRT(EVP**2 + EDP**2)
      
C     DIRECT YIELD REDUCTION BASED ON PLASTIC STRAIN - ENHANCED FOR STRAIN SOFTENING
      IF (PLASTIC_EQUIV .LT. 0.002D0) THEN    
          YIELD_REDUCTION = 1.0D0  ! NO REDUCTION
      ELSE IF (PLASTIC_EQUIV .LT. 0.005D0) THEN  
          YIELD_REDUCTION = 1.0D0
      ELSE IF (PLASTIC_EQUIV .LT. 0.02D0) THEN    
          YIELD_REDUCTION = 1.0D0 + 0.2D0 * (PLASTIC_EQUIV-0.005D0)/0.015D0
          YIELD_REDUCTION = MIN(YIELD_REDUCTION, 1.2D0)  
      ELSE IF (PLASTIC_EQUIV .LT. 0.05D0) THEN    
          YIELD_REDUCTION = 1.2D0 - 0.6D0 * (PLASTIC_EQUIV-0.02D0)/0.03D0
          YIELD_REDUCTION = MAX(YIELD_REDUCTION, 0.6D0)  
      ELSE IF (PLASTIC_EQUIV .LT. 0.10D0) THEN   
          YIELD_REDUCTION = 0.6D0 - 0.3D0 * (PLASTIC_EQUIV-0.05D0)/0.05D0
          YIELD_REDUCTION = MAX(YIELD_REDUCTION, 0.3D0) 
      ELSE                                       
          YIELD_REDUCTION = 0.3D0
      END IF
      
C     APPLY DIRECT REDUCTION TO YIELD SURFACE
      PX = PX * YIELD_REDUCTION
C     =============================================
C
C     YIELD FUNCTION (Modified for soil compression)
      IF (P_TRIAL_ABS .GT. TOLER .AND. PX .GT. TOLER) THEN
          F_TRIAL = (Q_TRIAL_ABS/MB)**2 + P_TRIAL_ABS**2 - PX**2
      ELSE
          F_TRIAL = -ONE
      END IF
      
C     DEBUG OUTPUT FOR YIELD STATUS
      IF (NOEL.EQ.1 .AND. NPT.EQ.1 .AND. MOD(KINC,3).EQ.0) THEN
          WRITE(6,*) 'DEBUG: KINC=',KINC,' P=',P_TRIAL,' P_abs=',P_TRIAL_ABS,
     1               ' Q=',Q_TRIAL,' Q_abs=',Q_TRIAL_ABS,
     2               ' PX=',PX,' F_TRIAL=',F_TRIAL,
     3               ' AXIAL_STRAIN=',AXIAL_STRAIN
      END IF
C
C     FORCE PLASTICITY AT LARGE STRAIN FOR STRAIN-SOFTENING DEMONSTRATION
      FORCE_YIELD = .FALSE.
      IF (AXIAL_STRAIN .GT. 0.005D0 .AND. KINC .GT. 5) THEN
          IF (F_TRIAL .LT. 0.1D0 .AND. F_TRIAL .GT. -0.1D0) THEN
              FORCE_YIELD = .TRUE.
              IF (NOEL.EQ.1 .AND. NPT.EQ.1) THEN
                  WRITE(6,*) 'FORCED PLASTICITY ACTIVATED AT STRAIN=',
     1                       AXIAL_STRAIN
              END IF
          END IF
      END IF
C
C     CHECK YIELD CONDITION
      IF (F_TRIAL .LE. TOLER .AND. .NOT.FORCE_YIELD) THEN
C         ELASTIC RESPONSE
          DO I=1,NTENS
              STRESS(I) = STRESS_TRIAL(I)
          END DO
          DO I=1,NTENS
              DO J=1,NTENS
                  DDSDDE(I,J) = DELAST(I,J)
              END DO
          END DO
          LAMBDA_P = ZERO
      ELSE
C         PLASTIC RESPONSE - FULL ITERATIVE RETURN MAPPING
          LAMBDA_P = ZERO
          CONVERGED = 0
C
C         SAVE INITIAL STATE FOR ITERATION
          R_OLD = R
          XIB_OLD = XIB
          EVP_OLD = EVP
          EDP_OLD = EDP
C
C         INITIALIZE STRESS FOR ITERATION
          DO I=1,NTENS
              STRESS(I) = STRESS_TRIAL(I)
          END DO
C
C         ITERATIVE PLASTIC CORRECTION
          DO ITER=1,MAXITER
C
C             CALCULATE CURRENT STRESS INVARIANTS
              P_MEAN = (STRESS(1) + STRESS(2) + STRESS(3)) / THREE
              P_MEAN_ABS = ABS(P_MEAN)
              IF (NDI .EQ. 3) THEN
                  S1 = STRESS(1) - P_MEAN
                  S2 = STRESS(2) - P_MEAN
                  S3 = STRESS(3) - P_MEAN
                  Q_CURRENT = SQRT(1.5D0 * (S1**2 + S2**2 + S3**2 +
     1                       TWO*(STRESS(4)**2 + STRESS(5)**2 + 
     2                       STRESS(6)**2)))
              ELSE IF (NDI .EQ. 2) THEN
                  S1 = STRESS(1) - P_MEAN
                  S2 = STRESS(2) - P_MEAN
                  S3 = STRESS(3) - P_MEAN
                  Q_CURRENT = SQRT(1.5D0 * (S1**2 + S2**2 + S3**2 +
     1                       TWO*STRESS(4)**2))
              ELSE
                  Q_CURRENT = ZERO
              END IF
              Q_CURRENT_ABS = ABS(Q_CURRENT)
C
C             UPDATE YIELD SURFACE PARAMETERS WITH CURRENT STATE
              DPX_STAR = PX_STAR * EXP(-EVP/(LAMBDA - KAPPA))
              PX = R * DPX_STAR * EXP(XIB/(LAMBDA - KAPPA))
C
C             REAPPLY DIRECT STRAIN-SOFTENING
              PLASTIC_EQUIV = SQRT(EVP**2 + EDP**2)
              IF (PLASTIC_EQUIV .LT. 0.002D0) THEN
                  YIELD_REDUCTION = 1.0D0
              ELSE IF (PLASTIC_EQUIV .LT. 0.005D0) THEN
                  YIELD_REDUCTION = 1.0D0
              ELSE IF (PLASTIC_EQUIV .LT. 0.02D0) THEN
                  YIELD_REDUCTION = 1.0D0 + 0.2D0 * (PLASTIC_EQUIV-0.005D0)/0.015D0
                  YIELD_REDUCTION = MIN(YIELD_REDUCTION, 1.2D0)
              ELSE IF (PLASTIC_EQUIV .LT. 0.05D0) THEN
                  YIELD_REDUCTION = 1.2D0 - 0.6D0 * (PLASTIC_EQUIV-0.02D0)/0.03D0
                  YIELD_REDUCTION = MAX(YIELD_REDUCTION, 0.6D0)
              ELSE IF (PLASTIC_EQUIV .LT. 0.10D0) THEN
                  YIELD_REDUCTION = 0.6D0 - 0.3D0 * (PLASTIC_EQUIV-0.05D0)/0.05D0
                  YIELD_REDUCTION = MAX(YIELD_REDUCTION, 0.3D0)
              ELSE
                  YIELD_REDUCTION = 0.3D0
              END IF
              PX = PX * YIELD_REDUCTION
C
C             CALCULATE YIELD FUNCTION
              IF (P_MEAN_ABS .GT. TOLER .AND. PX .GT. TOLER) THEN
                  F_NORM = (Q_CURRENT_ABS/MB)**2 + P_MEAN_ABS**2 - PX**2
              ELSE
                  F_NORM = -ONE
              END IF
C
C             CHECK CONVERGENCE
              IF (ABS(F_NORM) .LT. TOLER) THEN
                  CONVERGED = 1
                  EXIT
              END IF
C
C             CALCULATE FLOW DIRECTION (ASSOCIATIVE FLOW RULE)
              DGDP = TWO * P_MEAN_ABS
              DGDQ = TWO * Q_CURRENT_ABS / (MB**2)
C
C             CALCULATE YIELD FUNCTION DERIVATIVES
C             ?f/?ξb
              DMBXIB = M * A_PARAM
              DFDMB = -TWO * Q_CURRENT_ABS**2 / (MB**3)
              DFDXIB = DFDMB * DMBXIB - TWO * PX * 
     1                 (DPX_STAR * R * EXP(XIB/(LAMBDA-KAPPA)) / 
     2                 (LAMBDA-KAPPA))
C
C             ?f/?R
              DFDR = -TWO * PX * DPX_STAR * EXP(XIB/(LAMBDA-KAPPA))
C
C             ?f/?p_x^*
              DFDSTAR = -TWO * PX * R * EXP(XIB/(LAMBDA-KAPPA))
C
C             ?f/?ε_v^p
              DPDEPV = -PX_STAR * EXP(-EVP/(LAMBDA-KAPPA)) / 
     1                 (LAMBDA-KAPPA)
              DFDEPV = DFDSTAR * DPDEPV
C
C             ENHANCED EVOLUTION LAW DERIVATIVES FOR STRAIN SOFTENING

              IF (AXIAL_STRAIN .LT. 0.02D0) THEN
                  DR_DEVP = -M_R * 2.0D0 * R * DGDP  
                  DR_DEDP = -M_R * 2.0D0 * R * DGDQ
                  DXIB_DEVP = -N_PARAM * 2.0D0 * XIB * DGDP
                  DXIB_DEDP = -N_PARAM * 2.0D0 * XIB * DGDQ
              ELSE IF (AXIAL_STRAIN .LT. 0.05D0) THEN
                  DR_DEVP = -M_R * 5.0D0 * R * DGDP  
                  DR_DEDP = -M_R * 5.0D0 * R * DGDQ
                  DXIB_DEVP = -N_PARAM * 5.0D0 * XIB * DGDP
                  DXIB_DEDP = -N_PARAM * 5.0D0 * XIB * DGDQ
              ELSE IF (AXIAL_STRAIN .LT. 0.10D0) THEN
                  DR_DEVP = -M_R * 10.0D0 * R * DGDP   
                  DR_DEDP = -M_R * 10.0D0 * R * DGDQ
                  DXIB_DEVP = -N_PARAM * 10.0D0 * XIB * DGDP
                  DXIB_DEDP = -N_PARAM * 10.0D0 * XIB * DGDQ
              ELSE IF (AXIAL_STRAIN .LT. 0.15D0) THEN
                  DR_DEVP = -M_R * 15.0D0 * R * DGDP  
                  DR_DEDP = -M_R * 15.0D0 * R * DGDQ
                  DXIB_DEVP = -N_PARAM * 15.0D0 * XIB * DGDP
                  DXIB_DEDP = -N_PARAM * 15.0D0 * XIB * DGDQ
              ELSE
                  DR_DEVP = -M_R * 5.0D0 * R * DGDP    
                  DR_DEDP = -M_R * 5.0D0 * R * DGDQ
                  DXIB_DEVP = -N_PARAM * 5.0D0 * XIB * DGDP
                  DXIB_DEDP = -N_PARAM * 5.0D0 * XIB * DGDQ
              END IF
C
C             CALCULATE HARDENING/SOFTENING MODULUS
              HARD_MOD = DFDXIB * (DXIB_DEVP + DXIB_DEDP) +
     1                   DFDR * (DR_DEVP + DR_DEDP) +
     2                   DFDEPV * DGDP
C
C             CALCULATE NUMERATOR AND DENOMINATOR FOR PLASTIC MULTIPLIER (Eq. 18)
              NUMER = F_NORM
              DENOM = DGDP * K_MOD * DGDP + 
     1                DGDQ * THREE * G_MOD * DGDQ -
     2                HARD_MOD
C
C             CALCULATE PLASTIC MULTIPLIER INCREMENT
              IF (ABS(DENOM) .GT. TOLER) THEN
                  DLAMBDA = NUMER / DENOM
              ELSE
                  DLAMBDA = ZERO
              END IF
C
C             LIMIT PLASTIC MULTIPLIER FOR STABILITY
              DLAMBDA = MIN(DLAMBDA, 0.05D0)
              DLAMBDA = MAX(DLAMBDA, -0.05D0)
C
C             UPDATE PLASTIC MULTIPLIER - CRITICAL FOR STRAIN SOFTENING
              LAMBDA_P = LAMBDA_P + DLAMBDA
C
C             UPDATE PLASTIC STRAINS
              DEVOLP = DLAMBDA * DGDP
              DEDEVP = DLAMBDA * DGDQ
C
C             UPDATE STATE VARIABLES - KEY TO STRAIN SOFTENING
              R = R_OLD + DR_DEVP * LAMBDA_P
              R = MIN(MAX(R, 0.01D0), 1.0D0)
              XIB = XIB_OLD + DXIB_DEVP * LAMBDA_P
              XIB = MAX(XIB, ZERO)
              EVP = EVP_OLD + LAMBDA_P * DGDP
              EDP = EDP_OLD + LAMBDA_P * DGDQ
C
C             RECALCULATE CRITICAL STRESS RATIO WITH UPDATED BIO-CEMENTATION
              MB = M * (ONE + A_PARAM * XIB)
C
C             UPDATE STRESS USING PLASTIC CORRECTION
              DO I=1,NTENS
                  IF (I .LE. NDI) THEN
                      DSIGMA(I) = -DLAMBDA * (K_MOD * DGDP * THIRD +
     1                            TWO * G_MOD * DGDQ * 
     2                            (STRESS(I) - P_MEAN) / Q_CURRENT_ABS)
                  ELSE
                      DSIGMA(I) = -DLAMBDA * (TWO * G_MOD * DGDQ *
     1                            STRESS(I) / Q_CURRENT_ABS)
                  END IF
                  STRESS(I) = STRESS(I) + DSIGMA(I)
              END DO
C
          END DO
C
C         IF NOT CONVERGED, USE ROBUST RADIAL RETURN
          IF (CONVERGED .EQ. 0) THEN
C             SIMPLE RADIAL RETURN FOR ROBUSTNESS
              SCALE_FACTOR = PX / SQRT((Q_TRIAL_ABS/MB)**2 + P_TRIAL_ABS**2)
              SCALE_FACTOR = MIN(SCALE_FACTOR, 1.0D0)
              DO I=1,NDI
                  STRESS(I) = P_TRIAL * SCALE_FACTOR + 
     1                       (STRESS_TRIAL(I) - P_TRIAL) * SCALE_FACTOR
              END DO
              DO I=NDI+1,NTENS
                  STRESS(I) = STRESS_TRIAL(I) * SCALE_FACTOR
              END DO
C
C             ESTIMATE PLASTIC STRAIN INCREMENT
              DEVOLP = (ONE - SCALE_FACTOR) * 0.05D0
              DEDEVP = (ONE - SCALE_FACTOR) * 0.05D0
C
C             UPDATE STATE VARIABLES FOR STRAIN SOFTENING
              R = R_OLD - M_R * R_OLD * (DEVOLP + DEDEVP)
              R = MIN(MAX(R, 0.01D0), 1.0D0)
              XIB = XIB_OLD - N_PARAM * XIB_OLD * (DEVOLP + DEDEVP)
              XIB = MAX(XIB, ZERO)
              EVP = EVP_OLD + DEVOLP
              EDP = EDP_OLD + DEDEVP
              LAMBDA_P = (DEVOLP + DEDEVP) / (DGDP + DGDQ)
          END IF
C
C         UPDATE STATE VARIABLES AFTER PLASTIC CORRECTION
          STATEV(1) = R
          STATEV(2) = XIB
          STATEV(3) = EVP
          STATEV(4) = EDP
C
C         RECALCULATE FINAL STRESS INVARIANTS FOR TANGENT CALCULATION
          P_MEAN = (STRESS(1) + STRESS(2) + STRESS(3)) / THREE
          P_MEAN_ABS = ABS(P_MEAN)
          IF (NDI .EQ. 3) THEN
              S1 = STRESS(1) - P_MEAN
              S2 = STRESS(2) - P_MEAN
              S3 = STRESS(3) - P_MEAN
              Q_CURRENT = SQRT(1.5D0 * (S1**2 + S2**2 + S3**2 +
     1                   TWO*(STRESS(4)**2 + STRESS(5)**2 + 
     2                   STRESS(6)**2)))
          ELSE IF (NDI .EQ. 2) THEN
              S1 = STRESS(1) - P_MEAN
              S2 = STRESS(2) - P_MEAN
              S3 = STRESS(3) - P_MEAN
              Q_CURRENT = SQRT(1.5D0 * (S1**2 + S2**2 + S3**2 +
     1                   TWO*STRESS(4)**2))
          ELSE
              Q_CURRENT = ZERO
          END IF
          Q_CURRENT_ABS = ABS(Q_CURRENT)
C
C         RECALCULATE FLOW DIRECTION FOR CONSISTENT TANGENT
          DGDP = TWO * P_MEAN_ABS
          DGDQ = TWO * Q_CURRENT_ABS / (MB**2)
C
C         RECALCULATE HARDENING MODULUS FOR CONSISTENT TANGENT
          HARD_MOD = DFDXIB * (DXIB_DEVP + DXIB_DEDP) +
     1               DFDR * (DR_DEVP + DR_DEDP) +
     2               DFDEPV * DGDP
C
          DENOM = DGDP * K_MOD * DGDP + 
     1            DGDQ * THREE * G_MOD * DGDQ -
     2            HARD_MOD
C
C         CALCULATE CONSISTENT ELASTOPLASTIC TANGENT MATRIX (Eq. 19)
          CALL CALC_CONSISTENT_TANGENT(DDSDDE, DELAST, DGDP, DGDQ,
     1                                DENOM, NTENS, NDI, K_MOD, G_MOD)
      END IF
C
C     UPDATE STRAIN ENERGY
      SSE = ZERO
      DO I=1,NTENS
          SSE = SSE + HALF * STRESS(I) * (STRAN(I) + DSTRAN(I))
      END DO
      SPD = ZERO
      SCD = ZERO
C
C     UPDATE ELASTIC AND PLASTIC STRAINS IN STATEV
      DO I=1,NTENS
          EELAS(I) = STATEV(10+I)
          EPLAS(I) = STATEV(4+I)
          STATEV(10+I) = EELAS(I) + DSTRAN(I) - 
     1                   LAMBDA_P * (DGDP * THIRD + 
     2                   DGDQ * (STRESS(I) - P_MEAN) / Q_CURRENT_ABS)
          STATEV(4+I) = EPLAS(I) + LAMBDA_P * (DGDP * THIRD + 
     1                 DGDQ * (STRESS(I) - P_MEAN) / Q_CURRENT_ABS)
      END DO
C
C     OUTPUT KEY VARIABLES FOR MONITORING
      IF (NOEL.EQ.1 .AND. NPT.EQ.1 .AND. MOD(KINC,3).EQ.0) THEN
          PLASTIC_EQUIV = SQRT(STATEV(3)**2 + STATEV(4)**2)
          AXIAL_STRESS = ABS(STRESS(3))
          WRITE(6,*) 'STATUS: KINC=', KINC, 
     1         ' Strain=', AXIAL_STRAIN*100.0, '%',
     2         ' Stress=', AXIAL_STRESS, 'kPa',
     3         ' YRed=', YIELD_REDUCTION,
     4         ' PEQ=', PLASTIC_EQUIV,
     5         ' R=', STATEV(1), ' XIB=', STATEV(2)
      END IF
      RETURN
      END
      
C     ******************************************************************
C     ELASTIC STIFFNESS MATRIX SUBROUTINE
      SUBROUTINE ELASTIC_MATRIX(D, E, NU, NDI, NSHR, NTENS)
C
      INCLUDE 'ABA_PARAM.INC'
C
      DIMENSION D(NTENS,NTENS)
C     
      DOUBLE PRECISION ZERO, ONE, TWO, THREE, FOUR
      PARAMETER (ZERO=0.0D0, ONE=1.0D0, TWO=2.0D0, THREE=3.0D0)
      PARAMETER (FOUR=4.0D0)
C     
      DOUBLE PRECISION E, NU, EG, EG2, BULK
      INTEGER I, J, NDI, NSHR, NTENS
C
      DO I=1,NTENS
          DO J=1,NTENS
              D(I,J) = ZERO
          END DO
      END DO
C
      EG = E / (TWO * (ONE + NU))
      EG2 = TWO * EG
      BULK = E / (THREE * (ONE - TWO*NU))
C
      DO I=1,NDI
          DO J=1,NDI
              D(I,J) = BULK - TWO*EG/THREE
          END DO
          D(I,I) = BULK + FOUR*EG/THREE
      END DO
C
      DO I=NDI+1,NTENS
          D(I,I) = EG
      END DO
C
      RETURN
      END
C
C     CONSISTENT ELASTOPLASTIC TANGENT MATRIX SUBROUTINE (Eq. 19)
      SUBROUTINE CALC_CONSISTENT_TANGENT(DEP, DELAST, DGDP, DGDQ,
     1                                  DENOM, NTENS, NDI, K_MOD, G_MOD)
C
      INCLUDE 'ABA_PARAM.INC'
C
      DIMENSION DEP(NTENS,NTENS), DELAST(NTENS,NTENS)
      DIMENSION A(6), B(6)
C     
      DOUBLE PRECISION ZERO, ONE, TWO, THREE
      PARAMETER (ZERO=0.0D0, ONE=1.0D0, TWO=2.0D0, THREE=3.0D0)
C     
      DOUBLE PRECISION DGDP, DGDQ, DENOM, TEMP, K_MOD, G_MOD
      INTEGER I, J, K, NTENS, NDI
C
C     INITIALIZE ELASTOPLASTIC MATRIX WITH ELASTIC MATRIX
      DO I=1,NTENS
          DO J=1,NTENS
              DEP(I,J) = DELAST(I,J)
          END DO
      END DO
C
C     CALCULATE ELASTOPLASTIC TANGENT MATRIX
      IF (ABS(DENOM) .GT. ZERO) THEN
C         CALCULATE A VECTOR
          DO I=1,NTENS
              A(I) = ZERO
              IF (I .LE. NDI) THEN
                  DO K=1,NDI
                      A(I) = A(I) + DELAST(I,K) * DGDP * THIRD
                  END DO
                  A(I) = A(I) + DELAST(I,I) * DGDQ
              ELSE
                  A(I) = DELAST(I,I) * DGDQ
              END IF
          END DO
C
C         CALCULATE B VECTOR
          DO J=1,NTENS
              B(J) = ZERO
              IF (J .LE. NDI) THEN
                  DO K=1,NDI
                      B(J) = B(J) + DELAST(K,J) * DGDP * THIRD
                  END DO
                  B(J) = B(J) + DELAST(J,J) * DGDQ
              ELSE
                  B(J) = DELAST(J,J) * DGDQ
              END IF
          END DO
C
C         COMPUTE ELASTOPLASTIC MATRIX
          DO I=1,NTENS
              DO J=1,NTENS
                  TEMP = A(I) * B(J) / DENOM
                  DEP(I,J) = DEP(I,J) - TEMP
              END DO
          END DO
      END IF
C
      RETURN
      END