      MODULE EIRMOD_LOCATE
c  eirene_locat0:
c  eirene_locat1:
c  eirene_locat2:  deallocate temporary arrays

      USE EIRMOD_PRECISION
      USE EIRMOD_PARMMOD
      USE EIRMOD_COMUSR
      USE EIRMOD_CESTIM
      USE EIRMOD_CCONA
      USE EIRMOD_CLOGAU
      USE EIRMOD_CUPD
      USE EIRMOD_CPOLYG
      USE EIRMOD_CGRID
      USE EIRMOD_CSPEZ
      USE EIRMOD_CZT1
      USE EIRMOD_CTRCEI
      USE EIRMOD_CGEOM
      USE EIRMOD_CTETRA
      USE EIRMOD_COMPRT
      USE EIRMOD_COMNNL
      USE EIRMOD_COMSOU
      USE EIRMOD_COMSPL
      USE EIRMOD_CLGIN
      USE EIRMOD_COUTAU
      USE EIRMOD_COMXS
      USE EIRMOD_CTRIG
      USE EIRMOD_CRAND
      USE EIRMOD_CSPEI
      USE EIRMOD_CFPLK
      USE EIRMOD_PHOTON
      USE EIRMOD_SAMVOL, ONLY: EIRENE_SAMVL1
      USE EIRMOD_RANF, ONLY: RANF_EIRENE
      USE EIRMOD_ADDCOL, ONLY: EIRENE_ADDNOR
      USE EIRMOD_VELOCX, ONLY: EIRENE_VELOCX
      USE EIRMOD_SWITCH_PARTINFO, ONLY: EIRENE_SWITCH_PARTINFO
      USE EIRMOD_SAMSRF, ONLY: EIRENE_SAMSF1
      USE EIRMOD_STDCOL, ONLY: EIRENE_STDNOR
      USE EIRMOD_SPUTER, ONLY: EIRENE_SPUTR1
      USE EIRMOD_REFLEC, ONLY: EIRENE_REFLC1
      USE EIRMOD_PLT2D, ONLY: EIRENE_CHCTRC
      USE EIRMOD_SHEATH, ONLY: EIRENE_SHEATH

      IMPLICIT NONE
      PRIVATE

      PUBLIC :: EIRENE_LOCAT0, EIRENE_LOCAT1,
     .          EIRENE_LOCAT2

      REAL(DP), ALLOCATABLE, SAVE :: WMM(:), WEISPZ(:), X1LINE(:,:),
     .                               X2LINE(:,:)
      REAL(DP), SAVE :: SNORM
      INTEGER, SAVE :: NEMOD1, NEMOD2, NEMOD3, NEMDSP
      INTEGER, ALLOCATABLE, SAVE :: IICSOR(:), ITISOR(:),
     .                              IUPSOR(:), IFPSOR(:)
      INTEGER, SAVE :: NLIMSQ
      INTEGER, EXTERNAL :: EIRENE_IDEZ

cym copied from subroutine LOCATE1 -> threadprivate because of save

      REAL(DP) :: DUMT(3),DUMV(3)
      REAL(DP) :: YIELD1, YIELD2, FMASS, FCHAR, VELXS, VELYS,
     .          VELZS, E0S, WEIGHS, VELS, FLX, VPARZ, VPAR, VTERM,
     .          VPERP, VPARX, VPARY,
     .          ESHET,
     .          GAMMA,
     .          VYSPTP, VZSPTP, ESPTC, ESPTP, VSPTP, VXSPTP, VSPTC, SG,
     .          VXSPTC, VYSPTC, VZSPTC, ZEP1, CUR,
     .          EMAX, VWD, VXWD, VYWD, VZWD, CS, VELQ, VO, SUMM,
     .          VXO, VYO, VZO, DAT, RSQDV, RSQDV2, DML, FR, DIO, DPL,
     .          TIWD, TEWD, DPH
      REAL(DP) :: VEL_B, VELX_B, VELY_B, VELZ_B, VN
cym allocatable too
c      real(dp) :: cflag(7,MSTOR0)
      real(dp), allocatable :: cflag(:,:)

      real(dp) :: weight_b1,weight_b2,e0_b1,e0_b2
      REAL(DP) :: A, ZV, YSPTWL
cym have to be changed to allocatable
c      REAL(DP) :: VXWL(NPLS), VYWL(NPLS), VZWL(NPLS), VPWL(NPLS),
c     .            TIWL(NPLS), DIWL(NPLS), EFWL(NPLS),
c     .            CUMDIS(0:NREC), ZIWL(NPLS)
      REAL(DP), allocatable :: VXWL(:), VYWL(:), VZWL(:), VPWL(:),
     .             TIWL(:), DIWL(:), EFWL(:), CUMDIS(:), ZIWL(:)
      REAL(DP) :: SHWL, TEWL
cym end change

      INTEGER :: ISSPTP, ISSPTC, ISTS, ISPZS, IRRC,
     .           ISTEP,
     .           NFLAG,
     .           IPLV, IDUM, IO, NO, IPL,
     .           IPLTI, KK,
     .           ITYP_OLD, IOLD, IGASP_OLD, IGASC_OLD
      LOGICAL :: NLSPUT, NLTST, NL_add_Doppler

      INTEGER :: NPANUO, NCELLT,
     .           ityp_b1,ityp_b2,ipls_b1,ipls_b2,ISECT, I1, I2, IM, IMP,
     .           ILINE, ITRSF, ICOS, ISOR, INDTEC

      INTEGER :: IRET, IDIMM

cym adding externals
      real(dp), external :: EIRENE_EMAXW, EIRENE_FTABRC1

#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP threadprivate(DUMT, DUMV,
!$OMP& YIELD1, YIELD2, FMASS, FCHAR, VELXS, VELYS,
!$OMP& VELZS, E0S, WEIGHS, VELS, FLX, VPARZ, VPAR, VTERM,
!$OMP& VPERP, VPARX, VPARY,
!$OMP& ESHET,
!$OMP& GAMMA,
!$OMP& VYSPTP, VZSPTP, ESPTC, ESPTP, VSPTP, VXSPTP, VSPTC, SG,
!$OMP& VXSPTC, VYSPTC, VZSPTC, ZEP1, CUR,
!$OMP& EMAX, VWD, VXWD, VYWD, VZWD, CS, VELQ, VO, SUMM,
!$OMP& VXO, VYO, VZO, DAT, RSQDV, RSQDV2, DML, FR, DIO, DPL,
!$OMP& TIWD, TEWD, DPH,
!$OMP& VEL_B, VELX_B, VELY_B, VELZ_B, VN,
!$OMP& cflag,
!$OMP& weight_b1,weight_b2,e0_b1,e0_b2,
!$OMP& A, ZV,
!$OMP& VXWL, VYWL, VZWL, VPWL,
!$OMP& TIWL, DIWL, EFWL, SHWL, TEWL, ZIWL,
cym - ITER case
!$OMP& WEISPZ,
cym
!$OMP& CUMDIS,
!$OMP& ISSPTP, ISSPTC, ISTS, ISPZS, IRRC,
!$OMP& ISTEP,
!$OMP& NFLAG,
!$OMP& IPLV, IDUM, IO, NO, IPL,
!$OMP& IPLTI, KK,
!$OMP& ITYP_OLD, IOLD, IGASP_OLD, IGASC_OLD,
!$OMP& NLSPUT, NLTST, NL_add_Doppler,
!$OMP& NPANUO, NCELLT,
!$OMP& ityp_b1,ityp_b2,ipls_b1,ipls_b2,ISECT, I1, I2, IM, IMP,
!$OMP& ILINE, ITRSF, ICOS, ISOR, INDTEC,
!$OMP& IRET, IDIMM)

!HJL      save
#endif

      CONTAINS

c  jan 05:  2nd bulk secondary for irrc processes in pppl, eppl
c          (also affected: comxs, xstrc, xsectp)
c
c  for testing sampling and evaluation of line profiles:
c  re-activate ILOOP loop, plot e-spectrum sampled with ph_energy
c                          plot e-spectrum evaluated with ph_getcoeff
c  jet 2005, patch 1:
c  nov.05:  step functions shstep and elstep connected.
c           shwl in parameter list for calls to smvol1, smpnt1, smsrf1.
c           shstep overrules all other sheath options, if shstep (=shwl) gt.0
c           elstep is now nemod1=8,9  (was previously: -2, -3, but this
c           could not be chosen in input, due to use of IDEZ function for nemods)
c
!PB 12.01.06: index "ind" added to update_spectrum indicating particle starts on surface
!PB 02.03.06: store start point of trajectory
cdr 12.05.06: argument vn added to ph_energy, for doppler+motional stark effect
c             directly to be included in line shape sampling
!pb 27.09.06: spttot updated with sputtering of bulk ions (total sputtered flux tally)
!pb           spatial resolution of sptpl and spttot added
!pb  8.11.06: set timestep index for time-dependent mode
cdr         : as SORLIM can be negative, to call SAMUSR for spatial coordinates.
cdr           For T (time) sampling: currently: 4th digit of SORLIM and ISOR=ABS(SORLIM)
!pb 08.11.06: definition of splitting arrays changed
!             RSPLST(NLEVEL,1:NPARTC) --> RSPLST(1:NPARTC,NLEVEL)
!             ISPLST(NLEVEL,1:MPARTC) --> ISPLST(1:MPARTC,NLEVEL)
!   04.01.07: updating of sputter tallies ordered as in ESCAPE
c
cdr 22.09.14: updating of revised sputter tallies (resolved wrt. emitted species index)
cdr 24.09.14: levgeo=2, surface normal on radial surface from algebraic relation, rather than from polygon
cdr           levgeo=2 and 1D run: no polygons are set anymore.
cdr oct   14: weight now as argument in velocs (not via comprt).
CDR           RSQDV2: factor for Mach number conversion to cm/s
cdr           also: scoring sputter tallies revised, igasp,igasc=0 option:
cdr           means: score (if sputtered particle species found), but do not follow.
cdr           to be done: epel volume tally (electron energy loss associated with vol.rec,
cdr                       or with sheath, etc)
cdr july  15: correction for levgeo=10: do not modify nrcell, even if nlsrfx
cdr nov 15 :  species index eppl added.
cdr oct 17 :  code unification/reduction: set species pointer, near 5000
cdr           Could be done earlier, and also simplify code here in locate already
cdr nov.17 :  remove dead option: nlstor
cdr jan.18 :  IND flag different now in update_sptflx.
cdr           New arguments in update_surface.
cdr           update_surface also called for outgoing bulk particle fluxes
cdr feb 18 :  M.R.:  bug fix re WEIGHT in one-by-one resampling from census.
cdr           (was proprietary option, no effects for 3rd parties).
cdr mar 18 :  prepare missing option: MSURF in case of levgeo=5 plus additional surfaces
cdr
c  old option:
c              sorind=irrc for volume sources
c  new option (additionally):
c              sorind=0 for volume sources
c              then: automatically detect all relevant irrc and
c                    sample, if more than one:
c                    1.) ipls (must be specified), and icell
c                    2.) find irrc (random) amongst tabrc1
c                    3.) find ityp, iatm,....
c
c

C
C  LOCATE MONTE CARLO PARTICLE
C
C  CALLED AT SUBROUTINE LOCAT0 AT INITIALISATION FOR EACH STRATUM ISTRA
C     PURPOSE: PRECOMPUTING SOME QUANTITIES TO SPEED UP RANDOM SAMPLING
C              DURING PARTICLE TRACING
C
C  CALLED AT SUBROUTINE LOCAT1 FOR EACH NEW LAUNCHED MONTE CARLO TRAJECTORY
C  FROM PARTICLE LOOP IN SUBR. MCARLO
C     PURPOSE: SET INITIAL TEST FLIGHT STATE, DEFINED BY THE VARIABLES
C              NO. 1 ... TO NPARTC, AND 1 ... TO MPARTC OF COMMON BLOCK "COMPRT"
C              I.E.,
C                  X0... TO IUPDTE
C     UPDATE SOURCE ESTIMATORS FOR BALANCES: PPPL,PPML,PPAT, EPPL,  ETC.
C     UPDATE CUMULATED SOURCE WEIGHT FOR SCALING: WTOTA, WTOTP, ETC.
C
C
C  CALLED PROGRAMS: SAMPNT (POINT SOURCE)
C                   SAMLNE (LINE SOURCE) (NOT READY)
C                   SAMSRF (SURFACE SOURCE)
C                   SAMVOL (VOLUME SOURCE)
C  LOCAL VARIABLES: TEWL,TIWL(IPLS),DIWL(IPLS),ZIWL(IPLS),
C                   VXWL(IPLS),VYWL(IPLS),VZWL(IPLS),EFWL(IPLS),SHWL
C
C                   THESE ARE BACKGROUND PARAMETERS USED FOR SAMPLING
C                   IN VELOCITY SPACE, IN CASE NLPLS, I.E., IF THE
C                   TEST FLIGHT STARTS AS BACKGROUND PARTICLE, THEN
C                   "RECOMBINING" INTO A TEST PARTICLE
C                   EG. AT A SURFACE (NLSRF) OR IN THE VOLUME (NLVOL)
C                   IN THE OPPOSITE CASE (.NOT.NLPLS) PARAMETERS
C                   FOR THE SAMPLING DISTRIBUTION ARE SPECIFIED
C                   BY INPUT PARAMETERS IN BLOCK 7.,EG. SORENE,SORENI
C                   SORVDX,SORVDY,SORVDZ AND APPROPRIATE NEMOD2 AND
C                   NEMOD3 FLAGS
C
C                   WEISPZ(ISPZ):
C
C                   ANALOG SPECIES SAMPLING DISTRIBUTION
C                   SPECIES SAMPLING MAY ALSO BE DONE BY BIASED SOURCE
C                   SAMPLING, USING THE DATM,DMOL,DION OR DPLS DISTRIB.
C
      SUBROUTINE EIRENE_LOCAT0
      IMPLICIT NONE
      REAL(DP) :: SUMM, SUM1
      INTEGER :: JSPZ, ISOUR, ISRFS, IDUMM, I

#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP THREADPRIVATE( SUM1, JSPZ, ISOUR, ISRFS, IDUMM, I )
#endif
      SAVE
C
C
C  PREPARE DATA FOR SAMPLING SUBSTRATA FOR STRATUM ISTRA: 1--10
C
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP MASTER
#endif
      IF (.NOT.ALLOCATED(WMM)) THEN
        ALLOCATE (WMM(NSRFS))
        ALLOCATE (WEISPZ(NSPZ))
        ALLOCATE (IICSOR(NSRFS))
        ALLOCATE (ITISOR(NSRFS))
        ALLOCATE (IUPSOR(NSRFS))
        ALLOCATE (IFPSOR(NSRFS))
      END IF
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP END MASTER
#endif

cym - do this on all threads, this is a private variable
      IF (.NOT.ALLOCATED(WEISPZ)) THEN
        ALLOCATE (WEISPZ(NSPZ))
      END IF
      DO 1 JSPZ=1,NSPZ
        WEISPZ(JSPZ)=-1.
    1 CONTINUE

#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP MASTER
#endif
C
      SUMM = SUM(SORWGT(1:NSRFSI(ISTRA),ISTRA))
c  at this point: SUMM .gt.0 already verified in calling routine (NLSRON)
      SUM1=0.
      NLIMSQ=NSRFSI(ISTRA)
      DO 4 ISOUR=1,NSRFSI(ISTRA)
        SUM1=SUM1+SORWGT(ISOUR,ISTRA)
        WMM(ISOUR)=SUM1/SUMM
    4 CONTINUE
C
C  PREPARE SOME DATA FOR ENERGY SAMPLING AND HISTORY INITIALIZATION
C
      NEMOD1=EIRENE_IDEZ(NEMODS(ISTRA),1,4)
      NEMOD2=EIRENE_IDEZ(NEMODS(ISTRA),2,4)
      NEMOD3=EIRENE_IDEZ(NEMODS(ISTRA),3,4)
      NEMDSP=EIRENE_IDEZ(NEMODS(ISTRA),4,4)
C
      DO 5 ISRFS=1,NSRFSI(ISTRA)
        IF (SORIFL(ISRFS,ISTRA).NE.0) THEN
          IDUMM=NINT(SORIFL(ISRFS,ISTRA))
          ITISOR(ISRFS)=EIRENE_IDEZ(IDUMM,1,4)
          IF (ITISOR(ISRFS).EQ.2) ITISOR(ISRFS)=-1
          IFPSOR(ISRFS)=EIRENE_IDEZ(IDUMM,2,4)
          IF (IFPSOR(ISRFS).EQ.2) IFPSOR(ISRFS)=-1
          IUPSOR(ISRFS)=EIRENE_IDEZ(IDUMM,3,4)
          IF (IUPSOR(ISRFS).EQ.2) IUPSOR(ISRFS)=-1
          IICSOR(ISRFS)=EIRENE_IDEZ(IDUMM,4,4)
          IF (IICSOR(ISRFS).EQ.2) IICSOR(ISRFS)=-1
        ELSE
          ITISOR(ISRFS)=0
          IFPSOR(ISRFS)=0
          IUPSOR(ISRFS)=0
          IICSOR(ISRFS)=0
        ENDIF
    5 CONTINUE
C
      SNORM=SQRT(SORCTX(ISTRA)**2+SORCTY(ISTRA)**2+SORCTZ(ISTRA)**2)
      IF (SNORM.GT.EPS10) THEN
        SORCTX(ISTRA)=SORCTX(ISTRA)/SNORM
        SORCTY(ISTRA)=SORCTY(ISTRA)/SNORM
        SORCTZ(ISTRA)=SORCTZ(ISTRA)/SNORM
      ENDIF
C
      IF (NLVOL(ISTRA).AND.NLPLS(ISTRA).AND.NEMOD1.EQ.1) THEN
        WRITE (iunout,*) 'WARNING: NEMOD1=1: NEW MEANING:'
        WRITE (iunout,*) '                   MONOENERGETIC SOURCE'
      ENDIF
      IF (TRCSOU) THEN
        WRITE (iunout,*) 'NEMOD1,NEMOD2,NEMOD3 ',NEMOD1,NEMOD2,NEMOD3
        WRITE (iunout,*) 'SNORM  ',SNORM
        WRITE (iunout,*) 'ISRFS,IICSOR(I),ITISOR(I),IFPSOR(I),IUPSOR(I)'
        DO 6 I=1,NSRFSI(ISTRA)
          WRITE (iunout,*) I,IICSOR(I),ITISOR(I),IFPSOR(I),IUPSOR(I)
    6   CONTINUE
      ENDIF
C
C  PREPARE SOME DATA FOR SPECIES SAMPLING
C

      IF (NLVOL(ISTRA) .AND. (NEMOD1 == 9) .AND.
     .    ANY(SORIND(1:NSRFSI(ISTRA),ISTRA) > 0)) THEN

        IF (ALLOCATED(X1LINE)) THEN
          IF (SIZE(X1LINE) /= NSRFSI(ISTRA)) THEN
            DEALLOCATE(X1LINE)
            DEALLOCATE(X2LINE)
            ALLOCATE(X1LINE(NSRFSI(ISTRA),NRAD))
            ALLOCATE(X2LINE(NSRFSI(ISTRA),NRAD))
          END IF
        ELSE
          ALLOCATE(X1LINE(NSRFSI(ISTRA),NRAD))
          ALLOCATE(X2LINE(NSRFSI(ISTRA),NRAD))
        END IF

        X1LINE = -1._DP
        X2LINE = 0._DP
      END IF

#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP END MASTER
#endif

      RETURN
      END SUBROUTINE EIRENE_LOCAT0
C
      SUBROUTINE EIRENE_LOCAT1(IPANU)
      IMPLICIT NONE

      INTEGER, INTENT(IN) :: IPANU
cym      INTEGER :: NPANUO, NCELLT, IPOINT,
cym     .           ityp_b1,ityp_b2,ipls_b1,ipls_b2,ISECT, I1, I2, IM, IMP,
cym     .           ILINE, ISURF, ITRSF, ICOS, IVOLM, ISOR, INDTEC,
cym     .           JATM, JMOL, JION, JPLS, JPHOT
      INTEGER :: I, IPOINT, ISURF, IVOLM, IP, IPP, IIRC, IRC,
     .           JATM, JMOL, JION, JPLS, JPHOT
      EXTERNAL :: EIRENE_CLLTST, EIRENE_CNSUSR, EIRENE_FISOTR,
     .            EIRENE_NCELLN, EIRENE_REFANG, EIRENE_SAMPNT,
     .            EIRENE_UPDATE_SPECTRUM, EIRENE_UPDATE_SPTFLX,
     .            EIRENE_UPDATE_SURFACE, EIRENE_UPSUSR, EIRENE_VELOCS,
     .            EIRENE_MASJ6, EIRENE_MASR1, EIRENE_MASR6,
     .            EIRENE_EXIT_OWN

#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP THREADPRIVATE( I, IPOINT, ISURF, IVOLM, IP, IPP, IIRC, IRC,
!$OMP& JATM, JMOL, JION, JPLS, JPHOT )
#endif
      save

cym allocate newly allocatable arrays
      if (.not.allocated(VXWL)) then
        allocate(VXWL(NPLS))
        allocate(VYWL(NPLS))
        allocate(VZWL(NPLS))
        allocate(VPWL(NPLS))
        allocate(TIWL(NPLS))
        allocate(DIWL(NPLS))
        allocate(EFWL(NPLS))
        allocate(ZIWL(NPLS))
        allocate(CUMDIS(0:NREC))
        allocate(cflag(7,MSTOR0))
      endif
cym see where this should be deallocated
cym end

C
C  TENTATIVELY ASSUME: A TEST PARTICLE WILL BE BORN
      LGPART=.TRUE.
      LCART =.TRUE.
C
C   SET SOME DEFAULT DATA TO INITIALIZE THIS HISTORY
C
      SCOS_SAVE=0._DP
      WEIGHT=1.0
      IATM=0
      IMOL=0
      IION=0
      IPLS=0
      IPHOT=0
      ITYP_B1=0
      ITYP_B2=0
C
      ITIME=1
      IFPATH=1
      IUPDTE=1
      IC_ION=0
      IC_NEUT=0
C
      NCELL=0
      NBLOCK=1
      NACELL=0
      NBLCKA=0
      NRCELL=0
      NPCELL=1
      NTCELL=1
      IPOLG=1
      IPOLGN=1
      IPERID=1
      ICOL=0
!pb   01.11.2022
      mrsurf=0
      mpsurf=0
      mtsurf=0
      masurf=0
      msurf=0
      msurfg=0
cnh   28.10.2019
      ZIWL=0._DP
C
C  DETAILED PRINTOUT OF TRAJECTORY FOR THIS PARTICLE?
C
      NLTRC=NPANU.GE.I1TRC.AND.NPANU.LE.I2TRC
C
C  =====================================================
C  =SAMPLE STARTING POINT FOR  ATOMS, MOLECULES OR IONS=
C  =====================================================
C
      LGTIME=NPRNLI.GT.0
C  DISTANCE TO "TIME SURFACE"
      IF (.NOT.LGTIME) THEN
        DTIMVI=1.D30
      ELSEIF (LGTIME) THEN
        DTIMVI=TIME0+DTIMV
      ENDIF
C
C   READ PARTICLES FROM CENSUS: RPARTC,IPARTC
      IF (NLCNS(ISTRA)) THEN
C   LABELS  11---20
C   AT PRESENT: ONLY ONE SUBSTRATUM
        ISECT=1
C
        IF (NTIME.GT.0.AND.NPTST.GE.0) THEN
C   RANDOM SEARCH IN RPARTW ARRAY: "bootstrapping"
          A=RANF_EIRENE()*RPARTW(IPRNL)
C   BINARY SEARCH
          I1=0
          I2=IPRNL
    9     IM=(I1+I2)/2
          IF(A.LT.RPARTW(IM)) THEN
            I2=IM
            GOTO 9
          ELSEIF(A.GT.RPARTW(IM+1)) THEN
            I1=IM
            GOTO 9
          ENDIF
          IMP=IM+1
        ELSE
          IMP=IPANU
C  PARTICLE NO. IMP FROM CENSUS ARRAY IDENTIFIED
        ENDIF
C
C  LAUNCH PARTICLE NO. "IMP" FROM CENSUS ARRAY
C
        RPSTT(1:NPARTT)=RPARTC(1:NPARTT,IMP)
        NPANUO=NPANU
        IPSTT(1:MPARTT)=IPARTC(1:MPARTT,IMP)
C
C  DETERMINE THE REMAINING PARTICLE PARAMETERS
        XGENER=0.D0
        ITYP=ISPEZI(ISPZ,-1)
        IPHOT=ISPEZI(ISPZ,0)
        IATM=ISPEZI(ISPZ,1)
        IMOL=ISPEZI(ISPZ,2)
        IION=ISPEZI(ISPZ,3)
        IPLS=ISPEZI(ISPZ,4)
        CALL EIRENE_NCELLN(NCELL,NRCELL,NPCELL,NTCELL,NACELL,NBLOCK,
     .              NR1ST,NP2ND,NT3RD,NBMLT,NLRAD,NLPOL,NLTOR)
        NBLCKA=NSTRD*(NBLOCK-1)+NACELL
        NCELLT=NCLTAL(NCELL)
        NPANU=NPANUO
        NLSRFX=.FALSE.
        NLSRFY=.FALSE.
        NLSRFZ=.FALSE.
        MSURF=NLIM+NSTS
        IF ( MRSURF.NE.0 ) THEN
C Surface source
          IF (.NOT.NLSRF(ISTRA)) NLSRF(ISTRA)=.TRUE.
        ENDIF
C
C  UNLESS ONE-BY-ONE RE-LAUNCH, WE MUST
C  IGNORE THE STORED WEIGHT = RPARTC(9,IMP) OF THE SAMPLED PARTICLE,
C  BECAUSE THIS WEIGHT HAS ALREADY BEEN TAKEN INTO ACCOUNT
C  IN THE SAMPLING (BOOTSTRAPPING) DISTRIBUTION
C
        IF (NTIME.GT.0.AND.NPTST.GE.0) THEN
          WEIGHT=1.D0
        ENDIF

!pb  set number of time steps for time-dependent mode
        ITMSTP=1
C
        SELECT CASE( ITYP )
          CASE( 1 )
C Volume source
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP ATOMIC
#endif
            WTOTA(IATM,ISTRA)=WTOTA(IATM,ISTRA)+WEIGHT
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP ATOMIC
#endif
            ETOTA(ISTRA)=ETOTA(ISTRA)+E0*WEIGHT
            IF (.NOT.LOGATM(IATM,ISTRA)) LOGATM(IATM,ISTRA)=.TRUE.
          CASE( 2 )
C Volume source
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP ATOMIC
#endif
            WTOTM(IMOL,ISTRA)=WTOTM(IMOL,ISTRA)+WEIGHT
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP ATOMIC
#endif
            ETOTM(ISTRA)=ETOTM(ISTRA)+E0*WEIGHT
            IF (.NOT.LOGMOL(IMOL,ISTRA)) LOGMOL(IMOL,ISTRA)=.TRUE.
          CASE( 3 )
C Volume source
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP ATOMIC
#endif
            WTOTI(IION,ISTRA)=WTOTI(IION,ISTRA)+WEIGHT
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP ATOMIC
#endif
            ETOTI(ISTRA)=ETOTI(ISTRA)+E0*WEIGHT
            IF (.NOT.LOGION(IION,ISTRA)) LOGION(IION,ISTRA)=.TRUE.
          CASE( 4 )
C Surface source parameter set below
C add part for volume source (see above), i.e. check whether needed or
C elseif below can be used.
          CASE( 0 )
C Volume source
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP ATOMIC
#endif
            WTOTPH(IPHOT,ISTRA)=WTOTPH(IPHOT,ISTRA)+WEIGHT
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP ATOMIC
#endif
            ETOTPH(ISTRA)=ETOTPH(ISTRA)+E0*WEIGHT
            IF (.NOT.LOGPHOT(IPHOT,ISTRA)) LOGPHOT(IPHOT,ISTRA)=.TRUE.
          CASE DEFAULT
            WRITE (iunout,*) 'ERROR IN LOCATE, CALL EIRENE_EXIT'
            WRITE (iunout,*) 'INVALID ITYP ON CENSUS'
            CALL EIRENE_EXIT_OWN(1)
        END SELECT

        IF (ITYP.GE.0 .AND. ITYP.LE.3) THEN
          IF (NLTRC) THEN
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP CRITICAL
#endif
            CALL EIRENE_CHCTRC(X0,Y0,Z0,0,1)
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP END CRITICAL
#endif
          ENDIF
C
          GOTO 5000
        ENDIF

        CALL EIRENE_CNSUSR( NPANU )
      ELSE
C Set ITYP for non-census strata
        IF (NLATM(ISTRA)) THEN
          ITYP=1
        ELSEIF (NLMOL(ISTRA)) THEN
          ITYP=2
        ELSEIF (NLION(ISTRA)) THEN
          ITYP=3
        ELSEIF (NLPLS(ISTRA)) THEN
          ITYP=4
        ELSEIF(NLPHOT(ISTRA)) THEN
          ITYP=0
        END IF
      END IF
C
C  POINT SOURCE MODEL  21---30
C
      IF (NLPNT(ISTRA)) THEN
C
C   FIRSTLY FIND POINT NUMBER IPOINT
        IPOINT=1
        IF (NLIMSQ.GT.1) THEN
          ZV=RANF_EIRENE( )
          DO 21 IPOINT=1,NLIMSQ
            IF (ZV.LT.WMM(IPOINT)) GOTO 22
   21     CONTINUE
   22     CONTINUE
        ENDIF
        ISECT=IPOINT
C
C   NEXT FIND COORDINATES AND CELL INDICES,
C   LOCAL BACKGROUND TEMPERATURES TIWL AND TEWL, AND
C   LOCAL PLASMA DRIFT VELOCITIES VXWL,VYWL,VZWL FOR EACH BULK
C   ION SPECIES IPLS=1,NPLSI
C
C   NLPT=POINT INDEX IN (NSRFS) SOURCE ARRAYS
        CALL EIRENE_SAMPNT (IPOINT,
     .               TIWL,TEWL,DIWL,VXWL,VYWL,VZWL,EFWL,SHWL,ZIWL,
     .               WEISPZ)
        IF (.NOT.LGPART) RETURN
C
        IF (ITISOR(IPOINT).NE.0) THEN
          ITIME=ITISOR(IPOINT)
        ENDIF
        IF (IFPSOR(IPOINT).NE.0) THEN
          IFPATH=IFPSOR(IPOINT)
        ENDIF
        IF (IUPSOR(IPOINT).NE.0) THEN
          IUPDTE=IUPSOR(IPOINT)
        ENDIF
        MSURF=0
C
C   LINE SOURCE  31---50
C
      ELSEIF (NLLNE(ISTRA)) THEN
        ILINE=1
        ISECT=ILINE
        MSURF=0
        WRITE (iunout,*) 'LINE SOURCE OPTION STILL TO BE WRITTEN. EXIT'
        CALL EIRENE_EXIT_OWN(1)
C
C   SURFACE SOURCE MODEL  51---70
C
      ELSEIF (NLSRF(ISTRA)) THEN
C
C   FIRST FIND SOURCE SURFACE NUMBER ISURF
        ISURF=1
        IF (NLIMSQ.GT.1) THEN
          ZV=RANF_EIRENE( )
          DO 51 ISURF=1,NLIMSQ
            IF (ZV.LT.WMM(ISURF)) GOTO 52
   51     CONTINUE
          ISURF=NLIMSQ
   52     CONTINUE
        ENDIF
        ISECT=ISURF
C
C   NEXT FIND POSITION ON THIS SOURCE SURFACE, AS WELL AS
C   CELL INDICES, LOCAL TEMPERATURES TIWL AND TEWL, AND
C   LOCAL PLASMA DRIFT VELOCITIES VXWL,VYWL,VZWL FOR EACH BULK
C   ION SPECIES IPLS=1,NPLSI
C   Also return INDIM(isurf,istra) with values: 1,2,3 or 4.
C
        IF (.NOT.NLCNS(ISTRA)) THEN
          CALL EIRENE_SAMSF1 (ISURF,
     .                 TIWL,TEWL,DIWL,VXWL,VYWL,VZWL,EFWL,SHWL,ZIWL,
     .                 WEISPZ)
          IF (.NOT.LGPART) RETURN
        ELSE
cdr  NLSRF AND NLCNS:  probably unfinished option? (by Oct. 21)
          SELECT CASE( INDIM(ISURF,ISTRA) )
            CASE( 1 )
              NLSRFX=.TRUE.
            CASE( 2 )
              NLSRFY=.TRUE.
            CASE( 3 )
              NLSRFZ=.TRUE.
          END SELECT
          TIWL(:)=TIIN(:,NCELL)
          TEWL=TEIN(NCELL)
          DIWL(:)=DIIN(:,NCELL)
          VXWL(:)=VXIN(:,NCELL)
          VYWL(:)=VYIN(:,NCELL)
          VZWL(:)=VZIN(:,NCELL)
          IF(maxval(ZIIN(:,NCELL)).GT.ZVAC) THEN
            ZIWL(:)=ZIIN(:,NCELL)
          ELSE
            ZIWL(:)=DBLE(NCHRGP(:))
          END IF
C Does an input array exist for the following?
          EFWL=0
          SHWL=0
          WEISPZ=0
        ENDIF
C
C   NEXT:  IDENTIFY MSURF
C   MSURF: NUMBER OF NON-DEFAULT (OR ADDITIONAL) SURFACE
C   MSURF=0 MEANS: SOURCE NOT ON ANY KNOWN SURFACE.
C                  DEFAULT SURFACE INTERACTION MODEL

C  TENTATIVELY ASSUME:
        MSURF=0
        ITRSF=0
        select case (LEVGEO)
        case (1:3)
          IF (MASURF.GT.0) THEN
            MSURF=MASURF
            ITRSF=0
          ELSEIF (MRSURF.GT.0) THEN
            ITRSF=INMP1I(MRSURF,NPCELL,NTCELL)
          ELSEIF (MPSURF.GT.0) THEN
            ITRSF=INMP2I(NRCELL,MPSURF,NTCELL)
          ELSEIF (MTSURF.GT.0) THEN
            ITRSF=INMP3I(NRCELL,NPCELL,MTSURF)
          ENDIF
          IF (ITRSF.GT.0) MSURF=NLIM+ITRSF
        case (4)
cdr  same code as for levgeo<4. But explicitly only for first grid MRSURF, MASURF
          IF (MASURF == 0) THEN
c  increment NLIM is already added on inmti. msurf=nlim+ists.
            MSURF=ABS(INMTI(IPOLG,NRCELL))
          ELSE
            MSURF=MASURF
          END IF
        case (5)
cdr  same code as for levgeo<4. But explicitly only for first grid MRSURF, MASURF
      IF (MASURF == 0) THEN
c  is increment NLIM already added on inmtit? msurf=nlim+ists?
            MSURF=ABS(INMTIT(IPOLG,NRCELL))
          ELSE
            MSURF=MASURF
          END IF
        case (10)
c  3rd party supplied geometry package  (e.g.: EMC3-EIRENE):
c  deal with 1st grid surfaces only (with "radial surfaces", by abuse of language)
          IF (MASURF.GT.0) THEN
            MSURF=MASURF
            ITRSF=0
          ELSEIF (MRSURF.GT.0) THEN
            ITRSF=INMP1I(MRSURF,NPCELL,NTCELL)
          ENDIF
          IF (ITRSF.GT.0) MSURF=NLIM+ITRSF
        end select
C
C  SET ICOS AND SCOS SUCH AS IF THE SOURCE PARTICLE HAD ARRIVED
C  AT THE SURFACE FROM THE CORRECT SIDE AND WILL THEN BE REFLECTED
C  (NOTE: THE FLAG "IWEI" USED IN SUBR. STDCOL AND ADDCOL
C  WILL ALWAYS BE POSITIVE WITH THIS DEFINITION OF SCOS)
C  THIS DEFAULT SETTING MAY BE OVERRULED BY SORIFL FLAG
C
        IF (IICSOR(ISURF).NE.0) THEN
          ICOS=IICSOR(ISURF)
        ELSEIF (ILSIDE(MSURF).NE.0) THEN
          ICOS=ISIGN(1,ILSIDE(MSURF))
        ELSE
C  TRY TO FIND ICOS AUTOMATICALLY, IF POSSIBLE
          IF (LEVGEO.EQ.3.AND.MRSURF.GT.0) THEN
            IF (MRSURF.EQ.NRCELL) THEN
              ICOS=-1
            ELSE
              ICOS=1
            ENDIF
          ELSEIF (LEVGEO.EQ.3.AND.MPSURF.GT.0) THEN
            IF (MPSURF.EQ.NPCELL) THEN
              ICOS=-1
            ELSE
              ICOS=1
            ENDIF
          ELSEIF (LEVGEO.EQ.4.AND.MRSURF.GT.0) THEN
C  CURRENTLY: ONLY MATH. POSITIVELY ORIENTED TRIANGLES,
C             HENCE: NORMAL VECTOR POINTS OUTSIDE.
            ICOS=1
          ELSE
            GOTO 990
          ENDIF
        ENDIF
C
        SCOS=ICOS
C
        IF (ITISOR(ISURF).NE.0) THEN
          ITIME=ITISOR(ISURF)
        ELSEIF (ISWICH(1,MSURF).NE.0) THEN
          ITIME=ISWICH(1,MSURF)*ICOS
        ENDIF
        IF (IFPSOR(ISURF).NE.0) THEN
          IFPATH=IFPSOR(ISURF)
        ELSEIF (ISWICH(2,MSURF).NE.0) THEN
          IFPATH=ISWICH(2,MSURF)*ICOS
        ENDIF
        IF (IUPSOR(ISURF).NE.0) THEN
          IUPDTE=IUPSOR(ISURF)
        ELSEIF (ISWICH(3,MSURF).NE.0) THEN
          IUPDTE=ISWICH(3,MSURF)*ICOS
        ENDIF
C
C  FIND SURFACE NORMAL AT PLACE OF BIRTH
CDR It must be ruled out at this place that MSURF is a periodicity surface
C
        IDIMM=INDIM(ISURF,ISTRA)
        IF (IDIMM.EQ.0) THEN
          CALL EIRENE_ADDNOR(X0,Y0,Z0,SCOS,MSURF,IPERID)
        ELSEIF (IDIMM.GT.0) THEN
          CALL EIRENE_STDNOR(X0,Y0,Z0,IDIMM,SCOS,MSURF)
        ENDIF
C
C  VOLUME SOURCE MODEL  71---90
C
      ELSEIF (NLVOL(ISTRA)) THEN
C  SUBSTRATA OF VOLUME SOURCE: IVOLM
        IVOLM=1
        IF (NLIMSQ.GT.1) THEN
          ZV=RANF_EIRENE( )
          DO 71 IVOLM=1,NLIMSQ
            IF (ZV.LT.WMM(IVOLM)) GOTO 72
   71     CONTINUE
          IVOLM = NLIMSQ
   72     CONTINUE
        ENDIF
        ISECT=IVOLM
        CALL EIRENE_SAMVL1(ISTRA,IVOLM,
     .              TIWL,TEWL,DIWL,VXWL,VYWL,VZWL,EFWL,SHWL,ZIWL,
     .              WEISPZ)
        IF (.NOT.LGPART) RETURN
        MSURF=0

      ENDIF    ! nlpnt, nllne, nlsrf, nlvol
C
      IRCELL=NRCELL
      IPCELL=NPCELL
      ITCELL=NTCELL
      NCELL=NRCELL+((NPCELL-1)+(NTCELL-1)*NP2T3)*NR1P2+NBLCKA
      NSTCLL=NCELL
      NCELLT=NCLTAL(NCELL)
C
C  SAMPLE STARTING TIME
C
      ITMSTP=1
      IF (.NOT.LGTIME) THEN
        TIME=0.
      ELSEIF (LGTIME) THEN
        ISOR=NINT(ABS(SORLIM(ISECT,ISTRA)))
        INDTEC=EIRENE_IDEZ(ISOR,4,4)
        IF (INDTEC.EQ.0) INDTEC=2  !  default:
                                   !  sample uniformly in time interval
        IF (INDTEC.LE.1) TIME=TIME0
        IF (INDTEC.EQ.2) TIME=TIME0+RANF_EIRENE()*DTIMV
      ENDIF
C
C  INITIAL POSITION OF PARTICLE IS DEFINED NOW, FURTHERMORE:
C    NRCELL,NPCELL,NTCELL,IPOLG,IPERID,NBLOCK,NACELL,
C    AND THE LOCAL BACKGROUND PARAMETERS
C    TEWL,(TIWL(IPLS),DIWL(IPLS),VXWL(IPLS),VYWL(IPLS),VZWL(IPLS),ZIWL(IPLS),
C          IPLS=1,NPLSI)
C
C    PLUS: WEISPZ FOR SOURCE SPECIES SAMPLING
C          WEISPZ IS THE ANALOG SAMPLING DISTRIBUTION
C          DPLS,DATM,DMOL,DION ARE THE NON-ANALOG SAMPLING DISTRIBUTIONS
C
C    PLUS: DEFAULT CRTX,CRTY,CRTZ,SCOS (REFERENCE DIRECTION "C" FOR VELOCITY SPACE SAMPLING)
C          POINT SOURCE   : READ VIA SORAD4,5,6, VIA SAMPNT
C          LINE SOURCE    : TBD
C          SURFACE SOURCE : LOCAL OUTER SURFACE NORMAL AT X0,Y0,Z0
C          VOLUME SOURCE  : READ VIA SORAD4,5,6, VIA SAMVOL
C
C .........................................................................
C
C  FIND SPECIES INDEX AND RELATED CONSTANTS 100---199
cdr  ITYP is known here, find iatm, imol, iion, ipls, iphot,
cdr                      as well as: weight, rsqdv2
C
C  SAMPLING IS CONTROLLED BY INPUT FLAG NSPEZ:
C  A)  NSPEZ < 0:  NON-ANALOG SAMPLING FROM INPUT DISTRIBUTION DPLS, DATM, DMOL,....
C                  AND WEIGHTING WITH WEISPZ
C  B)  NSPEZ = 0:  SAMPLING FROM WEISPZ
C  C)  NSPEZ =ISP: INSIDE VALID RANGE FOR ITYP:  SET SPECIES INDEX TO THIS FIXED VALUE
C  D)  NSPEZ >NSP: ABOVE VALID RANGE FOR ITYP: SAMPLE FROM DPLS, DATM, DMOL, ETC... AS IS
C .........................................................................
C
      SELECT CASE (ITYP)
        CASE (1)
C Atoms:
          IF (NSPEZ(ISTRA).LT.0) THEN
C  CHECK RADON-NIKODYM CONDITION FOR NON-ANALOG SAMPLING
            DO JATM=1,NATMI
              IF (DATD(JATM).LE.0.D0.AND.WEISPZ(JATM).GT.0.D0) THEN
                GOTO 992
              ENDIF
            ENDDO
          ENDIF
C  FIXED SPECIES INDEX
          IATM=NSPEZ(ISTRA)
          IF (IATM.LT.0.OR.IATM.GT.NATMI) THEN
C  SPECIES SAMPLING FROM DATM
            FR=RANF_EIRENE( )
            DO 102 I=1,NATMIM
              IATM=I
              IF (FR.LE.DATM(IATM)) GOTO 101
  102       CONTINUE
            IATM=NATMI
  101       CONTINUE
            IF (NSPEZ(ISTRA).LT.0) THEN
C  WEIGHT CORRECTION
              DAT=DATD(IATM)
              IF (WEISPZ(IATM).LT.0.D0) GOTO 999
              WEIGHT=WEIGHT*WEISPZ(IATM)/DAT
            ENDIF
          ELSEIF (IATM.EQ.0) THEN
C  ANALOG SPECIES SAMPLING FROM WEISPZ
            FR=RANF_EIRENE( )
            SUMM=0.
            DO 112 I=1,NATMIM
              IATM=I
              IF (WEISPZ(IATM).LT.0.D0) GOTO 999
              SUMM=SUMM+WEISPZ(IATM)
              IF (FR.LE.SUMM) GOTO 111
  112       CONTINUE
            IATM=NATMI
  111       CONTINUE
          ENDIF
          RSQDV2=RSQDVA(IATM)*SQ2I

        CASE (2)
C Molecules:
          IF (NSPEZ(ISTRA).LT.0) THEN
C  CHECK RADON-NIKODYM CONDITION FOR NON-ANALOG SAMPLING
            DO JMOL=1,NMOLI
              IF (DMLD(JMOL).LE.0.D0.AND.WEISPZ(JMOL).GT.0.D0) THEN
                GOTO 992
              ENDIF
            ENDDO
          ENDIF
C  FIXED SPECIES INDEX
          IMOL=NSPEZ(ISTRA)
          IF (IMOL.LT.0.OR.IMOL.GT.NMOLI) THEN
C  NON-ANALOG SPECIES SAMPLING
            FR=RANF_EIRENE( )
            DO 104 I=1,NMOLIM
              IMOL=I
              IF (FR.LE.DMOL(IMOL)) GOTO 103
  104       CONTINUE
            IMOL=NMOLI
  103       CONTINUE
C  WEIGHT CORRECTION
            IF (NSPEZ(ISTRA).LT.0) THEN
              DML=DMLD(IMOL)
              IF (WEISPZ(IMOL).LT.0.D0) GOTO 999
              WEIGHT=WEIGHT*WEISPZ(IMOL)/DML
            ENDIF
          ELSEIF (IMOL.EQ.0) THEN
C  ANALOG SPECIES SAMPLING
            FR=RANF_EIRENE( )
            SUMM=0.
            DO 114 I=1,NMOLIM
              IMOL=I
              IF (WEISPZ(IMOL).LT.0.D0) GOTO 999
              SUMM=SUMM+WEISPZ(IMOL)
              IF (FR.LE.SUMM) GOTO 113
  114       CONTINUE
            IMOL=NMOLI
  113       CONTINUE
          ENDIF
          RSQDV2=RSQDVM(IMOL)*SQ2I

        CASE (3)
C Test ions:
          IF (NSPEZ(ISTRA).LT.0) THEN
C  CHECK RADON-NIKODYM CONDITION FOR NON-ANALOG SAMPLING
            DO JION=1,NIONI
              IF (DIOD(JION).LE.0.D0.AND.WEISPZ(JION).GT.0.D0) THEN
                GOTO 992
              ENDIF
            ENDDO
          ENDIF
C  FIXED SPECIES INDEX
          IION=NSPEZ(ISTRA)
          IF (IION.LT.0.OR.IION.GT.NIONI) THEN
C  NON-ANALOG SPECIES SAMPLING
            FR=RANF_EIRENE( )
            DO 106 I=1,NIONIM
              IION=I
              IF (FR.LE.DION(IION)) GOTO 105
  106       CONTINUE
            IION=NIONI
  105       CONTINUE
C  WEIGHT CORRECTION
            IF (NSPEZ(ISTRA).LT.0) THEN
              DIO=DIOD(IION)
              IF (WEISPZ(IION).LT.0.D0) GOTO 999
              WEIGHT=WEIGHT*WEISPZ(IION)/DIO
            ENDIF
          ELSEIF (IION.EQ.0) THEN
C  ANALOG SPECIES SAMPLING
            FR=RANF_EIRENE( )
            SUMM=0.
            DO 116 I=1,NIONIM
              IION=I
              IF (WEISPZ(IION).LT.0.D0) GOTO 999
              SUMM=SUMM+WEISPZ(IION)
              IF (FR.LE.SUMM) GOTO 115
  116       CONTINUE
            IION=NIONI
  115       CONTINUE
          ENDIF
          RSQDV2=RSQDVI(IION)*SQ2I

        CASE (4)
C Bulk ions:
          IF (NSPEZ(ISTRA).LT.0) THEN
C  CHECK RADON-NIKODYM CONDITION FOR NON-ANALOG SAMPLING
            DO JPLS=1,NPLSI
              IF (DPLD(JPLS).LE.0.D0.AND.WEISPZ(JPLS).GT.0.D0) THEN
                GOTO 992
              ENDIF
            ENDDO
          ENDIF
C
C  FIXED SPECIES INDEX
          IPLS=NSPEZ(ISTRA)
          IF (IPLS.LT.0.OR.IPLS.GT.NPLSI) THEN
C  NON-ANALOG SPECIES SAMPLING, SKIP SAMPLING IN CASE NPLSI=1
            FR=RANF_EIRENE( )
            DO 108 I=1,NPLSIM
              IPLS=I
              IF (FR.LE.DPLS(IPLS)) GOTO 107
  108       CONTINUE
            IPLS=NPLSI
  107       CONTINUE
C  WEIGHT CORRECTION
            IF (NSPEZ(ISTRA).LT.0) THEN
              DPL=DPLD(IPLS)
              IF (WEISPZ(IPLS).LT.0.D0) GOTO 999
              WEIGHT=WEIGHT*WEISPZ(IPLS)/DPL
            ENDIF
          ELSEIF (IPLS.EQ.0) THEN
C  ANALOG SPECIES SAMPLING, SKIP SAMPLING IN CASE NPLSI=1
            FR=RANF_EIRENE( )
            SUMM=0.
            DO 118 I=1,NPLSIM
              IPLS=I
              IF (WEISPZ(IPLS).LT.0.D0) GOTO 999
              SUMM=SUMM+WEISPZ(IPLS)
              IF (FR.LE.SUMM) GOTO 117
  118       CONTINUE
            IPLS=NPLSI
  117       CONTINUE
          ENDIF
          RSQDV2=RSQDVP(IPLS)*SQ2I

        CASE (0)
C Photons:
          IF (NSPEZ(ISTRA).LT.0) THEN
C  CHECK RADON-NIKODYM CONDITION FOR NON-ANALOG SAMPLING
            DO JPHOT=1,NPHOTI
              IF (DPHD(JPHOT).LE.0.D0.AND.WEISPZ(JPHOT).GT.0.D0) THEN
                GOTO 992
              ENDIF
            ENDDO
          ENDIF
C  FIXED SPECIES INDEX
          IPHOT=NSPEZ(ISTRA)
          IF (IPHOT.LT.0.OR.IPHOT.GT.NPHOTI) THEN
C  SPECIES SAMPLING FROM DPHOT, SKIP SAMPLING IN CASE NPHOTI=1
            FR=RANF_EIRENE( )
            DO 1021 I=1,NPHOTIM
              IPHOT=I
              IF (FR.LE.DPHOT(IPHOT)) GOTO 1011
 1021       CONTINUE
            IPHOT=NPHOTI
 1011       CONTINUE
            IF (NSPEZ(ISTRA).LT.0) THEN
C  WEIGHT CORRECTION
              DPH=DPHD(IPHOT)
              IF (WEISPZ(IPHOT).LT.0.D0) GOTO 999
              WEIGHT=WEIGHT*WEISPZ(IPHOT)/DPH
            ENDIF
          ELSEIF (IPHOT.EQ.0) THEN
C  ANALOG SPECIES SAMPLING FROM WEISPZ, SKIP SAMPLING IN CASE NPHOTI=1
            FR=RANF_EIRENE( )
            SUMM=0.
            DO 1121 I=1,NPHOTIM
              IPHOT=I
              IF (WEISPZ(IPHOT).LT.0.D0) GOTO 999
              SUMM=SUMM+WEISPZ(IPHOT)
              IF (FR.LE.SUMM) GOTO 1111
 1121       CONTINUE
            IPHOT=NPHOTI
 1111       CONTINUE
          ENDIF
          RSQDV2=0.
      END SELECT
C
      ISPZ=ISPEZ(ITYP,IPHOT,IATM,IMOL,IION,IPLS)
C  .............................................................
C
C  SPECIES SAMPLING DONE
C  .............................................................
C
C  MAKE SURE NOT TO WASTE TIME IN PARTICLES WITH ZERO WEIGHT
C
      LGPART=WEIGHT.GT.0.D0
      IF (.NOT.LGPART) RETURN
!
!  PARTICLE TYPE AND SPECIES HAVE CHANGED
!  PREPARE POINTER FOR UNIFIED SUBROUTINES
      CALL EIRENE_SWITCH_PARTINFO
C
C.........................................................
C
C  FIND PARAMETERS TIWD, ETC., FOR VELOCITY SPACE COORDINATES, GIVEN: POSITION, SPECIES
C
C  PARAMETERS FOR VELOCITY SAMPLING DISTRIBUTION:
C  TEWD,TIWD,VXWD,VYWD,VZDW
C
      IF (NEMOD2.EQ.1) THEN
C  SET SAMPLING TEMPERATURES FROM FIXED INPUT DATA
        TIWD=ABS(SORENI(ISTRA))
        TEWD=ABS(SORENE(ISTRA))
      ELSEIF (NEMOD2.EQ.2) THEN
C  NOT IN USE
      ELSEIF (NEMOD2.EQ.3) THEN
C  SET SAMPLING TEMPERATURES FROM LOCAL PLASMA DATA FOR SPECIES IPLTI
        IPLTI=NEMDSP
        IF (IPLTI.LT.1.OR.IPLTI.GT.NPLSI) GOTO 999
        TIWD=TIWL(IPLTI)
        TEWD=TEWL
      ELSE
C  DEFAULT: ONLY FOR ITYP==4, OR ITYP==3
C  SET SAMPLING TEMPERATURES FROM LOCAL FIELD PARTICLE DATA FOR SPECIES IPLS
        TEWD=TEWL
        SELECT CASE (ITYP)
          CASE (4)
            IPL=IPLS
            TIWD=TIWL(IPL)
          CASE (3)
            TIWD=0.
            DO IPP=1,NPLSI
              IF (NMASSI(IION).EQ.NMASSP(IPP).AND.
     .            NCHARI(IION).EQ.NCHARP(IPP).AND.
     .            NCHRGI(IION).EQ.NCHRGP(IPP)) THEN
                IPL=IPP
                TIWD=TIWL(IPL)
              ENDIF
            ENDDO
          CASE DEFAULT
C  SET SAMPLING TEMPERATURE TO ZERO
            TIWD=0.
        END SELECT
      ENDIF
C
      IF (NEMOD3.EQ.1) THEN
C  SET SAMPLING DRIFT VELOCITIES (CM/S) FROM INPUT DATA FOR DRIFT VELOCITY (CM/S)
        VXWD=SORVDX(ISTRA)
        VYWD=SORVDY(ISTRA)
        VZWD=SORVDZ(ISTRA)
      ELSEIF (NEMOD3.EQ.2) THEN
C  SET SAMPLING DRIFT VELOCITIES (CM/S) FROM INPUT DATA FOR DRIFT VELOCITY (MACH NUMBER UNITS)
        CS=SQRT(1.*TIWD+TEWD)*RSQDV2
        VXWD=SORVDX(ISTRA)*CS
        VYWD=SORVDY(ISTRA)*CS
        VZWD=SORVDZ(ISTRA)*CS
      ELSEIF (NEMOD3.EQ.3) THEN
C  SET SAMPLING DRIFT VELOCITIES (CM/S) FROM A CORRESPONDING (IPLV) BULK ION VELOCITY (CM/S)
        IPLV=NEMDSP
        IF (IPLV.LT.1.OR.IPLV.GT.NPLSI) GOTO 999
        VXWD=VXWL(IPLV)
        VYWD=VYWL(IPLV)
        VZWD=VZWL(IPLV)
      ELSE
C  DEFAULT: ONLY FOR ITYP==4, OR ITYP==3
C  SET SAMPLING DRIFT VELOCITIES FROM BACKGROUND DATA FOR SPECIES IPL
        SELECT CASE (ITYP)
          CASE (4)
            IPL=IPLS
            VXWD=VXWL(IPL)
            VYWD=VYWL(IPL)
            VZWD=VZWL(IPL)
          CASE (3)
            VXWD=0.
            VYWD=0.
            VZWD=0.
            DO IPP=1,NPLSI
              IF (NMASSI(IION).EQ.NMASSP(IPP).AND.
     .            NCHARI(IION).EQ.NCHARP(IPP).AND.
     .            NCHRGI(IION).EQ.NCHRGP(IPP)) THEN
                IPL=IPP
                VXWD=VXWL(IPL)
                VYWD=VYWL(IPL)
                VZWD=VZWL(IPL)
              ENDIF
            ENDDO
C  DEFAULT FOR ATOMS, MOLECULES, PHOTONS: ZERO DRIFT VELOCITY
          CASE DEFAULT
            VXWD=0.
            VYWD=0.
            VZWD=0.
        END SELECT
      ENDIF
C
C  .....................................
C
C  FIND VELOCITY VECTOR NEXT
C  .....................................
!  set tentative "old" particle velocity for VELOCX (unused)
      VXO = 0._DP
      VYO = 0._DP
      VZO = 0._DP
      VO = 0._DP

      SELECT CASE (ITYP)
        CASE (1)
C
C  PRIMARY ATOM?  200 --- 299
C
          IF (NEMOD1.EQ.1) THEN
            EMAX=SORENI(ISTRA)
          ELSEIF (NEMOD1.EQ.6) THEN
            EMAX=0.
          ELSE
            GOTO 998
          ENDIF

          IF (.NOT.LOGATM(IATM,ISTRA)) LOGATM(IATM,ISTRA)=.TRUE.
          IF (EMAX.GT.0) THEN
            E0=EMAX
            VEL=SQRT(E0)*RSQDVA(IATM)
C
C  COSINE LIKE OR GAUSSIAN ANGLE DISTRIBUTION
C
C  IN CASE (CRTX,CRTY,CRTZ) NE (0.,0.,0.)
C  USE REFLECTION MODEL ANGULAR DISTRIBUTION:
c  SEND A VIRTUAL PARTICLE ONTO VIRTUAL SURFACE, AND REFLECT THEN
            VELX=CRTX
            VELY=CRTY
            VELZ=CRTZ
            CALL EIRENE_REFANG(SORCOS(ISTRA),SORMAX(ISTRA),
     .                         SORCTX(ISTRA),SORCTY(ISTRA),
     .                         SORCTZ(ISTRA),NAMODS(ISTRA),SNORM)
C           VEL_MEAN=VEL
C           E0_MEAN=E0
          ELSEIF (EMAX.LE.0.D0.AND..NOT.NLVOL(ISTRA)) THEN
C
C  SAMPLE FROM SHIFTED TRUNCATED MAXWELLIAN FLUX
C              AROUND INNER (!) NORMAL AT TEMP. TW (EV) = TIWD
            IF (TIWD.LE.0.) TIWD=ABS(EMAX)
            VWD=SQRT(VXWD**2+VYWD**2+VZWD**2)
            CALL EIRENE_VELOCS (WEIGHT,
     .                   TIWD,0._DP,VWD,VXWD,VYWD,VZWD,RSQDVA(IATM),
     .                   CVRSSA(IATM),
     .                  -CRTX,-CRTY,-CRTZ,E0,VELX,VELY,VELZ,VEL)
C  MODIFY ANGULAR DISTRIBUTION IN CASE SORCOS .NE. 0.5 (I.E., IN CASE
C  A NON-COSINE DISTRIBUTION IS REQUESTED
            IF (ABS(SORCOS(ISTRA)-0.5).GT.1.D-5) THEN
              VELX=CRTX
              VELY=CRTY
              VELZ=CRTZ
              CALL EIRENE_REFANG(SORCOS(ISTRA),SORMAX(ISTRA),
     .                           SORCTX(ISTRA),SORCTY(ISTRA),
     .                           SORCTZ(ISTRA),NAMODS(ISTRA),SNORM)
C             VEL_MEAN=VEL
C             E0_MEAN=E0
            ENDIF
          ELSEIF (EMAX.LE.0..AND.NLVOL(ISTRA)) THEN
C
C  SAMPLE FROM MAXWELLIAN AT TEMP. TW (EV) =TIWD
C
            IF (TIWD.LE.0.) TIWD=ABS(EMAX)
            NFLAG=2
            IDUM=1
            DUMT(1)=SQRT(TIWD/RMASSA(IATM))*CVEL2A
            DUMT(2)=DUMT(1)
            DUMT(3)=DUMT(1)
            DUMV(1)=0
            DUMV(2)=0
            DUMV(3)=0
            CALL EIRENE_VELOCX(0,VXO,VYO,VZO,VO,IO,NO,VELQ,NFLAG,
     .                  IDUM,DUMT,DUMV)
            E0=VELQ*CVRSSA(IATM)
C           E0_MEAN=1.5*TIWD+0.
          ELSE
            GOTO 998
          ENDIF
C
          ITYP_OLD=1
          IOLD = IATM
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP ATOMIC
#endif
          WTOTA(IATM,ISTRA)=WTOTA(IATM,ISTRA)+WEIGHT
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP ATOMIC
#endif
          ETOTA(ISTRA)=ETOTA(ISTRA)+E0*WEIGHT
          IF (NADSI.GE.1) CALL EIRENE_UPSUSR(WEIGHT,2)
          IF (NADSPC.GE.1) CALL EIRENE_UPDATE_SPECTRUM(WEIGHT,2,0)
          IF (NLTRC) THEN
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP CRITICAL
#endif
            CALL EIRENE_CHCTRC(X0,Y0,Z0,0,1)
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP END CRITICAL
#endif
          ENDIF

        CASE (2)
C
C  PRIMARY MOLECULES?  300 --- 399
C
C
          IF (NEMOD1.EQ.1) THEN
            EMAX=SORENI(ISTRA)
          ELSEIF (NEMOD1.EQ.6) THEN
            EMAX=0.
          ELSE
            GOTO 998
          ENDIF
C
          IF (.NOT.LOGMOL(IMOL,ISTRA)) LOGMOL(IMOL,ISTRA)=.TRUE.
          IF (EMAX.GT.0.D0) THEN
C  MONOENERGETIC DISTRIBUTION
            E0=EMAX
            VEL=RSQDVM(IMOL)*SQRT(E0)
C
C  COSINE LIKE OR GAUSSIAN ANGLE DISTRIBUTION
C
C  IN CASE (CRTX,CRTY,CRTZ) NE (0.,0.,0.)
C  USE REFLECTION MODEL ANGULAR DISTRIBUTION
            VELX=CRTX
            VELY=CRTY
            VELZ=CRTZ
            CALL EIRENE_REFANG(SORCOS(ISTRA),SORMAX(ISTRA),
     .                         SORCTX(ISTRA),SORCTY(ISTRA),
     .                         SORCTZ(ISTRA),NAMODS(ISTRA),SNORM)

          ELSEIF (EMAX.LE.0..AND..NOT.NLVOL(ISTRA)) THEN
C
C  SAMPLE FROM SHIFTED TRUNCATED MAXWELLIAN FLUX
C              AROUND INNER (!) NORMAL AT TEMP. TIWL
C
            IF (TIWD.LE.0.) TIWD=ABS(EMAX)
            VWD=SQRT(VXWD**2+VYWD**2+VZWD**2)
            CALL EIRENE_VELOCS (WEIGHT,
     .                   TIWD,0._DP,VWD,VXWD,VYWD,VZWD,RSQDVM(IMOL),
     .                   CVRSSM(IMOL),
     .                  -CRTX,-CRTY,-CRTZ,E0,VELX,VELY,VELZ,VEL)
C  MODIFY ANGULAR DISTRIBUTION IN CASE SORCOS .NE. 0.5 (I.E., IN CASE
C  A NON-COSINE DISTRIBUTION IS REQUESTED
            IF (ABS(SORCOS(ISTRA)-0.5).GT.1.D-5) THEN
              VELX=CRTX
              VELY=CRTY
              VELZ=CRTZ
              CALL EIRENE_REFANG(SORCOS(ISTRA),SORMAX(ISTRA),
     .                           SORCTX(ISTRA),SORCTY(ISTRA),
     .                           SORCTZ(ISTRA),NAMODS(ISTRA),SNORM)
            ENDIF
          ELSEIF (EMAX.LE.0..AND.NLVOL(ISTRA)) THEN
C
C  SAMPLE FROM MAXWELLIAN AT TEMP. TW (EV) =TIWD
C
            IF (TIWD.LE.0.) TIWD=ABS(EMAX)
            NFLAG=2
            IDUM=1
            DUMT(1)=SQRT(TIWD/RMASSM(IMOL))*CVEL2A
            DUMT(2)=DUMT(1)
            DUMT(3)=DUMT(1)
            DUMV(1)=0
            DUMV(2)=0
            DUMV(3)=0
            CALL EIRENE_VELOCX(0,VXO,VYO,VZO,VO,IO,NO,VELQ,NFLAG,
     .                         IDUM,DUMT,DUMV)
            E0=VELQ*CVRSSM(IMOL)
          ELSE
            GOTO 998
          ENDIF
C
          ITYP_OLD=2
          IOLD = IMOL
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP ATOMIC
#endif
          WTOTM(IMOL,ISTRA)=WTOTM(IMOL,ISTRA)+WEIGHT
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP ATOMIC
#endif
          ETOTM(ISTRA)=ETOTM(ISTRA)+WEIGHT*E0
          IF (NADSI.GE.1) CALL EIRENE_UPSUSR(WEIGHT,2)
          IF (NADSPC.GE.1) CALL EIRENE_UPDATE_SPECTRUM(WEIGHT,2,0)
          IF (NLTRC) THEN
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP CRITICAL
#endif
            CALL EIRENE_CHCTRC(X0,Y0,Z0,0,1)
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP END CRITICAL
#endif
          ENDIF

        CASE (3)
C
C  PRIMARY TEST IONS?  400 --- 499
C
          IF (NEMOD1.EQ.1) THEN
            EMAX=SORENI(ISTRA)
          ELSEIF (NEMOD1.EQ.2.OR.NEMOD1.EQ.3) THEN
            EMAX=SORENI(ISTRA)*TIWD+SORENE(ISTRA)*TEWD
          ELSEIF (NEMOD1.EQ.4.OR.NEMOD1.EQ.5) THEN
            VPERP=VXWD*CRTX+VYWD*CRTY+VZWD*CRTZ
            IF (VPERP.GT.0.D0) GOTO 996
            VPARX=VXWD-VPERP*CRTX
            VPARY=VYWD-VPERP*CRTY
            VPARZ=VZWD-VPERP*CRTZ
            VPAR=SQRT(VPARX**2+VPARY**2+VPARZ**2)
            VTERM=SQRT(TIWD/RMASSI(IION))*CVELAA
            VPERP=VPERP/VTERM
            VPAR=VPAR/VTERM
            EMAX=EIRENE_EMAXW(TIWD,VPERP,VPAR)
          ELSEIF (NEMOD1.EQ.6.OR.NEMOD1.EQ.7) THEN
            EMAX=0.
          ELSEIF (NEMOD1.EQ.8.OR.NEMOD1.EQ.9) THEN
            EMAX=0.
C           EMAX=EFWL   to be written: find proper species index for efwl
          ELSE
            GOTO 998
          ENDIF
C
          IF (NEMOD1.EQ.3.OR.NEMOD1.EQ.5.OR.
     .        NEMOD1.EQ.7.OR.NEMOD1.EQ.9) THEN
C  SET ELECTROSTATIC SHEATH ACCELERATION ENERGY "ESHET", eV
            IF (SHWL.GT.0.) THEN
              ESHET=NCHRGI(IION)*SHWL*TEWL
            ELSE
C  SHEATH POTENTIAL NOT YET SET IN SAMSRF. TRY TO FIND IT NOW
              IF (FSHEAT(MSURF).LE.0.D0) THEN
                GAMMA=0.
                CUR=0.
                DO IP=1,NPLSI
                  VPWL(IP)=SQRT(VXWL(IP)**2+VYWL(IP)**2+VZWL(IP)**2)
C                 DIWL(IP)=DIWL(IP)
                ENDDO
cnh 02.11.2019 NCHRGP->ZIWL
                ESHET=NCHRGI(IION)*EIRENE_SHEATH(TEWL,DIWL,VPWL,
     .                                    ZIWL,GAMMA,CUR,NPLSI,MSURF)
              ELSE
cdr sheath potential factor explicitly defined on surface via input blocks 3a,3b
                ESHET=NCHRGI(IION)*FSHEAT(MSURF)*TEWL
              ENDIF
C
            ENDIF
          ELSE
C   NO SHEATH POTENTIAL TO BE ADDED
            ESHET=0.
          ENDIF

          IF (.NOT.LOGION(IION,ISTRA)) LOGION(IION,ISTRA)=.TRUE.
          IF (EMAX.GT.0.D0) THEN
C  CONSTANT VELOCITY
            E0=EMAX
            VEL=SQRT(E0)*RSQDVI(IION)
C
C  COSINE LIKE OR GAUSSIAN ANGLE DISTRIBUTION
C
C  IN CASE (CRTX,CRTY,CRTZ) NE (0.,0.,0.D0)
C  USE "NORMAL INCIDENCE" REFLECTION MODEL ANGULAR DISTRIBUTION
            VELX=CRTX
            VELY=CRTY
            VELZ=CRTZ
            CALL EIRENE_REFANG(SORCOS(ISTRA),SORMAX(ISTRA),
     .                         SORCTX(ISTRA),SORCTY(ISTRA),
     .                         SORCTZ(ISTRA),NAMODS(ISTRA),SNORM)

          ELSEIF (EMAX.LE.0..AND.TIWD.GT.0..AND.NLSRF(ISTRA)) THEN
C
C  SAMPLE VELOCITY FROM SHIFTED TRUNCATED MAXWELLIAN FLUX, ZERO SHEATH ACCELERATION
C              AROUND INNER (!) NORMAL AT TEMP. TW (EV)
            VWD=SQRT(VXWD**2+VYWD**2+VZWD**2)
            CALL EIRENE_VELOCS (WEIGHT,
     .                   TIWD,0._DP,VWD,VXWD,VYWD,VZWD,RSQDVI(IION),
     .                   CVRSSI(IION),
     .                  -CRTX,-CRTY,-CRTZ,E0,VELX,VELY,VELZ,VEL)
C  MODIFY ANGULAR DISTRIBUTION IN CASE SORCOS .NE. 0.5 (I.E., IN CASE
C  A NON-COSINE DISTRIBUTION IS REQUESTED
            IF (ABS(SORCOS(ISTRA)-0.5).GT.EPS10) THEN
              VELX=CRTX
              VELY=CRTY
              VELZ=CRTZ
              CALL EIRENE_REFANG(SORCOS(ISTRA),SORMAX(ISTRA),
     .                           SORCTX(ISTRA),SORCTY(ISTRA),
     .                           SORCTZ(ISTRA),NAMODS(ISTRA),SNORM)
            ENDIF

          ELSEIF (EMAX.LE.0..AND.TIWD.GT.0..AND.
     .            (NLVOL(ISTRA).OR.NLPNT(ISTRA))) THEN
C
C  SAMPLE FROM MAXWELLIAN AT TEMP. TW (EV) =TIWD
C
            IF (TIWD.LE.0.) TIWD=ABS(EMAX)
            NFLAG=2   !  sample from (drifting) maxwellian,
                      !  no cross-section weighting
            IDUM=1
            DUMT(1)=SQRT(TIWD/RMASSI(IION))*CVEL2A
            DUMT(2)=DUMT(1)
            DUMT(3)=DUMT(1)
            DUMV(1)=0
            DUMV(2)=0
            DUMV(3)=0
            CALL EIRENE_VELOCX(0,VXO,VYO,VZO,VO,IO,NO,VELQ,NFLAG,
     .                         IDUM,DUMT,DUMV)
            E0=VELQ*CVRSSI(IION)
          ELSE
            GOTO 998
          ENDIF
C
          ITYP_OLD=3
          IOLD = IION
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP ATOMIC
#endif
          WTOTI(IION,ISTRA)=WTOTI(IION,ISTRA)+WEIGHT
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP ATOMIC
#endif
          ETOTI(ISTRA)=ETOTI(ISTRA)+E0*WEIGHT
          IF (NADSI.GE.1) CALL EIRENE_UPSUSR(WEIGHT,2)
          IF (NADSPC.GE.1) CALL EIRENE_UPDATE_SPECTRUM(WEIGHT,2,0)
          IF (NLTRC) THEN
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP CRITICAL
#endif
            CALL EIRENE_CHCTRC(X0,Y0,Z0,0,1)
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP END CRITICAL
#endif
          ENDIF

        CASE (4)
C
C  PRIMARY BULK IONS?   500  ---  599
C
C  SOURCE DEFINED BY PRE-COLLISION RATE OF BULK PARTICLES
C  THE RESULTING TEST PARTICLES MAY BE EITHER ATOMS, MOLECULES OR TEST
C  IONS. IN THIS CASE NOT THE TOTAL TEST PARTICLE FLUX BUT THE
C  THE TOTAL BULK ION FLUX IS SCALED TO A PRESCRIBED VALUE
C
C  SET ENERGY OF THE INCIDENT BULK ION : EMAX
C  IF EMAX=0, SAMPLE FROM SHIFTED TRUNCATED MAXWELLIAN
C  (ADD SHEATH CONTRIBUTION ESHET IF REQUESTED)
C
          IF (NLSRF(ISTRA)) THEN  ! and ityp=4
C
            IF (NEMOD1.EQ.1) THEN
              EMAX=SORENI(ISTRA)
            ELSEIF (NEMOD1.EQ.2.OR.NEMOD1.EQ.3) THEN
              EMAX=SORENI(ISTRA)*TIWD+SORENE(ISTRA)*TEWD
            ELSEIF (NEMOD1.EQ.4.OR.NEMOD1.EQ.5) THEN
              VPERP=VXWD*CRTX+VYWD*CRTY+VZWD*CRTZ
              IF (VPERP.LT.0.D0) GOTO 996
              VPARX=VXWD-VPERP*CRTX
              VPARY=VYWD-VPERP*CRTY
              VPARZ=VZWD-VPERP*CRTZ
              VPAR=SQRT(VPARX**2+VPARY**2+VPARZ**2)
              VTERM=SQRT(TIWD/RMASSP(IPLS))*CVELAA
              VPERP=VPERP/VTERM
              VPAR=VPAR/VTERM
              EMAX=EIRENE_EMAXW(TIWD,VPERP,VPAR)
            ELSEIF (NEMOD1.EQ.6.OR.NEMOD1.EQ.7) THEN
              EMAX=0.
            ELSEIF (NEMOD1.EQ.8.OR.NEMOD1.EQ.9) THEN
              EMAX=EFWL(IPLS)
            ELSE
              GOTO 998
            ENDIF
C
            IF (NEMOD1.EQ.3.OR.NEMOD1.EQ.5.OR.
     .          NEMOD1.EQ.7.OR.NEMOD1.EQ.9) THEN
C  SET ELECTROSTATIC SHEATH ACCELERATION ENERGY "ESHET", eV
              IF (SHWL.GT.0.) THEN
                ESHET=ZIWL(IPLS)*SHWL*TEWL
              ELSE
C  SHEATH POTENTIAL NOT YET SET IN SAMSRF. TRY TO FIND IT NOW
                IF (FSHEAT(MSURF).LE.0.D0) THEN
                  GAMMA=0.
                  CUR=0.
                  DO IP=1,NPLSI
                    VPWL(IP)=SQRT(VXWL(IP)**2+VYWL(IP)**2+VZWL(IP)**2)
C                   DIWL(IP)=DIWL(IP)
                  ENDDO
cnh 02.11.2019 NCHRGP -> ZIWL
                  ESHET=ZIWL(IPLS)*EIRENE_SHEATH(TEWL,DIWL,VPWL,
     .                                    ZIWL,GAMMA,CUR,NPLSI,MSURF)
                ELSE
cdr sheath potential factor is explicitly defined on surface via input blocks 3a,3b
                  ESHET=ZIWL(IPLS)*FSHEAT(MSURF)*TEWL
                ENDIF
C
              ENDIF
            ELSE
C   NO SHEATH POTENTIAL TO BE ADDED
              ESHET=0.
            ENDIF
C
            CRTX=-CRTX
            CRTY=-CRTY
            CRTZ=-CRTZ
C
            IF (.NOT.LOGPLS(IPLS,ISTRA)) LOGPLS(IPLS,ISTRA)=.TRUE.
            IF (EMAX.GT.0.D0) THEN
C  CONSTANT VELOCITY
              E0=EMAX+ESHET
              VEL=SQRT(E0)*RSQDVP(IPLS)
C
C  COSINE LIKE OR GAUSSIAN ANGLE DISTRIBUTION
C
C  IN CASE (CRTX,CRTY,CRTZ) NE (0.,0.,0.D0)
C  USE REFLECTION MODEL ANGULAR DISTRIBUTION
              VELX=CRTX
              VELY=CRTY
              VELZ=CRTZ
C  TRUNCATED COSINE DISTRIBUTION ONTO WALL
              CALL EIRENE_REFANG(SORCOS(ISTRA),SORMAX(ISTRA),
     .                           SORCTX(ISTRA),SORCTY(ISTRA),
     .                           SORCTZ(ISTRA),NAMODS(ISTRA),SNORM)
            ELSEIF (EMAX.LE.0.D0.AND.TIWD.GT.0.D0) THEN
C  SAMPLE FROM SHIFTED TRUNCATED MAXWELLIAN FLUX AND ACCELERATE IN SHEATH
              VWD=SQRT(VXWD**2+VYWD**2+VZWD**2)
              CALL EIRENE_VELOCS (WEIGHT,
     .                     TIWD,ESHET,VWD,VXWD,VYWD,VZWD,RSQDVP(IPLS),
     .                     CVRSSP(IPLS),
     .                    -CRTX,-CRTY,-CRTZ,E0,VELX,VELY,VELZ,VEL)
            ELSE
              GOTO 998
            ENDIF
C
            CRTX=-CRTX
            CRTY=-CRTY
            CRTZ=-CRTZ
C
C  A BULK PARTICLE, HITTING A SURFACE, HAS BEEN CREATED.
C
C  UPDATE PARTICLE EFFLUX  ONTO SURFACE MSURF
C  UPDATE ENERGY FLUX ONTO SURFACE MSURF
C
C  SPATIAL RESOLUTION ON NON-DEFAULT STANDARD SURFACE?
C  FIND MSURFG, THE POSITION FOR STORING THE LOCAL FLUX ON THE
C               SURFACE-AVERAGED TALLY ARRAYS
C  FIND FLX: THE FLUX TO THIS SURFACE ELEMENT TO BE USED FOR
C            CHEMICAL SPUTTERING FLUX DEPENDENCE
            IF (MSURF.GT.NLIM.AND.NLMPGS.GT.NLIMPS) THEN
              IF (LEVGEO.LE.3) THEN
                ISTS=MSURF-NLIM
                IF (INUMP(ISTS,1).NE.0) MSURFG=NPCELL+(NTCELL-1)*NP2T3
                IF (INUMP(ISTS,2).NE.0) MSURFG=NRCELL+(NTCELL-1)*NR1P2
                IF (INUMP(ISTS,3).NE.0) MSURFG=NRCELL+(NPCELL-1)*NR1P2
                MSURFG=NLIM+NSTS+MSURFG+(ISTS-1)*NGITT
                FLX=FLXOUT(MSURFG)
              ELSE IF (LEVGEO.EQ.4) THEN
                MSURFG=NLIM+NSTS+INSPAT(IPOLG,MRSURF)
                FLX=FLXOUT(MSURFG)
              ELSE
                MSURFG=0
                FLX=FLXOUT(MSURF)
              END IF
            ELSEIF (MSURF.GT.0) THEN
              MSURFG=0
              FLX=FLXOUT(MSURF)
            ELSE
              MSURFG=0
              FLX=0
            ENDIF

C  WTOTP, WTOTE, ETOTP: INTEGRAL FLUXES FOR SCALING
cdr  mostly these tallies wtotp, etotp are redundant.
cdr  They should coincide with the totals pppli, eppli,
cdr  unless there are bulk secondaries as well
cdr  from RC processes (e.g. photon emission plus a bulk lower state atom)
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP ATOMIC
#endif
            WTOTP(IPLS,ISTRA)=WTOTP(IPLS,ISTRA)-WEIGHT
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP ATOMIC
#endif
            WTOTE(ISTRA)=WTOTE(ISTRA)-ZIWL(IPLS)*WEIGHT
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP ATOMIC
#endif
            ETOTP(ISTRA)=ETOTP(ISTRA)-E0*WEIGHT
C  NEW (2004) VOLUME-AVERAGED TALLIES
C  PPPL, EPPL AND THEIR INTEGRALS: ALSO FOR GLOBAL PARTICLE & ENERGY BALANCE
            IF (LPPPL) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
              PPPL(IPLS,NCELLT)=PPPL(IPLS,NCELLT)-WEIGHT
            ENDIF
            IF (LEPPL) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
              EPPL(IPLS,NCELLT)=EPPL(IPLS,NCELLT)-E0*WEIGHT
            ENDIF
CDR  missing here: mppl_vec and epel tallies (have not been needed so far).
C  SURFACE-AVERAGED TALLIES (NOTE: FLUXES HERE COUNTED POSITIVE,
C                            BUT INTEGRALS OF OUTGOING SURFACE FLUXES
C                            POTPLI,... ARE TAKEN NEGATIVE).
C  POTPL,EOTPL,....FOR PRINTOUT OF SURFACE FLUXES
            ITYP_OLD=4
            CALL EIRENE_UPDATE_SURFACE (ITYP_OLD,IPLS,WEIGHT,1)

            IF (NADSI.GE.1) CALL EIRENE_UPSUSR(-WEIGHT,1)
            IF (NADSPC.GE.1) CALL EIRENE_UPDATE_SPECTRUM(-WEIGHT,1,0)
C
            IF (NLTRC) THEN
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP CRITICAL
#endif
              CALL EIRENE_CHCTRC(X0,Y0,Z0,0,1)
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP END CRITICAL
#endif
            ENDIF
C
C  REFLECT THIS BULK ION AS TEST PARTICLE FROM SURFACE NO. MSURF
C
C  BUT FIRST: CALL SPUTTER MODEL IF REQUESTED
C
            FMASS=DBLE(NMASSP(IPLS))
            FCHAR=DBLE(NCHARP(IPLS))
C
            WGHTSP=0.
            WGHTSC=0.
            YIELD1=0.
            YIELD2=0.
            ISSPTP=0
            ISSPTC=0
C
            NLSPUT=.FALSE.
            ITYP_OLD = 4
            IOLD = IPLS

csw 10jan2011
CVK       IF (ILSPT(MSURF).NE.0) THEN
!pb  allow for bulk particle to sputter at transparent surface
!pb  because of gap between outer plasma surface and wall in SOLPS
!VK from AK locate
            IF(ISPUT(1,MSURF).NE.0 .OR. ISPUT(2,MSURF).NE.0) THEN
csw

cdr  ilspt=0 in case of transparent surfaces was a safety procedure in subr. input.f
cdr  this has now been bypassed. Better: do that in couple_b2 (case-specific), but not in eirene itself

C  SAVE INCIDENT PARTICLE SPEED AND ENERGY, SURFACE NORMAL, ETC...
              E0S=E0
              WEIGHS=WEIGHT
              VELS=VEL
              VELXS=VELX
              VELYS=VELY
              VELZS=VELZ
              ISPZS=ISPZ
C
              CALL EIRENE_SPUTR1(WMINS,FMASS,FCHAR,FLX,
     .                    ISRS(ISPZ,MSURF),
     .                    YIELD1,
     .                    ISSPTP,ESPTP,VSPTP,VXSPTP,VYSPTP,VZSPTP,
     .                    ISRC(ISPZ,MSURF),
     .                    YIELD2,
     .                    ISSPTC,ESPTC,VSPTC,VXSPTC,VYSPTC,VZSPTC,
     .                    YSPTWL)
              NLSPUT=YIELD1.GT.0..OR.YIELD2.GT.0.
              IF (YIELD1.gt.0.) THEN
                WGHTSP=WEIGHT*YIELD1
              ELSE IF (YIELD1.ne.0.) THEN
                WRITE(IUNOUT,*) 'Strange sputtering yield ',YIELD1
              ENDIF
              IF(YIELD2.gt.0.) THEN
                WGHTSC=WEIGHT*YIELD2
              ELSE IF (YIELD2.ne.0.) THEN
                WRITE(IUNOUT,*) 'Strange sputtering yield ',YIELD2
              ENDIF
C
C  UPDATE SPUTTER SURFACE TALLIES. SAME AS IN SUBR. ESCAPE, BUT HERE
C                                  FOR INCICENT BULK IONS
C  NOW MOVED TO SUBROUTINE EIRENE_UPDATE_SPTFLX, CALLED SEPARATELY
C  FOR PHYSICAL AND CHEMICAL SPUTTERING RESP.
              ITYP_OLD  = 4
              IOLD = IPLS
              IGASP_OLD = ISRS(ISPZ,MSURF)
              IGASC_OLD = ISRC(ISPZ,MSURF)

              IF (NLSPUT) THEN

C   update total sputter fluxes for those cases in which sputtered particle species index is not set
C   (e.g. if target material is not an eirene test particle in this run)

                IF (WGHTSP.GT.0.AND.ISSPTP.EQ.0)
     .            CALL EIRENE_UPDATE_SPTFLX (ITYP_OLD,IOLD,
     .                                       WGHTSP,1)
                IF (WGHTSC.GT.0..AND.ISSPTC.EQ.0)
     .            CALL EIRENE_UPDATE_SPTFLX (ITYP_OLD,IOLD,
     .                                       WGHTSC*YSPTWL,1)
C
              ENDIF
            ENDIF
C
C  PHYSICAL SPUTTERING
C
            IF (WGHTSP.GT.0..AND.ISSPTP.GT.0) THEN
C  PHYSICAL SPUTTERING, RESTORE PHYSICALLY SPUTTERED PARTICLE PARAMETERS
C  SCORE ALL RELEVANT TALLIES
C
              ISPZ=ISSPTP
              ITYP=ISPEZI(ISPZ,-1)
              IPHOT=ISPEZI(ISPZ,0)
              IATM=ISPEZI(ISPZ,1)
              IMOL=ISPEZI(ISPZ,2)
              IION=ISPEZI(ISPZ,3)
              IPLS=ISPEZI(ISPZ,4)
              E0=ESPTP
              WEIGHT=WGHTSP
              VEL=VSPTP
              VELX=VXSPTP
              VELY=VYSPTP
              VELZ=VZSPTP
C

C.....................................................................
C
              IF (NLTRC.AND.TRCHST) THEN
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP CRITICAL
#endif
                WRITE (iunout,*) 'AFTER SUBR. SPUTER: PHYS. SPUTTERING'
                WRITE (iunout,'(1X,A8)') TEXTS(ISPZ)
                CALL EIRENE_MASR1('YIELDP  ',YIELD1)
                CALL EIRENE_MASR6 (
     .             'VELX,VELY,VELZ,VEL,E0,WEIGHT                    ',
     .              VELX,VELY,VELZ,VEL,E0,WEIGHT)
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP END CRITICAL
#endif
              ENDIF
C
cdr  species index of physically sputtered particle is known.
cdr  update total and sputtered species-resolved sputtered fluxes
              CALL EIRENE_UPDATE_SPTFLX (ITYP_OLD,IOLD,WGHTSP,2)
C
              IF (NADSI.GE.1) CALL EIRENE_UPSUSR(WGHTSP,2)
              IF (NADSPC_S.GE.1) CALL EIRENE_UPDATE_SPECTRUM(WGHTSP,2,0)

              IF (IGASP_OLD.EQ.0) GOTO 4711 ! SCORE SPUTTERED PARTICLES
                                            ! ON SURFACE/VOLUME TALLIES
C                                             ONLY IF THEY ARE FOLLOWED.
C                                  OTHERWISE: ONLY ON SPUTTER TALLIES
              CALL EIRENE_UPDATE_SURFACE (ITYP_OLD,IPLS,WGHTSP,2)
C
              SELECT CASE (ITYP)
                CASE (1)
                  IF (.NOT.LOGATM(IATM,ISTRA)) LOGATM(IATM,ISTRA)=.TRUE.
                  IF (LPPAT) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                    PPAT(IATM,NCELLT)=PPAT(IATM,NCELLT)+WEIGHT
                  ENDIF
                  IF (LEPAT) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                    EPAT(NCELLT)=EPAT(NCELLT)+E0*WEIGHT
                  ENDIF
                CASE (2)
                  IF (.NOT.LOGMOL(IMOL,ISTRA)) LOGMOL(IMOL,ISTRA)=.TRUE.
                  IF (LPPML) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                    PPML(IMOL,NCELLT)=PPML(IMOL,NCELLT)+WEIGHT
                  ENDIF
                  IF (LEPML) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                    EPML(NCELLT)=EPML(NCELLT)+E0*WEIGHT
                  ENDIF
                CASE (3)
                  IF (.NOT.LOGION(IION,ISTRA)) LOGION(IION,ISTRA)=.TRUE.
                  IF (LPPIO) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                    PPIO(IION,NCELLT)=PPIO(IION,NCELLT)+WEIGHT
                  ENDIF
                  IF (LEPIO) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                    EPIO(NCELLT)=EPIO(NCELLT)+E0*WEIGHT
                  ENDIF
              END SELECT



C  FOLLOW SPUTTERED PARTICLES LATER. PUT THEM INTO STATISTICAL CELLAR
C.....................................................................
C  SPLITTING
C
              NLEVEL=NLEVEL+1
C  SAVE LOCATION, WEIGHT AND OTHER PARAMETERS AT CURRENT LEVEL
              RSPLST(1:NPARTC,NLEVEL)=RPST(1:NPARTC)
              ISPLST(1:MPARTC,NLEVEL)=IPST(1:MPARTC)
C  NUMBER OF NODES AT THIS LEVEL
              NODES(NLEVEL)=2
C
C  SPLITTING DONE.

            ENDIF
C
C  CHEMICAL SPUTTERING
C
 4711       IF (WGHTSC.GT.0..AND.ISSPTC.GT.0) THEN
C  CHEMICAL SPUTTERING, RESTORE CHEMICALLY SPUTTERED PARTICLE PARAMETERS
C  SCORE ALL RELEVANT TALLIES
              ISPZ=ISSPTC
              ITYP=ISPEZI(ISPZ,-1)
              IPHOT=ISPEZI(ISPZ,0)
              IATM=ISPEZI(ISPZ,1)
              IMOL=ISPEZI(ISPZ,2)
              IION=ISPEZI(ISPZ,3)
              IPLS=ISPEZI(ISPZ,4)
              E0=ESPTC
              WEIGHT=WGHTSC
              VEL=VSPTC
              VELX=VXSPTC
              VELY=VYSPTC
              VELZ=VZSPTC
C
C.....................................................................
C
              IF (NLTRC.AND.TRCHST) THEN
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP CRITICAL
#endif
                WRITE (iunout,*) 'AFTER SUBR. SPUTER: CHEM. SPUTTERING'
                WRITE (iunout,'(1X,A8)') TEXTS(ISPZ)
                CALL EIRENE_MASR1('YIELDC  ',YIELD2)
                CALL EIRENE_MASR6 (
     .             'VELX,VELY,VELZ,VEL,E0,WEIGHT                    ',
     .              VELX,VELY,VELZ,VEL,E0,WEIGHT)
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP END CRITICAL
#endif
              ENDIF
C
cdr  species index of chemically sputtered particle is known.
cdr  update total and sputtered species-resolved sputtered fluxes

              CALL EIRENE_UPDATE_SPTFLX (ITYP_OLD,IOLD,WGHTSC*YSPTWL,2)
              IF (NADSI.GE.1) CALL EIRENE_UPSUSR(WGHTSC*YSPTWL,2)
              IF (NADSPC_S.GE.1)
     .         CALL EIRENE_UPDATE_SPECTRUM(WGHTSC*YSPTWL,2,0)

              IF (IGASC_OLD.EQ.0) GOTO 4712 ! SCORE SPUTTERED PARTICLES
                                 ! ON SURFACE/VOLUME TALLIES ONLY
C                                  IF THEY WILL BE TRACED LATER.
C                                  OTHERWISE: ONLY ON SPUTTER TALLIES
              CALL EIRENE_UPDATE_SURFACE (ITYP_OLD,IPLS,WGHTSC,2)
C
              SELECT CASE (ITYP)
                CASE (1)
                  IF (.NOT.LOGATM(IATM,ISTRA)) LOGATM(IATM,ISTRA)=.TRUE.
                  IF (LPPAT) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                    PPAT(IATM,NCELLT)=PPAT(IATM,NCELLT)+WEIGHT
                  ENDIF
                  IF (LEPAT) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                    EPAT(NCELLT)=EPAT(NCELLT)+E0*WEIGHT
                  ENDIF
                CASE (2)
                  IF (.NOT.LOGMOL(IMOL,ISTRA)) LOGMOL(IMOL,ISTRA)=.TRUE.
                  IF (LPPML) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                    PPML(IMOL,NCELLT)=PPML(IMOL,NCELLT)+WEIGHT
                  ENDIF
                  IF (LEPML) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                    EPML(NCELLT)=EPML(NCELLT)+E0*WEIGHT
                  ENDIF
                CASE (3)
                  IF (.NOT.LOGION(IION,ISTRA)) LOGION(IION,ISTRA)=.TRUE.
                  IF (LPPIO) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                    PPIO(IION,NCELLT)=PPIO(IION,NCELLT)+WEIGHT
                  ENDIF
                  IF (LEPIO) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                    EPIO(NCELLT)=EPIO(NCELLT)+E0*WEIGHT
                  ENDIF
              END SELECT


C  FOLLOW SPUTTERED PARTICLES LATER. PUT THEM INTO STATISTICAL CELLAR
C.....................................................................
C  SPLITTING
C
              NLEVEL=NLEVEL+1
C  SAVE LOCATION, WEIGHT AND OTHER PARAMETERS AT CURRENT LEVEL
              RSPLST(1:NPARTC,NLEVEL)=RPST(1:NPARTC)
              ISPLST(1:MPARTC,NLEVEL)=IPST(1:MPARTC)
C  NUMBER OF NODES AT THIS LEVEL
              NODES(NLEVEL)=2
C
C  SPLITTING DONE

            ENDIF
C
C  RESTORE INCIDENT PARTICLE, FOR SURFACE REFLECTION ROUTINE
C
 4712       CONTINUE

csw 10jan2012
cvk       IF (ILSPT(MSURF).NE.0) THEN
            IF (NLSPUT) THEN
csw
              E0=E0S
              WEIGHT=WEIGHS
              VEL=VELS
              VELX=VELXS
              VELY=VELYS
              VELZ=VELZS
              ISPZ=ISPZS
              LGPART=.FALSE.
            ENDIF
C
C
C  NEXT: CALL REFLECTION MODEL
C
            CALL EIRENE_REFLC1 (WMINS,FMASS,FCHAR,NPRT(ISPZ),
     .                   ISRF(ISPZ,MSURF),ISRT(ISPZ,MSURF))
            ISPZ=ISPEZ(ITYP,IPHOT,IATM,IMOL,IION,IPLS)
C
            IF (NLTRC.AND.TRCHST) THEN
cym
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP CRITICAL
#endif
              IF (LGPART) THEN
                WRITE (iunout,*) 'AFTER SUBR. REFLEC:' !,' ithread =',
!     .              omp_get_thread_num()
                WRITE (iunout,'(1X,A8)') TEXTS(ISPZ)
                CALL EIRENE_MASR6 (
     .             'VELX,VELY,VELZ,VEL,E0,WEIGHT                    ',
     .              VELX,VELY,VELZ,VEL,E0,WEIGHT)
              ELSE
                WRITE (iunout,*) 'ABSORBED IN SUBR. REFLEC'
              ENDIF
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP END CRITICAL
#endif
            ENDIF
C
C  NOW: SCORE SURFACE TALLIES. REEMITTED CURRENTS
C
C  (VOLUME TALLIES PPAT,PPML,... WILL BE DONE BELOW,
C                   ONCE FOR NLPNT,NLLNE,NLSRF,NLVOL)
C
C
            IF (LGPART)
     .       CALL EIRENE_UPDATE_SURFACE (ITYP_OLD,IPLS,WEIGHT,2)
            IF (NADSI.GE.1) CALL EIRENE_UPSUSR(WEIGHT,2)
            IF (NADSPC.GE.1) CALL EIRENE_UPDATE_SPECTRUM(WEIGHT,2,0)
C
          ELSEIF (NLVOL(ISTRA)) THEN ! and ityp=4
C
C  IDENTIFY "INCIDENT" BULK PARTICLE IPLS
C  SAMPLE FROM MAXWELLIAN AT LOCAL PLASMA PARAMETERS TIIN AND (VXIN,VYIN,VZIN)
C  IN CELL ICELL=NCELL
C
!           nloop=npts(istra)
!           DO ILOOP=1,nloop

            NFLAG=2
            IDUM=1

c           DUMT(1)=SQRT(TIIN(IPLS,NCELL)/RMASSp(Ipls))*CVEL2A
c           DUMT(2)=DUMT(1)
c           DUMT(3)=DUMT(1)
c           DUMV(1)=0._DP
c           DUMV(2)=0._DP
c           DUMV(3)=0._DP

            CALL EIRENE_VELOCX(NCELL,VXO,VYO,VZO,VO,IO,NO,VELQ,NFLAG,
     .                         IDUM,DUMT,DUMV)
            E0=VELQ*CVRSSP(IPLS)
            IF (.NOT.LOGPLS(IPLS,ISTRA)) LOGPLS(IPLS,ISTRA)=.TRUE.
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP ATOMIC
#endif
            WTOTP(IPLS,ISTRA)=WTOTP(IPLS,ISTRA)-WEIGHT
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP ATOMIC
#endif
            WTOTE(ISTRA)=WTOTE(ISTRA)-ZIWL(IPLS)*WEIGHT
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP ATOMIC
#endif
            ETOTP(ISTRA)=ETOTP(ISTRA)-E0*WEIGHT
            IF (LPPPL) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
              PPPL(IPLS,NCELLT)=PPPL(IPLS,NCELLT)-WEIGHT
            ENDIF
            IF (LEPPL) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
              EPPL(IPLS,NCELLT)=EPPL(IPLS,NCELLT)-E0*WEIGHT
            ENDIF
C           IF (LEPEL) EPEL(NCELLT)=EPEL(NCELLT)- ???  ELECTRON ENERGY LOSS/GAIN ASSOCIATED WITH PROCESS IRRC
            IF (NLTRC) THEN
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP CRITICAL
#endif
              CALL EIRENE_CHCTRC(X0,Y0,Z0,0,1)
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP END CRITICAL
#endif
            ENDIF

C
C  BULK SPECIES DONE
C  NEXT: IDENTIFY RESULTING TEST PARTICLE SPECIES
C  FOR THIS: FIRST FIND IRRC
C
C  SORLIM GT.0, HENCE: VOLUME RECOMBINATION SOURCE RATES ON TABRC1
C  RECOMBINING BULK ION (IPLS,E0,WEIGHT,...) IS NOW IDENTIFIED
C  FIND TYPE AND SPECIES OF NEW TEST PARTICLE FROM RECOMB. PROCESS: IRRC
            ISTEP=NINT(SORIND(IVOLM,ISTRA))
            IF (ISTEP.EQ.0) THEN
              IF (SORLIM(IVOLM,ISTRA).LE.0._DP) THEN
                WRITE (iunout,*) 'SPECIES DISTRIBUTION AFTER SAMUSR ?'
                WRITE (iunout,*) 'EXIT FROM LOCATE'
                CALL EIRENE_EXIT_OWN(1)
              ENDIF
C  FIND RECOMBINATION PROCESS IRRC (AMONGST THOSE AVAILABLE FOR IPLS)
              IF (NPRCI(IPLS).EQ.1) THEN
                IRRC=LGPRC(IPLS,1)
              ELSE
                CUMDIS(0)=0.
                DO IIRC=1,NPRCI(IPLS)
                  IRRC=LGPRC(IPLS,IIRC)
                  IF (NSTORDR >= NRAD) THEN
                    CUMDIS(IIRC)=CUMDIS(IIRC-1)+TABRC1(IRRC,NCELL)
                  ELSE
                    CUMDIS(IIRC)=CUMDIS(IIRC-1)+EIRENE_FTABRC1(IRRC,
     .                                                         NCELL)
                  END IF
                END DO
C  SAMPLE IIRC (AND HENCE: IRRC) FROM CUMDIS
                ZEP1=RANF_EIRENE()*CUMDIS(NPRCI(IPLS))
                DO IRC=1,NPRCI(IPLS)-1
                  IF (ZEP1.LE.CUMDIS(IRC)) THEN
                    IIRC=IRC
                    GOTO 560
                  ENDIF
                ENDDO
                IIRC=NPRCI(IPLS)
  560           IRRC=LGPRC(IPLS,IIRC)
              ENDIF
            ELSE
C  RECOMBINATION PROCESS IRRC IS KNOWN FOR THIS SUBSTRATUM
              IRRC=ISTEP
            ENDIF
C
C  IRRC NOW IDENTIFIED
C
C  IS THERE A BULK SECONDARY ?
            IF (NPLPRC(IRRC).GT.0) THEN
              ITYP_B1=4
              IPLS_B1=NPLPRC(IRRC)
              IF (IPLS_B1.LE.0.OR.IPLS_B1.GT.NPLSI) GOTO 999
              IF (.NOT.LOGPLS(IPLS_B1,ISTRA))
     .  LOGPLS(IPLS_B1,ISTRA)=.TRUE.
              WEIGHT_B1=WEIGHT
              E0_B1=E0
              GOTO 570
C  IS THERE A TEST SECONDARY ?
            ELSEIF (NATPRC(IRRC).GT.0) THEN
              ITYP=1
              IATM=NATPRC(IRRC)
              RSQDV=RSQDVA(IATM)
              IF (IATM.LE.0.OR.IATM.GT.NATMI) GOTO 999
              GOTO 570
            ELSEIF (NMLPRC(IRRC).GT.0) THEN
              ITYP=2
              IMOL=NMLPRC(IRRC)
              RSQDV=RSQDVM(IMOL)
              IF (IMOL.LE.0.OR.IMOL.GT.NMOLI) GOTO 999
              GOTO 570
            ELSEIF (NIOPRC(IRRC).GT.0) THEN
              ITYP=3
              IION=NIOPRC(IRRC)
              RSQDV=RSQDVI(IION)
              IF (IION.LE.0.OR.IION.GT.NIONI) GOTO 999
              GOTO 570
            ELSEIF (NPHPRC(IRRC).GT.0) THEN
              ITYP=0
              IPHOT=NPHPRC(IRRC)
              RSQDV=0.
              IF(IPHOT.LE.0.OR.IPHOT.GT.NPHOTI) GOTO 999
              GOTO 570
            ELSE
              GOTO 999
            ENDIF
C
  570       CONTINUE
C  IS THERE A 2ND SECONDARY ?
C
C   BULK SECONDARY ?
            IF (NPLPRC_2(IRRC).GT.0) THEN
              ITYP_B2=4
              IPLS_B2=NPLPRC_2(IRRC)
              IF (IPLS_B2.LE.0.OR.IPLS_B2.GT.NPLSI) GOTO 999
              IF (.NOT.LOGPLS(IPLS_B2,ISTRA))
     .  LOGPLS(IPLS_B2,ISTRA)=.TRUE.
              WEIGHT_B2=WEIGHT
              E0_B2=E0
              GOTO 580
C  TEST SECONDARY ?
            ELSEIF (NATPRC_2(IRRC).GT.0) THEN
              ITYP=1
              IATM=NATPRC_2(IRRC)
              RSQDV=RSQDVA(IATM)
              IF (IATM.LE.0.OR.IATM.GT.NATMI) GOTO 999
              GOTO 580
            ELSEIF (NMLPRC_2(IRRC).GT.0) THEN
              ITYP=2
              IMOL=NMLPRC_2(IRRC)
              RSQDV=RSQDVM(IMOL)
              IF (IMOL.LE.0.OR.IMOL.GT.NMOLI) GOTO 999
              GOTO 580
            ELSEIF (NIOPRC_2(IRRC).GT.0) THEN
              ITYP=3
              IION=NIOPRC_2(IRRC)
              RSQDV=RSQDVI(IION)
              IF (IION.LE.0.OR.IION.GT.NIONI) GOTO 999
              GOTO 580
            ELSEIF (NPHPRC_2(IRRC).GT.0) THEN
              ITYP=0
              IPHOT=NPHPRC_2(IRRC)
              RSQDV=0.
              IF(IPHOT.LE.0.OR.IPHOT.GT.NPHOTI) GOTO 999
              GOTO 580
            ENDIF

C  EXACTLY ONE TEST PARTICLE SECONDARY HAS NOW BEEN IDENTIFIED
cdr  new type: ITYP is set.
  580       CONTINUE
            IF (ITYP.GE.4.OR.ITYP.LT.0) GOTO 999
            ISPZ=ISPEZ(ITYP,IPHOT,IATM,IMOL,IION,IPLS)
C
C  SPECIES IDENTIFIED
C  NEXT: NEW VELOCITY, ENERGY, ETC... (still: nlpls and nlvol)
C
C  NEW OPTIONS
            IF (NEMOD1.EQ.1) THEN  ! still for: ityp_old=4 and nlvol
C  MONOENERGETIC, ISOTROP
              EMAX=SORENI(ISTRA)
              E0=EMAX
              VEL=SQRT(E0)*RSQDV
              IF (INIV3.EQ.0) CALL EIRENE_FISOTR
              VELX=FI1(INIV3)
              VELY=FI2(INIV3)
              VELZ=FI3(INIV3)
              INIV3=INIV3-1

cdr:  at this place formerly: options ityp=0, nemod1=9:
cdr   core saturation options for photon emission, left over from
cdr   high pressure discharge lamb applications. Now removed

!  NEXT: PHOTON DEFAULT OPTION for NLVOL, ITYP_old=4. ityp=ityp_new=0

            ELSEIF (ITYP.EQ.0) THEN ! still: within NLVOL,
                                    ! new type: photon

C  PHOTON EMISSION PROFILE OPTIONS 0-9
C  SAMPLE ONLY FROM LINE PROFILES WITHOUT DOPPLER CONTRIBUTION
C  I.E., IN THE REST FRAME OF THE EMITTING PARTICLE
C  SAVE VELOCITY OF EMITTING (BULK) PARTICLE IPLS FOR LATER DOPPLER CORRECTION
              VEL_B=VEL
              VELX_B=VELX
              VELY_B=VELY
              VELZ_B=VELZ
C  SAMPLE ISOTROPIC EMISSION OF PHOTON IN REST FRAME OF EMITTING PARTICLE
              VEL=CLIGHT
              IF (INIV3.EQ.0) CALL EIRENE_FISOTR
              VELX=FI1(INIV3)
              VELY=FI2(INIV3)
              VELZ=FI3(INIV3)
              INIV3=INIV3-1
C  EMITTER VELOCITY COMPONENT IN DIRECTION OF LIGHT EMISSION
              VN=VEL_B*(VELX_B*VELX+VELY_B*VELY+VELZ_B*VELZ)

c FOR ZEEMAN-SAMPLING TEST:
c             VELX=1.
c             VELY=0.
c             VELZ=0.
c             BXIN(NCELL)=0.
c             BYIN(NCELL)=0.
c             BZIN(NCELL)=1.
c
C  SAMPLE THE ENERGY (FREQUENCY) OF THE PHOTON
C  IN CASE OF ZEEMAN SPLITTING, THIS IS CONDITIONAL
C  ON THE DIRECTION OF EMISSION
              KK = NREARC(IRRC)
              E0=EIRENE_PH_ENERGY(NCELL,KK,IPLS,VN,NL_ADD_DOPPLER)
C
C  planck value, for this current temperature, only for testing.
C             IPLSTI=MPLSTI(IPLS)
cdr  PLANCK units: intensity?
cdr  compare with densmodel: planck (and wien).
cdr  add here as well: WIEN function, for cases without stim. emiss.
C             PLA=PLANCK(E0,TIIN(IPLSTI,NCELL),B_NU,1)
C
C  CORRECT FOR DOPPLER SHIFT: XNU = XNU_0*(1+N*VEL_B/CLIGHT)
              IF (NL_ADD_DOPPLER) THEN
                E0=E0*(1._DP+VN/CLIGHT)
              ENDIF

!  options for plotting of sampled volume emission spectra
c
c  put spectrum no. 1, and use energy range from input block 10F
c             if (nadspc < 1) then
c               write (iunout,*) 'locate: no storage for spectr. no. 1'
c               call eirene_exit_own(1)
c             endif
c             msurf=estiml(1)%ispcsrf
c             call update_spectrum (1._dp,1,0)

            ELSE
C  AT THIS POINT: ITYP_NEW NE 0 (NEW TEST PARTICLE IS NOT A PHOTON)
C                 AND NEMOD1 NE 1 (NEW TEST PARTICLE NOT SAMPLED
C                 FROM MONOENERGETIC ISOTROPIC DISTRIBUTION)
C
C  OLD DEFAULT: SAMPLING FROM LOCAL MAXWELLIAN, I.E.,
C               SAMPLED BULK PARTICLE VELOCITY ALSO FOR NEW TEST PARTICLE
C               E.G.: VOLUME RECOMBINATION OF PLASMA IONS INTO NEUTRALS
C           E0=E0
C           VEL=VEL
C
            ENDIF

c           end do ! iloop
c           IF (NLTRC) CALL EIRENE_CHCTRC(X0,Y0,Z0,0,1)

c  parts for plotting emission spectrum removed from here --> development branch

            IF (NLTRC.AND.TRCHST) THEN
              WRITE (iunout,*) 'AFTER RECOMBINATION:'
              CALL EIRENE_MASJ6
     .             ('ITYP,IPHOT,IATM,IMOL,IION,IPLS                  ',
     .               ITYP,IPHOT,IATM,IMOL,IION,IPLS)
            ENDIF
C
C
          ELSEIF (NLLNE(ISTRA)) THEN ! and ityp_old=4
            WRITE (iunout,*)
     .        'BULK ION LINE SOURCE NOT READY, EXIT CALLED'
            CALL EIRENE_EXIT_OWN(1)
C
          ELSEIF (NLPNT(ISTRA)) THEN ! and ityp_old=4
            WRITE (iunout,*)
     .        'BULK ION POINT SOURCE NOT READY, EXIT CALLED'
            CALL EIRENE_EXIT_OWN(1)
          ENDIF
C
C  NLPNT,NLLNE,NLSRF,NLVOL DONE for original ITYP=4.
cdr  ITYP is now changed from ityp=4 to ITYP of the next generation test particle
C
C  VOLUME TALLIES FOR TEST SECONDARIES FROM INITIAL BULK PARTICLES
          SELECT CASE (ITYP)
            CASE (1)
              IF (.NOT.LOGATM(IATM,ISTRA)) LOGATM(IATM,ISTRA)=.TRUE.
              IF (LPPAT) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PPAT(IATM,NCELLT)=PPAT(IATM,NCELLT)+WEIGHT
              ENDIF
              IF (LEPAT) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                EPAT(NCELLT)=EPAT(NCELLT)+E0*WEIGHT
              ENDIF
              LAST_EVENT%ISPEZ = IATM
            CASE (2)
              IF (.NOT.LOGMOL(IMOL,ISTRA)) LOGMOL(IMOL,ISTRA)=.TRUE.
              IF (LPPML) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PPML(IMOL,NCELLT)=PPML(IMOL,NCELLT)+WEIGHT
              ENDIF
              IF (LEPML) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                EPML(NCELLT)=EPML(NCELLT)+E0*WEIGHT
              ENDIF
              LAST_EVENT%ISPEZ = IMOL
            CASE (3)
              IF (.NOT.LOGION(IION,ISTRA)) LOGION(IION,ISTRA)=.TRUE.
              IF (LPPIO) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PPIO(IION,NCELLT)=PPIO(IION,NCELLT)+WEIGHT
              ENDIF
              IF (LEPIO) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                EPIO(NCELLT)=EPIO(NCELLT)+E0*WEIGHT
              ENDIF
              LAST_EVENT%ISPEZ = IION
            CASE (0)
              IF (.NOT.LOGPHOT(IPHOT,ISTRA)) LOGPHOT(IPHOT,ISTRA)=.TRUE.
              IF (LPPPHT) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PPPHT(IPHOT,NCELLT)=PPPHT(IPHOT,NCELLT)+WEIGHT
              ENDIF
              IF (LEPPHT) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                EPPHT(NCELLT)=EPPHT(NCELLT)+E0*WEIGHT
              ENDIF
              LAST_EVENT%ISPEZ = IPHOT
          END SELECT
C  TALLIES FOR BULK-SECONDARIES (IF ANY)
          IF (ITYP_B1.EQ.4) THEN
            IF (.NOT.LOGPLS(IPLS_B1,ISTRA)) LOGPLS(IPLS_B1,ISTRA)=.TRUE.
            IF (LPPPL) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
              PPPL(IPLS_B1,NCELLT)=PPPL(IPLS_B1,NCELLT)+
     .                                      WEIGHT_B1
            ENDIF
            IF (LEPPL) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
              EPPL(IPLS_B1,NCELLT)=EPPL(IPLS_B1,NCELLT)+
     .                                      E0_B1*WEIGHT_B1
            ENDIF
          ELSEIF (ITYP_B2.EQ.4) THEN
            IF (.NOT.LOGPLS(IPLS_B2,ISTRA)) LOGPLS(IPLS_B2,ISTRA)=.TRUE.
            IF (LPPPL) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
              PPPL(IPLS_B2,NCELLT)=PPPL(IPLS_B2,NCELLT)+
     .                                      WEIGHT_B2
            ENDIF
            IF (LEPPL) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
              EPPL(IPLS_B2,NCELLT)=EPPL(IPLS_B2,NCELLT)+
     .                                      E0_B2*WEIGHT_B2
            ENDIF
          ENDIF
C  TALLIES FOR SECONDARY ELECTRONS  (TO BE DONE)

cdr  finished with primary source ITYP_old=4
cdr  Next: ityp_old=0

      END SELECT
C
 5000 CONTINUE

!  PARTICLE TYPE AND SPECIES HAVE CHANGED
!  PREPARE POINTER FOR UNIFIED SUBROUTINES
      IF (LGPART) CALL EIRENE_SWITCH_PARTINFO

C  RECORD EVENT
      LAST_EVENT%IFLAG = 1
      LAST_EVENT%NCELL = NCELLT
      LAST_EVENT%ITYP = ITYP
      LAST_EVENT%E0 = E0
      LAST_EVENT%WEIGHT = WEIGHT
      SELECT CASE (ITYP)
        CASE (1)
          LAST_EVENT%ISPEZ = IATM
        CASE (2)
          LAST_EVENT%ISPEZ = IMOL
        CASE (3)
          LAST_EVENT%ISPEZ = IION
        CASE (0)
          LAST_EVENT%ISPEZ = IPHOT
      END SELECT

C
C  HAS THE SOURCE PARTICLE BEEN ABSORBED IN SUBR. REFLEC OR SPUTER?
C
      IF (.NOT.LGPART) RETURN

      IF (NLRAY(ISTRA)) THEN
        TRAJ(ITRJ)%TRJ%VX = VELX
        TRAJ(ITRJ)%TRJ%VY = VELY
        TRAJ(ITRJ)%TRJ%VZ = VELZ
        TRAJ(ITRJ)%TRJ%WGHT = WEIGHT
        TRAJ(ITRJ)%TRJ%P1 = (/ X0, Y0, Z0 /)
        TRAJ(ITRJ)%TRJ%TYP = ITYP
        NLTRJ = .TRUE.
      END IF
C
C  IS THE PARTICLE LAUNCHED OUTSIDE THE COMPUTATIONAL BOX?
C
C  TEST FOR CORRECT CELL NUMBER AT BIRTH POINT
C  KILL PARTICLE, IF WRONG CELL INDICES
C
      IF (NLSRFX) THEN
C  PARTICLE ON SURFACE. RADIAL CELL NO. MAY BE WRONG
C  FIND SIGN SG OF FLIGHT RELATIVE TO SURFACE NORMAL
        IF (LEVGEO.EQ.1) THEN
          SG=SIGN(1._DP,VELX)
        ELSEIF (LEVGEO.EQ.2) THEN
          SG=VELX*(X0-EP1(MRSURF))*ELLQ(MRSURF)+VELY*Y0
        ELSEIF (LEVGEO.EQ.3) THEN
          SG=VELX*PLNX(MRSURF,NPCELL)+VELY*PLNY(MRSURF,NPCELL)
        ELSEIF ((LEVGEO==4) .OR. (LEVGEO==5)) THEN
          SG = 1
        ELSEIF (LEVGEO==10) THEN
C  IN USER-SUPPLIED GEOMETRY OPTION: NRCELL MUST BE CORRECT ALREADY
C                                    MRSURF IS NOT NCESSARILY TRANSFERRED
          SG = 1
        ENDIF
C
C  IN CASE OF LEVGEO 10 NRCELL MUST BE KNOWN ALREADY, AND MRSURF NOT NECESSARILY
C  NO FURTHER CORRECTION TO NRCELL DONE.
        IF (LEVGEO .NE. 10) THEN

C  SET NRCELL FROM MRSURF AND SG
          IF (SG.LT.0) THEN
            NRCELL=MRSURF-1
          ELSEIF (SG.GT.0) THEN
            NRCELL=MRSURF
          ELSE
            WRITE (iunout,*) 'ERROR EXIT IN LOCATE, SG=0'
            CALL EIRENE_EXIT_OWN(1)
          ENDIF

        ENDIF
      ELSEIF (NLSRFY) THEN
C  POLOIDAL CELL NO. MAY BE WRONG
        IF (LEVGEO.EQ.1) THEN
          SG=SIGN(1._DP,VELY)
        ELSEIF (LEVGEO.EQ.2.OR.LEVGEO.EQ.3) THEN
          SG=VELX*PPLNX(NRCELL,MPSURF)+VELY*PPLNY(NRCELL,MPSURF)
        ENDIF
        IF (SG.LT.0) THEN
          NPCELL=MPSURF-1
        ELSEIF (SG.GT.0) THEN
          NPCELL=MPSURF
        ELSE
          WRITE (iunout,*) 'ERROR EXIT IN LOCATE, SG=0'
          CALL EIRENE_EXIT_OWN(1)
        ENDIF
        IPOLG=NPCELL
      ELSEIF (NLSRFZ) THEN
C  TOROIDAL CELL NO. MAY BE WRONG
      ENDIF

      IF (NLTEST) THEN
        CALL EIRENE_CLLTST(IRET)
        IF (IRET.EQ.1) GOTO 997
      ELSE
        NLTST=.FALSE.
        NLTST=NLTST.OR.(NLRAD.AND.(NRCELL.GT.NR1ST.OR.NRCELL.LT.0))
        NLTST=NLTST.OR.(NLPOL.AND.(NPCELL.GT.NP2ND.OR.NPCELL.LT.1))
        NLTST=NLTST.OR.(NLTOR.AND.(NTCELL.GT.NT3RD.OR.NTCELL.LT.1))
        NLTST=NLTST.OR.(NRCELL.EQ.0.AND.
     .                            (NACELL.GT.NRADD.OR.NACELL.LT.1))
        IF (NLTST) GOTO 995
      ENDIF
      RETURN
  990 CONTINUE
      WRITE (iunout,*) 'ERROR IN LOCATE: ILSIDE OF SOURCE SURFACE IS 0.'
      WRITE (iunout,*)
     .  'THUS NO OUTER NORMAL CAN BE DEFINED. EXIT CALLED'
      WRITE (iunout,*)
     .  'SET EITHER ILSIDE NE 0 OR USE EIRMOD_SORIFL FLAG'
      WRITE (iunout,*) 'MSURF,ISTSF,NRCELL,NPCELL,NTCELL'
      WRITE (iunout,*)  MSURF,ITRSF,NRCELL,NPCELL,NTCELL
      CALL EIRENE_EXIT_OWN(1)
  992 CONTINUE
      WRITE (iunout,*) 'ERROR IN LOCATE: RADON-NIKODYM CONDITION'
      WRITE (iunout,*) 'VIOLATED FOR NON-ANALOG SOURCE SPECIES SAMPLING'
      WRITE (iunout,*) 'CHECK DATM,DMOL,DION OR DPLS ARRAYS (BLOCK) 6'
      CALL EIRENE_EXIT_OWN(1)
  995 CONTINUE
      WRITE (iunout,*) 'PARTICLE LAUNCHED OUTSIDE THE COMPUTATIONAL BOX'
      WRITE (iunout,*) 'OR WITH INVALID CELL INDICES'
      WRITE (iunout,*) 'NPANU,X0,Y0,Z0 ',NPANU,X0,Y0,Z0
      WRITE (iunout,*) 'NRCELL,NPCELL,NTCELL,NBLOCK,NACELL ',
     .                  NRCELL,NPCELL,NTCELL,NBLOCK,NACELL
      CALL EIRENE_EXIT_OWN(1)
  996 CONTINUE
      WRITE (iunout,*) 'BULK ION LAUNCHED IN WRONG DIRECTION'
      WRITE (iunout,*) 'NPANU,VXWL,VYWL,VZWL ',
     .                  NPANU,VXWL(IPLS),VYWL(IPLS),VZWL(IPLS)
      WRITE (iunout,*) '      CRTX,CRTY,CRTZ ',CRTX,CRTY,CRTZ
      CALL EIRENE_EXIT_OWN(1)
  997 CONTINUE
      WRITE (iunout,*)
     .  'TEST PARTICLE LAUNCHED WITH INVALID CELL INDICES'
      IF (NLTRC) THEN
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP CRITICAL
#endif
        CALL EIRENE_CHCTRC(X0,Y0,Z0,16,18)
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP END CRITICAL
#endif
      ENDIF
      WEIGHT=0.
      LGPART=.FALSE.
      RETURN
  998 CONTINUE
      WRITE (iunout,*) 'ERROR IN LOCATE: NEMODS,ITYP= ',
     .                  NEMODS(ISTRA),ITYP
      WRITE (iunout,*) 'INVALID OPTION. TIWD= ',TIWD
      CALL EIRENE_EXIT_OWN(1)
  999 CONTINUE
      WRITE (iunout,*) 'ERROR IN LOCATE: TYPE OR SPECIES OUT OF RANGE'
      CALL EIRENE_EXIT_OWN(1)
      END SUBROUTINE EIRENE_LOCAT1

      SUBROUTINE EIRENE_LOCAT2
      IMPLICIT NONE

      IF (ALLOCATED(WMM)) THEN
        DEALLOCATE (WMM)
        DEALLOCATE (WEISPZ)
        DEALLOCATE (IICSOR)
        DEALLOCATE (ITISOR)
        DEALLOCATE (IUPSOR)
        DEALLOCATE (IFPSOR)
      END IF

      RETURN
      END SUBROUTINE EIRENE_LOCAT2
C
      END MODULE EIRMOD_LOCATE
