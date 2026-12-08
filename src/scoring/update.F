C  27.6.05 updphot: iadd removed
C  21.01.06: photon background for test atoms: removed
C  18.04.06: test ions and atoms: synchronized
C            bug fix: V0_para --> parmom_0 for elastic momentum source
C                                 contribution from atoms.
C  10.01.07: momentum exchange tallies MAPL_VEC, MMPL_VEC, MIPL_VEC
C            included as default EIRENE tallies.
C            Before these tallies have been updated in problem
C            specific section UPTCOP, as COPV tallies.
C  12.02.07: Add user-supplied B field and plasma flow option indpro=8
C            to evaluation of parallel momentum sources,
C            Do not use BV_VEC, PMOM_VEC arrays in this case, because they
C            may not have been initialized in subr. PLASMA_DERIV
C            for these options.
C            Use vsig_parp und val_parp instead.
C  25.04.07 update of tallies because of PI reactions revised
C  07.08.07 collision estimators vollstaendig fuer atom, mol und iion.
C           entries: atm, mol, ion voll synchronisiert.
C  28.8.07: esigpi(...,4) --> PL, esigpi(...,5)--> EL
c  oct.14:  some intermediate scoring of additional tally ADDV removed
c  06.08.15 arguments added to vecusr
c  24.08.15 comments and documention wrt. BGK collision treatment
cdr dec.15: tracklength estimators for heavy test particle post-collision energies
cdr         in PI processes added. For A, M, I incident test particles.
cdr dec.15: further corrections, lea --> leio, and other logical flags for turning on-off estimators

cdr nov.15: tracklength estimators for eapl,empl,eipl: species ipl resolved.
cdr apr.16: bug fix J.Lore re index in lgiel. This part of code is still unused,
cdr          so no effect on any result.  Few further comments corrected

cdr dec. 16: some more comments re sign convention for momentum sources
cdr Nov. 17: merging of entries for atoms, molecules, test ions, from
cdr          branch "code-combine" (p.b.), plus some naming conventions re-enforced
cdr          tbd: entry update_photons now own routine: update_phot. to be integrated still.
cdr Jan. 22: use full tensor: par, perp, diamagn. B field vectors wrt. cart. coord.
cdr          removal of eirene specific sign convention
cdr          in momentum source rates. See also: COLLIDE,
cdr          and interfacing routines.
cdr Mar- 22: remove unnecessary dimensions in LGX, PXX, etc.. pointer arrays
cdr          as cleanup prior to adding new dimensions for species rescaling

C
      SUBROUTINE EIRENE_UPDATE (XSTOR2,XSTORV2,IFLAG)
C
C ESTIMATORS ARE UPDATED FOR EACH TRACK TAKING T/VEL SEC.
C T (CM) IS STORED ON CLPD ARRAY FOR ONE OR MORE CELLS, THAT HAVE
C BEEN CROSSED WITHOUT COLLISION.

C
C  NCOU: NUMBER OF PIECES OF TRACK IN DIFFERENT CELLS SCORED IN THIS PRESENT CALL (BUT FIXED NRCELL)
C     I: INDIVIDUAL TRACK, I=1,NCOU
C  IRDO: TRACK IS IN (FINE) GEOMETRY CELL IRDO (=NRCELL+NUPC(I)*NR1P2+NBLCKA)
C  IRD:  ESTIMATORS ARE UPDATED IN (COARSE) SCORING CELL IRD (=NCLTAL(IRDO))
C
C  IFLAG:    Info on the previous event prior to this track/score.
C            To enable noise free (exact) cancellation of terms
C            CURRENTLY ONLY USED FOR PHOTON TALLIES

C  IFLAG=1:
C  IFLAG=2:
C  IFLAG=3:
C  IFLAG=4: CALLED FROM WITHIN STATIC LOOP (PATH LENGTH SET TO MFP), OR CALLED AT POINT OF COLLISION
C  IFLAG=5:

C  SPECIAL TREATMENT OF "BGK" COLLISIONS (= ELASTIC COLLISIONS WITH VIRTUAL BACKGROUND SPECIES)
C
C  A) NPBGK..(ITEST) : IF GT 0, THE CORRESPONDING PARTICLE (IATM, IMOL OR IION) IS A SO-CALLED "BGK" SPECIES
C                             IF, ADDITIONALLY, LBGKV = T, THEN ADDITIONAL BGK TALLIES ARE SCORED VIA A CALL TO UPTBGK
C  B) SIGBGK         : TOTAL RATE OF BGK TYPE COLLISIONS. INCIDENT TEST PARTICLE AND ITS ENERGY IS NOT LOST
C  C) NPBGKP (IPLS,1): =IREL, ELASTIC COLLISION CONTRIBUTIONS WITH
C                      VIRTUAL FIELD COLLISION PARTNERS IPLS: NPLS_FIX+1,NPLS.
C                      I.E., THOSE REACTIONS IREL
C                       ARE NOT INCLUDED IN SOURCE/SINK TALLIES
C                       FOR "REAL" BACKGROUND FIELD PARTICLES 1:NPLS_FIX.

C          IN CASE OF EAPL THIS IS IMPORTANT, IN ORDER NOT TO MIX ENERGY SOURCES FOR REAL BACKGROUND
C          IONS WITH ENERGY SOURCES FOR VIRTUAL BACKGROUND "IONS" (MISSING SPECIES INDEX)
C          BUT: CURRENTLY MISSING IN EAAT: CONTRIBUTIONS OF ENERGY EXCHANGE DUE TO BGK COLLISIONS
C          (BOTH SOURCE (DUE TO C) AND SINK (DUE TO B))


      USE EIRMOD_PRECISION
      USE EIRMOD_PARMMOD
      USE EIRMOD_COMUSR
      USE EIRMOD_CESTIM
      USE EIRMOD_CUPD
      USE EIRMOD_CGRID
      USE EIRMOD_CSPEZ
      USE EIRMOD_CGEOM
      USE EIRMOD_COMPRT
      USE EIRMOD_CSDVI
      USE EIRMOD_COMXS
      USE EIRMOD_CZT1
      USE EIRMOD_CCONA
      USE EIRMOD_CINIT
      USE EIRMOD_UPTBGK, ONLY: EIRENE_UPTBGK
      USE EIRMOD_UPTUSR

      IMPLICIT NONE
C
      REAL(DP), INTENT(IN OUT) :: XSTOR2(MSTOR1,MSTOR2,N2ND+N3RD),
     .                            XSTORV2(NSTORV,N2ND+N3RD)
      INTEGER, INTENT(IN) :: IFLAG
      REAL(DP) :: WTRSIG, DIST, WTR, WTRE0, WV, WTRV,
     .            DELE, PRAD, RMRATIO,
     .            V0_PARB(0:2), PMOM_0(0:2), P,
     .            BX(0:2), BY(0:2), BZ(0:2),
     .            BF, VION,
     .            ELEI, EHEAVY
      REAL(DP), EXTERNAL :: EIRENE_FEELEI1, EIRENE_FEHVEI1
      REAL(DP) :: VSIG_PARB(0:2,NPLS), VAL_PARB(0:2,NPLS),

cdr nomenclature has become increasingly illogical.
cdr better rename: vsig_parb --> pmom_pl
cdr                pmom_0    --> pmom_0,  is ok
cdr                val_parb  --> v_pl
cdr                v0_parb   --> v_0
cdr  tbd.
     .            VX(NPLS), VY(NPLS),
     .            VZ(NPLS),XC,YC,ZC
      INTEGER :: IRD,  I, IRDO,
     .           IPL, IAT, IA,
     .           IM,  IIO, IP, IML, II, NPBGK,
     .           IBGK, IPLV,
     .           KK, ICO
C SECONDARY SPECIES IDENTIFIERS
      INTEGER :: IAT1,IAT2,IML1,IML2,IIO1,IIO2,IPL1,IPL2,
     .           ISP1,ISP2,NSP1,NSP2
C EL PROCESSES
      INTEGER :: IXEL,IREL
C CX PROCESSES
      INTEGER :: IXCX,IRCX
C PH PROCESSES
      INTEGER :: IXPH,IRPH  ! for later use, photons
C PI PROCESSES
      INTEGER :: IXPI,IRPI
C EI PROCESSES
      INTEGER :: IXEI,IREI

      REAL(DP), EXTERNAL :: EIRENE_VDION
      REAL(DP), POINTER, SAVE :: PXX2(:,:), PXPL2(:,:), PXAT2(:,:),
     .                           PXML2(:,:), PXIO2(:,:)
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP THREADPRIVATE(PXX2, PXPL2, PXAT2, PXML2, PXIO2)
#endif
      EXTERNAL :: EIRENE_BFIELD, EIRENE_UPDPHOT, EIRENE_UPTCOP,
     .            EIRENE_VECUSR

C  TAKE CARE OF SCORING OF PHOTONS

      IF (ITYP.EQ.0) THEN
        CALL EIRENE_UPDPHOT(XSTOR2,XSTORV2,IFLAG)
        RETURN
      END IF

C
C  ESTIMATORS
C
C
      WV=WEIGHT/VEL
      NPBGK=NPBGKX
C
      IF ((NADVI.GT.0).AND.LADDV)
     .  CALL EIRENE_UPTUSR(XSTOR2,XSTORV2,WV,IFLAG)
      IF ((NCPVI.GT.0).AND.LCOPV)
     .  CALL EIRENE_UPTCOP(XSTOR2,XSTORV2,WV)
      IF ((NPBGK.GT.0).AND.LBGKV)
     .  CALL EIRENE_UPTBGK(XSTOR2,XSTORV2,WV,NPBGK)

      IF (IUPDTE == 2) RETURN

C
      DO 51 I=1,NCOU
        DIST=CLPD(I)
        WTR=WV*DIST
        WTRE0=WTR*E0
        WTRV=WTR*VEL*CNDYNX
        IRDO=NRCELL+NUPC(I)*NR1P2+NBLCKA
        IRD=NCLTAL(IRDO)

C  FOR STANDARD DEVIATION: INDICATE CELLS THAT HAVE BEEN MET BY THE PRESENT MC HISTORY
        IF (IMETCL(IRD) == 0) THEN
          NCLMT = NCLMT+1   ! nclmt is <= nrtal, necessarily.
                            ! Storage cannot overflow.
          ICLMT(NCLMT) = IRD
          IMETCL(IRD) = NCLMT
        END IF
C
C  PARTICLE, MOMENTUM AND ENERGY DENSITY ESTIMATORS
C
        IF (LEDENX) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
          EDENX(IRD)=EDENX(IRD)+WTRE0
        ENDIF
        IF (LPDENX) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
          PDENX(IRD)=PDENX(IRD)+WTR
        ENDIF
        IF (LEDENX.OR.LPDENX)
     .      LMETSP(NMETOFF+IXSPZ)=.TRUE.

        IF (LVXDENX) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
          VXDENX(IRD)=VXDENX(IRD)+WTRV*VELX
        ENDIF
        IF (LVYDENX) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
          VYDENX(IRD)=VYDENX(IRD)+WTRV*VELY
        ENDIF
        IF (LVZDENX) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
          VZDENX(IRD)=VZDENX(IRD)+WTRV*VELZ
        ENDIF
        IF (LVXDENX.OR.LVYDENX.OR.LVZDENX)
     .      LMETSP(NMETOFF+IXSPZ)=.TRUE.
C
C  ESTIMATORS FOR SOURCES AND SINKS
C  NEGATIVE SIGN MEANS: LOSS FOR PARTICLES
C  POSITIVE SIGN MEANS: GAIN FOR PARTICLES
C
        IF (LGVAC(IRDO,0)) GOTO 51
C
        if (ncou.gt.1) then
          XSTOR(:,:) = XSTOR2(:,:,I)
          XSTORV(:)  = XSTORV2(:,I)
        endif
C
C  PRE-COLLISION RATES, ASSUME: TEST PARTICLES (AND THEIR ENERGY) ARE LOST
C
        WTRSIG=WTR*(SIGTOT-SIGBGK)

        IF (LPXX) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
          PXX(IXSPZ,IRD)=PXX(IXSPZ,IRD)-WTRSIG
          IF (LSCX) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
            PXX2(1:NDXX,0:NDXX) => PXX(:,IRD)
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
            PXX2(IXSPZ,IXSPZ)=PXX2(IXSPZ,IXSPZ)-WTRSIG
            LMETSP2(1:NDXX,0:NDXX) => LMETSP(NDXXA:NDXXE)
            LMETSP2(IXSPZ,0) = .TRUE.
            LMETSP2(IXSPZ,IXSPZ) = .TRUE.
#else
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
            PXX(IXSPZ+IXSPZ*NDXX,IRD)=PXX(IXSPZ+IXSPZ*NDXX,IRD)-WTRSIG
            LMETSP(NDXXA+IXSPZ) = .TRUE.
            LMETSP(NDXXA+IXSPZ+IXSPZ*NDXX) = .TRUE.
#endif
          END IF
        ENDIF

        IF (LEXX) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
          EXX(IRD)=EXX(IRD)-WTRSIG*E0
        ENDIF
C
C..........................................................................
C
C  CHARGE EXCHANGE CONTRIBUTION
C
        IF (LGXCX(0,0).EQ.0) GOTO 43
C  DEFAULT TRACKLENGTH ESTIMATOR
        DO 44  IXCX=1,NXCXI
          IRCX=LGXCX(IXCX,0)
          IPLS=LGXCX(IXCX,1)

          IF (LGVAC(IRDO,IPLS)) CYCLE
          IF (.NOT.LOGPLS(IPLS,ISTRA)) LOGPLS(IPLS,ISTRA)=.TRUE.
C
          WTRSIG=WTR*SIGVCX(IRCX)
C
C  COLLISION ESTIMATOR IN SUBR. COLLIDE ?
C  COMPENSATE PRE-COLLISION RATES HERE
C
          IF (IESTCX(IRCX,1).NE.0) THEN

            IF (LPXX) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
              PXX(IXSPZ,IRD)=PXX(IXSPZ,IRD)+WTRSIG
              IF (LSCX) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
                PXX2(1:NDXX,0:NDXX) => PXX(:,IRD)
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXX2(IXSPZ,IXSPZ)=PXX2(IXSPZ,IXSPZ)+WTRSIG
                LMETSP2(1:NDXX,0:NDXX) => LMETSP(NDXXA:NDXXE)
                LMETSP2(IXSPZ,0) = .TRUE.
                LMETSP2(IXSPZ,IXSPZ) = .TRUE.
#else
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXX(IXSPZ+IXSPZ*NDXX,IRD)=
     .           PXX(IXSPZ+IXSPZ*NDXX,IRD)+WTRSIG
                LMETSP(NDXXA+IXSPZ) = .TRUE.
                LMETSP(NDXXA+IXSPZ+IXSPZ*NDXX) = .TRUE.
#endif
              END IF
            ENDIF
          ELSE
C
C  PRE-COLLISION RATES, BULK IONS
C
            IF (LPXPL) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
              PXPL(IPLS,IRD)=PXPL(IPLS,IRD)-WTRSIG
              IF (LSCX) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
                PXPL2(1:NPLS,0:NDXX) => PXPL(:,IRD)
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXPL2(IPLS,IXSPZ)=PXPL2(IPLS,IXSPZ)-WTRSIG
                LMETSP2(1:NPLS,0:NDXX) => LMETSP(NTS_PXPLA:NTS_PXPLE)
                LMETSP2(IPLS,0) = .TRUE.
                LMETSP2(IPLS,IXSPZ) = .TRUE.
#else
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXPL(IPLS+IXSPZ*NPLS,IRD)=
     .           PXPL(IPLS+IXSPZ*NPLS,IRD)-WTRSIG
                LMETSP(NTS_PXPLA+IPLS) = .TRUE.
                LMETSP(NTS_PXPLA+IPLS+IXSPZ*NPLS) = .TRUE.
#endif
              END IF
              LMETSP(NSPAMI+IPLS)=.TRUE.
            END IF
C
C  POST-COLLISION RATES, ALL SECONDARIES (TEST AND BULK PARTICLES)
C  FIRST SECONDARY: PREVIOUS BULK ION IPL
            IF (N1STX(IRCX,1).EQ.1) THEN
              IAT1=N1STX(IRCX,2)
              IF (.NOT.LOGATM(IAT1,ISTRA)) LOGATM(IAT1,ISTRA)=.TRUE.
              IF (LPXAT) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXAT(IAT1,IRD)= PXAT(IAT1,IRD)+WTRSIG
                IF (LSCX) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
                  PXAT2(1:NATM,0:NDXX) => PXAT(:,IRD)
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXAT2(IAT1,IXSPZ)=PXAT2(IAT1,IXSPZ)+WTRSIG
                  LMETSP2(1:NATM,0:NDXX) => LMETSP(NTS_PXATA:NTS_PXATE)
                  LMETSP2(IAT1,IXSPZ) = .TRUE.
                  LMETSP2(IAT1,0) = .TRUE.
#else
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXAT(IAT1+IXSPZ*NATM,IRD)=
     .             PXAT(IAT1+IXSPZ*NATM,IRD)+WTRSIG
                  LMETSP(NTS_PXATA+IAT1) = .TRUE.
                  LMETSP(NTS_PXATA+IAT1+IXSPZ*NATM) = .TRUE.
#endif
                END IF
                LMETSP(NSPH+IAT1)=.TRUE.
              END IF
            ELSEIF (N1STX(IRCX,1).EQ.2) THEN
              IML1=N1STX(IRCX,2)
              IF (.NOT.LOGMOL(IML1,ISTRA)) LOGMOL(IML1,ISTRA)=.TRUE.
              IF (LPXML) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXML(IML1,IRD)= PXML(IML1,IRD)+WTRSIG
                IF (LSCX) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
                  PXML2(1:NMOL,0:NDXX) => PXML(:,IRD)
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXML2(IML1,IXSPZ)=PXML2(IML1,IXSPZ)+WTRSIG
                  LMETSP2(1:NMOL,0:NDXX) => LMETSP(NTS_PXMLA:NTS_PXMLE)
                  LMETSP2(IML1,0) = .TRUE.
                  LMETSP2(IML1,IXSPZ) = .TRUE.
#else
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXML(IML1+IXSPZ*NMOL,IRD)=
     .             PXML(IML1+IXSPZ*NMOL,IRD)+WTRSIG
                  LMETSP(NTS_PXMLA+IML1) = .TRUE.
                  LMETSP(NTS_PXMLA+IML1+IXSPZ*NMOL) = .TRUE.
#endif
                END IF
                LMETSP(NSPA+IML1)=.TRUE.
              END IF
            ELSEIF (N1STX(IRCX,1).EQ.3) THEN
              IIO1=N1STX(IRCX,2)
              IF (.NOT.LOGION(IIO1,ISTRA)) LOGION(IIO1,ISTRA)=.TRUE.
              IF (LPXIO) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXIO(IIO1,IRD)= PXIO(IIO1,IRD)+WTRSIG
                IF (LSCX) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
                  PXIO2(1:NION,0:NDXX) => PXIO(:,IRD)
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXIO2(IIO1,IXSPZ)=PXIO2(IIO1,IXSPZ)+WTRSIG
                  LMETSP2(1:NION,0:NDXX) => LMETSP(NTS_PXIOA:NTS_PXIOE)
                  LMETSP2(IIO1,0) = .TRUE.
                  LMETSP2(IIO1,IXSPZ) = .TRUE.
#else
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXIO(IIO1+IXSPZ*NION,IRD)=
     .             PXIO(IIO1+IXSPZ*NION,IRD)+WTRSIG
                  LMETSP(NTS_PXIOA+IIO1) = .TRUE.
                  LMETSP(NTS_PXIOA+IIO1+IXSPZ*NION) = .TRUE.
#endif
                END IF
                LMETSP(NSPAM+IIO1)=.TRUE.
              END IF
            ELSEIF (N1STX(IRCX,1).EQ.4) THEN
              IPL1=N1STX(IRCX,2)
              IF (.NOT.LOGPLS(IPL1,ISTRA)) LOGPLS(IPL1,ISTRA)=.TRUE.
              IF (LPXPL) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXPL(IPL1,IRD)= PXPL(IPL1,IRD)+WTRSIG
                IF (LSCX) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
                  PXPL2(1:NPLS,0:NDXX) => PXPL(:,IRD)
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXPL2(IPL1,IXSPZ)=PXPL2(IPL1,IXSPZ)+WTRSIG
                  LMETSP2(1:NPLS,0:NDXX) => LMETSP(NTS_PXPLA:NTS_PXPLE)
                  LMETSP2(IPL1,0) = .TRUE.
                  LMETSP2(IPL1,IXSPZ) = .TRUE.
#else
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXPL(IPL1+IXSPZ*NPLS,IRD)=
     .             PXPL(IPL1+IXSPZ*NPLS,IRD)+WTRSIG
                  LMETSP(NTS_PXPLA+IPL1) = .TRUE.
                  LMETSP(NTS_PXPLA+IPL1+IXSPZ*NPLS) = .TRUE.
#endif
                END IF
                LMETSP(NSPAMI+IPL1)=.TRUE.
              END IF
            ENDIF
C  SECOND SECONDARY: PREVIOUS TEST PARTICLE IXSPZ
            IF (N2NDX(IRCX,1).EQ.1) THEN
              IAT2=N2NDX(IRCX,2)
              IF (.NOT.LOGATM(IAT2,ISTRA)) LOGATM(IAT2,ISTRA)=.TRUE.
              IF (LPXAT) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXAT(IAT2,IRD)= PXAT(IAT2,IRD)+WTRSIG
                IF (LSCX) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
                  PXAT2(1:NATM,0:NDXX) => PXAT(:,IRD)
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXAT2(IAT2,IXSPZ)=PXAT2(IAT2,IXSPZ)+WTRSIG
                  LMETSP2(1:NATM,0:NDXX) => LMETSP(NTS_PXATA:NTS_PXATE)
                  LMETSP2(IAT2,0) = .TRUE.
                  LMETSP2(IAT2,IXSPZ) = .TRUE.
#else
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXAT(IAT2+IXSPZ*NATM,IRD)=
     .             PXAT(IAT2+IXSPZ*NATM,IRD)+WTRSIG
                  LMETSP(NTS_PXATA+IAT2) = .TRUE.
                  LMETSP(NTS_PXATA+IAT2+IXSPZ*NATM) = .TRUE.
#endif
                END IF
                LMETSP(NSPH+IAT2)=.TRUE.
              END IF
            ELSEIF (N2NDX(IRCX,1).EQ.2) THEN
              IML2=N2NDX(IRCX,2)
              IF (.NOT.LOGMOL(IML2,ISTRA)) LOGMOL(IML2,ISTRA)=.TRUE.
              IF (LPXML) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXML(IML2,IRD)= PXML(IML2,IRD)+WTRSIG
                IF (LSCX) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
                  PXML2(1:NMOL,0:NDXX) => PXML(:,IRD)
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXML2(IML2,IXSPZ)=PXML2(IML2,IXSPZ)+WTRSIG
                  LMETSP2(1:NMOL,0:NDXX) => LMETSP(NTS_PXMLA:NTS_PXMLE)
                  LMETSP2(IML2,0) = .TRUE.
                  LMETSP2(IML2,IXSPZ) = .TRUE.
#else
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXML(IML2+IXSPZ*NMOL,IRD)=
     .             PXML(IML2+IXSPZ*NMOL,IRD)+WTRSIG
                  LMETSP(NTS_PXMLA+IML2) = .TRUE.
                  LMETSP(NTS_PXMLA+IML2+IXSPZ*NMOL) = .TRUE.
#endif
                END IF
                LMETSP(NSPA+IML2)=.TRUE.
              END IF
            ELSEIF (N2NDX(IRCX,1).EQ.3) THEN
              IIO2=N2NDX(IRCX,2)
              IF (.NOT.LOGION(IIO2,ISTRA)) LOGION(IIO2,ISTRA)=.TRUE.
              IF (LPXIO) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXIO(IIO2,IRD)= PXIO(IIO2,IRD)+WTRSIG
                IF (LSCX) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
                  PXIO2(1:NION,0:NDXX) => PXIO(:,IRD)
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXIO2(IIO2,IXSPZ)=PXIO2(IIO2,IXSPZ)+WTRSIG
                  LMETSP2(1:NION,0:NDXX) => LMETSP(NTS_PXIOA:NTS_PXIOE)
                  LMETSP2(IIO2,0) = .TRUE.
                  LMETSP2(IIO2,IXSPZ) = .TRUE.
#else
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXIO(IIO2+IXSPZ*NION,IRD)=
     .             PXIO(IIO2+IXSPZ*NION,IRD)+WTRSIG
                  LMETSP(NTS_PXIOA+IIO2) = .TRUE.
                  LMETSP(NTS_PXIOA+IIO2+IXSPZ*NION) = .TRUE.
#endif
                END IF
                LMETSP(NSPAM+IIO2)=.TRUE.
              END IF
            ELSEIF (N2NDX(IRCX,1).EQ.4) THEN
              IPL2=N2NDX(IRCX,2)
              IF (.NOT.LOGPLS(IPL2,ISTRA)) LOGPLS(IPL2,ISTRA)=.TRUE.
              IF (LPXPL) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXPL(IPL2,IRD)= PXPL(IPL2,IRD)+WTRSIG
                IF (LSCX) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
                  PXPL2(1:NPLS,0:NDXX) => PXPL(:,IRD)
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXPL2(IPL2,IXSPZ)=PXPL2(IPL2,IXSPZ)+WTRSIG
                  LMETSP2(1:NPLS,0:NDXX) => LMETSP(NTS_PXPLA:NTS_PXPLE)
                  LMETSP2(IPL2,0) = .TRUE.
                  LMETSP2(IPL2,IXSPZ) = .TRUE.
#else
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXPL(IPL2+IXSPZ*NPLS,IRD)=
     .             PXPL(IPL2+IXSPZ*NPLS,IRD)+WTRSIG
                  LMETSP(NTS_PXPLA+IPL2) = .TRUE.
                  LMETSP(NTS_PXPLA+IPL2+IXSPZ*NPLS) = .TRUE.
#endif
                END IF
                LMETSP(NSPAMI+IPL2)=.TRUE.
              END IF
            ENDIF
          ENDIF
C
C  COLLISION ESTIMATOR IN SUBR. COLLIDE ?
C  COMPENSATE PRE-COLLISION RATES HERE
C
          IF (LEX) THEN
            IF (IESTCX(IRCX,3).NE.0) THEN
              IF (LEXX) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                EXX(IRD) = EXX(IRD) + WTRSIG*E0
              ENDIF
            ELSE
C
C  PRE-COLLISION RATES, BULK IONS
C
              IF (LEXPL) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                EXPL(IPLS,IRD) = EXPL(IPLS,IRD) - WTRSIG*ESIGCX(IRCX,1)
                LMETSP(NSPAMI+IPLS)=.TRUE.
              END IF
C
C  POST-COLLISION RATES, ALL SECONDARIES (TEST AND BULK PARTICLES)
C  FIRST SECONDARY: PREVIOUS BULK ION IPL
              IF (N1STX(IRCX,1).EQ.1) THEN
                IAT1=N1STX(IRCX,2)
                IF (.NOT.LOGATM(IAT1,ISTRA)) LOGATM(IAT1,ISTRA)=.TRUE.
                IF (LEXAT) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  EXAT(IRD) = EXAT(IRD) + WTRSIG*ESIGCX(IRCX,1)
                ENDIF
              ELSEIF (N1STX(IRCX,1).EQ.2) THEN
                IML1=N1STX(IRCX,2)
                IF (.NOT.LOGMOL(IML1,ISTRA)) LOGMOL(IML1,ISTRA)=.TRUE.
                IF (LEXML) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  EXML(IRD) = EXML(IRD) + WTRSIG*ESIGCX(IRCX,1)
                ENDIF
              ELSEIF (N1STX(IRCX,1).EQ.3) THEN
                IIO1=N1STX(IRCX,2)
                IF (.NOT.LOGION(IIO1,ISTRA)) LOGION(IIO1,ISTRA)=.TRUE.
                IF (LEXIO) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  EXIO(IRD) = EXIO(IRD) + WTRSIG*ESIGCX(IRCX,1)
                ENDIF
              ELSEIF (N1STX(IRCX,1).EQ.4) THEN
                IPL1=N1STX(IRCX,2)
                IF (.NOT.LOGPLS(IPL1,ISTRA)) LOGPLS(IPL1,ISTRA)=.TRUE.
                IF (LEXPL) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  EXPL(IPL1,IRD) = EXPL(IPL1,IRD)+ WTRSIG*ESIGCX(IRCX,1)
                  LMETSP(NSPAMI+IPL1) = .TRUE.
                END IF
              ENDIF
C  SECOND SECONDARY: PREVIOUS TEST PARTICLE IXSPZ
              IF (N2NDX(IRCX,1).EQ.1) THEN
                IAT2=N2NDX(IRCX,2)
                IF (.NOT.LOGATM(IAT2,ISTRA)) LOGATM(IAT2,ISTRA)=.TRUE.
                IF (LEXAT) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  EXAT(IRD) = EXAT(IRD) + WTRSIG*E0
                ENDIF
              ELSEIF (N2NDX(IRCX,1).EQ.2) THEN
                IML2=N2NDX(IRCX,2)
                IF (.NOT.LOGMOL(IML2,ISTRA)) LOGMOL(IML2,ISTRA)=.TRUE.
                IF (LEXML) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  EXML(IRD) = EXML(IRD) + WTRSIG*E0
                ENDIF
              ELSEIF (N2NDX(IRCX,1).EQ.3) THEN
                IIO2=N2NDX(IRCX,2)
                IF (.NOT.LOGION(IIO2,ISTRA)) LOGION(IIO2,ISTRA)=.TRUE.
                IF (LEXIO) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  EXIO(IRD) = EXIO(IRD) + WTRSIG*E0
                ENDIF
              ELSEIF (N2NDX(IRCX,1).EQ.4) THEN
                IPL2=N2NDX(IRCX,2)
                IF (.NOT.LOGPLS(IPL2,ISTRA)) LOGPLS(IPL2,ISTRA)=.TRUE.
                IF (LEXPL) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  EXPL(IPL2,IRD) = EXPL(IPL2,IRD) + WTRSIG*E0
                  LMETSP(NSPAMI+IPL2) = .TRUE.
                END IF
              ENDIF
            ENDIF
          ENDIF
C
   44   CONTINUE
   43   CONTINUE
C
C  ELASTIC NEUTRAL BULK ION COLLISION CONTRIBUTION
C
        IF (LGXEL(0,0).EQ.0) GOTO 60
C  DEFAULT TRACKLENGTH ESTIMATOR
        DO 61  IXEL=1,NXELI
          IREL=LGXEL(IXEL,0)
          IPLS=LGXEL(IXEL,1)
C  DO NOT UPDATE BGK SOURCE RATE TALLIES HERE
          IBGK=NPBGKP(IPLS,1)
C  ELASTIC REACTION IXEL, BETWEEN SPECIES IXSPZ/IPLS:
C  IPLS IS A BGK VIRTUAL BACKGROUND SPECIES.
C  CONTRIBUTIONS TO PXX, PXPL ARE IDENTICALLY ZERO
C  EXX AND EXPL SHOULD NOT BE UPDATED HERE, BECAUSE THEY ARE SUMMED OVER SPECIES.
          IF (IBGK.NE.0) GOTO 61

          IF (LGVAC(IRDO,IPLS)) CYCLE

          IF (.NOT.LOGPLS(IPLS,ISTRA)) LOGPLS(IPLS,ISTRA)=.TRUE.
C
          WTRSIG=WTR*SIGVEL(IREL)
C
C  COLLISION ESTIMATOR IN SUBR. COLLIDE ?
C  COMPENSATE PRE-COLLISION RATES HERE
C
          IF (IESTEL(IREL,1).NE.0) THEN
            IF (LPXX) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
              PXX(IXSPZ,IRD)=PXX(IXSPZ,IRD)+WTRSIG
              IF (LSCX) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
                PXX2(1:NDXX,0:NDXX) => PXX(:,IRD)
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXX2(IXSPZ,IXSPZ)=PXX2(IXSPZ,IXSPZ)+WTRSIG
                LMETSP2(1:NDXX,0:NDXX) => LMETSP(NDXXA:NDXXE)
                LMETSP2(IXSPZ,0) = .TRUE.
                LMETSP2(IXSPZ,IXSPZ) = .TRUE.
#else
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXX(IXSPZ+IXSPZ*NDXX,IRD)=
     .           PXX(IXSPZ+IXSPZ*NDXX,IRD)+WTRSIG
                LMETSP(NDXXA+IXSPZ) = .TRUE.
                LMETSP(NDXXA+IXSPZ+IXSPZ*NDXX) = .TRUE.
#endif
              END IF
            ENDIF
          ELSE
C  UPDATE TRACKLENGTH ESTIMATOR
C           IF (LPXPL) THEN
C             PXPL(IPLS,IRD)=PXPL(IPLS,IRD)-WTRSIG
C             PXPL(IPLS,IRD)=PXPL(IPLS,IRD)+WTRSIG
C             IF (LSCX) THEN
C               IAD = EIRENE_INDIRECT_ADDRESS(IPLS,IXSPZ,NPLS)
C               PXPL(IAD,IRD)=PXPL(IAD,IRD)-WTRSIG
C               PXPL(IAD,IRD)=PXPL(IAD,IRD)+WTRSIG
C             END IF
C             LMETSP(NSPAMI+IPLS)=.TRUE.
C           END IF
            IF (LPXX) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
              PXX(IXSPZ,IRD)=PXX(IXSPZ,IRD)+WTRSIG
              IF (LSCX) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
                PXX2(1:NDXX,0:NDXX) => PXX(:,IRD)
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXX2(IXSPZ,IXSPZ)=PXX2(IXSPZ,IXSPZ)+WTRSIG
                LMETSP2(1:NDXX,0:NDXX) => LMETSP(NDXXA:NDXXE)
                LMETSP2(IXSPZ,0) = .TRUE.
                LMETSP2(IXSPZ,IXSPZ) = .TRUE.
#else
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXX(IXSPZ+IXSPZ*NDXX,IRD)=
     .           PXX(IXSPZ+IXSPZ*NDXX,IRD)+WTRSIG
                LMETSP(NDXXA+IXSPZ) = .TRUE.
                LMETSP(NDXXA+IXSPZ+IXSPZ*NDXX) = .TRUE.
#endif
              END IF
              LMETSP(NMETOFF+IXSPZ)=.TRUE.
            END IF
          ENDIF
C
C  PARTICLE BALANCE ESTIMATORS DONE.
C  NOW DEAL WITH ENERGY BALANCE ESTIMATORS
C  (STILL: EL PROCESSES, STILL: BGK EXCLUDED)
C
          IF (LEX) THEN
            IF (IESTEL(IREL,3).NE.0) THEN

C  COLLISION ESTIMATOR IN SUBR. COLLIDE ?
C  COMPENSATE SUBTRACTED PRE-COLLISION RATES HERE
              IF (LEXX) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                EXX(IRD)=EXX(IRD)+WTRSIG*E0
              ENDIF
            ELSE
C
C  DEFAULT TRACKLENGTH ESTIMATOR ("PERFECT IDENTITY EXCHANGE" APPROXIMATION)
C     THIS APPROXIMATION CORRESPONDS TO VELOCITY-INDEPENDENT COLLISION RATES,
C     SUCH AS E.G. THOSE USED FOR BGK APPROXIMATIONS TO NEUTRAL-NEUTRAL COLLISIONS
C  AVERAGE ENERGY OF POST-COLLISION PARTICLE IS THAT OF PRE-COLLISION BULK
C
C  PRE-COLLISION RATES, BULK IONS
C
              IF (LEXPL) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                EXPL(IPLS,IRD)=EXPL(IPLS,IRD)-WTRSIG*ESIGEL(IREL,1)
                LMETSP(NSPAMI+IPLS)=.TRUE.
              END IF
C
C  FIRST SECONDARY: = INCIDENT ION. REMAINS SAME PARTICLE BY DEFAULT
              IF (LEXPL) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                EXPL(IPLS,IRD)=EXPL(IPLS,IRD)+WTRSIG*E0
                LMETSP(NSPAMI+IPLS)=.TRUE.
              END IF
C  SECOND SECONDARY: = INCIDENT TEST PARTICLE IXSPZ REMAINS SAME PARTICLE BY DEFAULT
              IF (LEXX) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                EXX(IRD)=EXX(IRD)+WTRSIG*ESIGEL(IREL,1)
              ENDIF
            ENDIF
          ENDIF
C
   61   CONTINUE
   60   CONTINUE
C
C.............................................................
C  ELECTRON IMPACT (EI) COLLISION CONTRIBUTION: EL + IXSPZ --> ....
C.............................................................
C
        IF (LGXEI(0).EQ.0) GOTO 57
C
        DO 55 IXEI=1,NXEII
          IREI=LGXEI(IXEI)
          IF (SIGVEI(IREI).LE.0.D0) GOTO 55
C
          WTRSIG=WTR*SIGVEI(IREI)
C
C  EI PROCESS NO. IREI:
C
C  COLLISION ESTIMATOR FOR PARTICLE BALANCE IN SUBR. COLLIDE ?
C  COMPENSATE PRE-COLLISION RATES HERE
C
          IF (IESTEI(IREI,1).NE.0) THEN
            IF (LPXX) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
              PXX(IXSPZ,IRD)=PXX(IXSPZ,IRD)+WTRSIG
              IF (LSCX) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
                PXX2(1:NDXX,0:NDXX) => PXX(:,IRD)
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXX2(IXSPZ,IXSPZ)=PXX2(IXSPZ,IXSPZ)+WTRSIG
                LMETSP2(1:NDXX,0:NDXX) => LMETSP(NDXXA:NDXXE)
                LMETSP2(IXSPZ,0) = .TRUE.
                LMETSP2(IXSPZ,IXSPZ) = .TRUE.
#else
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXX(IXSPZ+IXSPZ*NDXX,IRD)=
     .           PXX(IXSPZ+IXSPZ*NDXX,IRD)+WTRSIG
                LMETSP(NDXXA+IXSPZ) = .TRUE.
                LMETSP(NDXXA+IXSPZ+IXSPZ*NDXX) = .TRUE.
#endif
              END IF
            ENDIF
cdr  Now: pxx, pxat,pxml,pxio and pxpl to be done in subr. COLLIDE

          ELSE
C
C  TRACKLENGTH ESTIMATOR FOR PARTICLE BALANCE
C
C  ELECTRONS: DO NOT SEPARATE PRE- AND POST-COLLISION. UPDATE NET RATES
C
            IF (LPXEL) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
              PXEL(IRD)=PXEL(IRD)+WTRSIG*PELEI(IREI)
            ENDIF
C
C  POST-COLLISION CONTRIBUTIONS
            DO IA=1,IPATEI(IREI,0)
              IAT=IPATEI(IREI,IA)
              IF (.NOT.LOGATM(IAT,ISTRA)) LOGATM(IAT,ISTRA)=.TRUE.
              IF (LPXAT) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXAT(IAT,IRD)=PXAT(IAT,IRD)+PATEI(IREI,IAT)*WTRSIG
                IF (LSCX) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
                  PXAT2(1:NATM,0:NDXX) => PXAT(:,IRD)
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXAT2(IAT,IXSPZ)=PXAT2(IAT,IXSPZ)+
     .                             PATEI(IREI,IAT)*WTRSIG
                  LMETSP2(1:NATM,0:NDXX) => LMETSP(NTS_PXATA:NTS_PXATE)
                  LMETSP2(IAT,0) = .TRUE.
                  LMETSP2(IAT,IXSPZ) = .TRUE.
#else
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXAT(IAT+IXSPZ*NATM,IRD)=
     .             PXAT(IAT+IXSPZ*NATM,IRD)+PATEI(IREI,IAT)*WTRSIG
                  LMETSP(NTS_PXATA+IAT) = .TRUE.
                  LMETSP(NTS_PXATA+IAT+IXSPZ*NATM) = .TRUE.
#endif
                END IF
                LMETSP(NSPH+IAT)=.TRUE.
              END IF
            END DO

            DO IM=1,IPMLEI(IREI,0)
              IML=IPMLEI(IREI,IM)
              IF (.NOT.LOGMOL(IML,ISTRA)) LOGMOL(IML,ISTRA)=.TRUE.
              IF (LPXML) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXML(IML,IRD)=PXML(IML,IRD)+PMLEI(IREI,IML)*WTRSIG
                IF (LSCX) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
                  PXML2(1:NMOL,0:NDXX) => PXML(:,IRD)
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXML2(IML,IXSPZ)=PXML2(IML,IXSPZ)+
     .                             PMLEI(IREI,IML)*WTRSIG
                  LMETSP2(1:NMOL,0:NDXX) => LMETSP(NTS_PXMLA:NTS_PXMLE)
                  LMETSP2(IML,0) = .TRUE.
                  LMETSP2(IML,IXSPZ) = .TRUE.
#else
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXML(IML+IXSPZ*NMOL,IRD)=
     .             PXML(IML+IXSPZ*NMOL,IRD)+PMLEI(IREI,IML)*WTRSIG
                  LMETSP(NTS_PXMLA+IML) = .TRUE.
                  LMETSP(NTS_PXMLA+IML+IXSPZ*NMOL) = .TRUE.
#endif
                END IF
                LMETSP(NSPA+IML)=.TRUE.
              END IF
            END DO

            DO II=1,IPIOEI(IREI,0)
              IIO=IPIOEI(IREI,II)
              IF (.NOT.LOGION(IIO,ISTRA)) LOGION(IIO,ISTRA)=.TRUE.
              IF (LPXIO) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXIO(IIO,IRD)=PXIO(IIO,IRD)+PIOEI(IREI,IIO)*WTRSIG
                IF (LSCX) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
                  PXIO2(1:NION,0:NDXX) => PXIO(:,IRD)
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXIO2(IIO,IXSPZ)=PXIO2(IIO,IXSPZ)+
     .                             PIOEI(IREI,IIO)*WTRSIG
                  LMETSP2(1:NION,0:NDXX) => LMETSP(NTS_PXIOA:NTS_PXIOE)
                  LMETSP2(IIO,0) = .TRUE.
                  LMETSP2(IIO,IXSPZ) = .TRUE.
#else
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXIO(IIO+IXSPZ*NION,IRD)=
     .             PXIO(IIO+IXSPZ*NION,IRD)+PIOEI(IREI,IIO)*WTRSIG
                  LMETSP(NTS_PXIOA+IIO) = .TRUE.
                  LMETSP(NTS_PXIOA+IIO+IXSPZ*NION) = .TRUE.
#endif
                END IF
                LMETSP(NSPAM+IIO)=.TRUE.
              END IF
            END DO

            DO IP=1,IPPLEI(IREI,0)
              IPL=IPPLEI(IREI,IP)
              IF (.NOT.LOGPLS(IPL,ISTRA)) LOGPLS(IPL,ISTRA)=.TRUE.
              IF (LPXPL) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXPL(IPL,IRD)=PXPL(IPL,IRD)+PPLEI(IREI,IPL)*WTRSIG
                IF (LSCX) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
                  PXPL2(1:NPLS,0:NDXX) => PXPL(:,IRD)
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXPL2(IPL,IXSPZ)=PXPL2(IPL,IXSPZ)+
     .                             PPLEI(IREI,IPL)*WTRSIG
                  LMETSP2(1:NPLS,0:NDXX) => LMETSP(NTS_PXPLA:NTS_PXPLE)
                  LMETSP2(IPL,0) = .TRUE.
                  LMETSP2(IPL,IXSPZ) = .TRUE.
#else
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXPL(IPL+IXSPZ*NPLS,IRD)=
     .             PXPL(IPL+IXSPZ*NPLS,IRD)+PPLEI(IREI,IPL)*WTRSIG
                  LMETSP(NTS_PXPLA+IPL) = .TRUE.
                  LMETSP(NTS_PXPLA+IPL+IXSPZ*NPLS) = .TRUE.
#endif
                END IF
                LMETSP(NSPAMI+IPL)=.TRUE.
              END IF
            END DO

          ENDIF
C
C  PARTICLE BALANCE ESTIMATORS DONE.
C  NOW DEAL WITH ENERGY BALANCE ESTIMATORS
C  (STILL: EI PROCESSES)
C
          IF (IESTEI(IREI,3).EQ.0) THEN
            IF (LEXEL) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
              EXEL(IRD)=EXEL(IRD)+WTRSIG*ESIGEI(IREI,5)
            ENDIF
            IF (LRXEL) THEN
              KK=NELREI(IREI)
              IF (KK.GT.0) THEN
                DELE=DELPOT(KK)
              ELSE
                DELE=0.0_DP
              ENDIF
              IF (DELE.EQ.0.0_DP) THEN
                IF (ITYP.EQ.1) DELE=-EION(IXSPZ)
              END IF
              IF (NSTORDR >= NRAD) THEN
                ELEI = EELEI1(IREI,IRDO)
                EHEAVY = EHVEI1(IREI,IRDO)
              ELSE
                ELEI = EIRENE_FEELEI1(IREI,IRDO)
                EHEAVY = EIRENE_FEHVEI1(IREI,IRDO)
              END IF
              PRAD=ELEI+EHEAVY-DELE
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
              RXEL(IXSPZ,IRD)=RXEL(IXSPZ,IRD)+WTRSIG*PRAD
            ENDIF
          ENDIF

          IF (LEX) THEN
            IF (IESTEI(IREI,3).NE.0) THEN
C
C  COLLISION ESTIMATOR
C  COMPENSATE PRE-COLLISION CONTRIBUTION
C
              IF (LEXX) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                EXX(IRD)=EXX(IRD)+WTRSIG*E0
              ENDIF
cdr  Now: exx, exat,exml,exio and expl to be done in subr. COLLIDE
C
            ELSE
C  TRACKLENGH ESTIMATOR: HEAVY (AND BULK) PARTICLE ENERGY LOSS/GAIN RATES
C
              IF (LEXAT) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                EXAT(IRD)=EXAT(IRD)+WTRSIG*ESIGEI(IREI,1)
              ENDIF
              IF (LEXML) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                EXML(IRD)=EXML(IRD)+WTRSIG*ESIGEI(IREI,2)
              ENDIF
              IF (LEXIO) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                EXIO(IRD)=EXIO(IRD)+WTRSIG*ESIGEI(IREI,3)
              ENDIF
              IF (LEXPL) THEN
                DO IP=1,IPPLEI(IREI,0)
                  IPL=IPPLEI(IREI,IP)
                  IF (.NOT.LOGPLS(IPL,ISTRA)) LOGPLS(IPL,ISTRA)=.TRUE.
cdr  This part appeared in code probably during some emc3 related extensions (2016?)
cdr  This is incorrect. esigei is sum over post collision bulk ipl species.
cdr  It only happens to be correct if all post-collision bulk species are the same (ipl),
cdr  because then esigei is the total for this species.
cdr  Tbd.: Must be fragmented into individual ipl contributions
cdr  Therefore: EI processes with more than one (different) post-collision bulk: disabled.
cdr             same for PI processes.
cdr  Example: dissociative ionisation of DT+ molecular ion cannot be handled any more.
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  EXPL(IPL,IRD)=EXPL(IPL,IRD)+WTRSIG*ESIGEI(IREI,4)
                  LMETSP(NSPAMI+IPL)=.TRUE.
                END DO
              END IF
C
            ENDIF
          ENDIF
   55   CONTINUE

   57   CONTINUE
C
C........................................................
C  PLASMA ION IMPACT (PI) COLLISION CONTRIBUTION: IPLS + IXSPZ --> ......
C........................................................
C
        IF (LGXPI(0,0).EQ.0) GOTO 59

        DO 58  IXPI=1,NXPII
          IRPI=LGXPI(IXPI,0)
          IPLS=LGXPI(IXPI,1)
          IF (LGVAC(IRDO,IPLS)) CYCLE

          IF (.NOT.LOGPLS(IPLS,ISTRA)) LOGPLS(IPLS,ISTRA)=.TRUE.

          WTRSIG=WTR*SIGVPI(IRPI)
C
C  COLLISION ESTIMATOR IN SUBR. COLLIDE ?
C  COMPENSATE PRE-COLLISION RATES HERE
C
          IF (IESTPI(IRPI,1).NE.0) THEN
            IF (LPXX) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
              PXX(IXSPZ,IRD)=PXX(IXSPZ,IRD)+WTRSIG
              IF (LSCX) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
                PXX2(1:NDXX,0:NDXX) => PXX(:,IRD)
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXX2(IXSPZ,IXSPZ)=PXX2(IXSPZ,IXSPZ)+WTRSIG
                LMETSP2(1:NDXX,0:NDXX) => LMETSP(NDXXA:NDXXE)
                LMETSP2(IXSPZ,0) = .TRUE.
                LMETSP2(IXSPZ,IXSPZ) = .TRUE.
#else
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXX(IXSPZ+IXSPZ*NDXX,IRD)=
     .           PXX(IXSPZ+IXSPZ*NDXX,IRD)+WTRSIG
                LMETSP(NDXXA+IXSPZ) = .TRUE.
                LMETSP(NDXXA+IXSPZ+IXSPZ*NDXX) = .TRUE.
#endif
              ENDIF
            ENDIF
          ELSE
C
C  TRACKLENGTH ESTIMATOR FOR PARTICLE BALANCE
C
C
C  PRE-COLLISION BULK ION CONTRIBUTION, ASSUME: INCIDENT ION IS LOST
C
            IF (LPXPL) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
              PXPL(IPLS,IRD)=PXPL(IPLS,IRD)-WTRSIG
              IF (LSCX) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
                PXPL2(1:NPLS,0:NDXX) => PXPL(:,IRD)
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXPL2(IPLS,IXSPZ)=PXPL2(IPLS,IXSPZ)-WTRSIG
                LMETSP2(1:NPLS,0:NDXX) => LMETSP(NTS_PXPLA:NTS_PXPLE)
                LMETSP2(IPLS,0) = .TRUE.
                LMETSP2(IPLS,IXSPZ) = .TRUE.
#else
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXPL(IPLS+IXSPZ*NPLS,IRD)=
     .           PXPL(IPLS+IXSPZ*NPLS,IRD)-WTRSIG
                LMETSP(NTS_PXPLA+IPLS) = .TRUE.
                LMETSP(NTS_PXPLA+IPLS+IXSPZ*NPLS) = .TRUE.
#endif
              ENDIF
              LMETSP(NSPAMI+IPLS)=.TRUE.
            END IF
C
C  ELECTRONS: HERE: ONLY POST-COLLISION CONTRIBUTIONS
C
            IF (LPXEL) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
              PXEL(IRD)=PXEL(IRD)+WTRSIG*PELPI(IRPI)
            ENDIF
C
            DO IA=1,IPATPI(IRPI,0)
              IAT=IPATPI(IRPI,IA)
              IF (.NOT.LOGATM(IAT,ISTRA)) LOGATM(IAT,ISTRA)=.TRUE.
              IF (LPXAT) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXAT(IAT,IRD)= PXAT(IAT,IRD)+WTRSIG*PATPI(IRPI,IAT)
                IF (LSCX) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
                  PXAT2(1:NATM,0:NDXX) => PXAT(:,IRD)
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXAT2(IAT,IXSPZ)=PXAT2(IAT,IXSPZ)+
     .                             WTRSIG*PATPI(IRPI,IAT)
                  LMETSP2(1:NATM,0:NDXX) => LMETSP(NTS_PXATA:NTS_PXATE)
                  LMETSP2(IAT,0) = .TRUE.
                  LMETSP2(IAT,IXSPZ) = .TRUE.
#else
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXAT(IAT+IXSPZ*NATM,IRD)=
     .             PXAT(IAT+IXSPZ*NATM,IRD)+WTRSIG*PATPI(IRPI,IAT)
                  LMETSP(NTS_PXATA+IAT) = .TRUE.
                  LMETSP(NTS_PXATA+IAT+IXSPZ*NATM) = .TRUE.
#endif
                ENDIF
                LMETSP(NSPH+IAT)=.TRUE.
              END IF
            ENDDO
C
            DO IM=1,IPMLPI(IRPI,0)
              IML=IPMLPI(IRPI,IM)
              IF (.NOT.LOGMOL(IML,ISTRA)) LOGMOL(IML,ISTRA)=.TRUE.
              IF (LPXML) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXML(IML,IRD)= PXML(IML,IRD)+WTRSIG*PMLPI(IRPI,IML)
                IF (LSCX) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
                  PXML2(1:NMOL,0:NDXX) => PXML(:,IRD)
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXML2(IML,IXSPZ)=PXML2(IML,IXSPZ)+
     .                             WTRSIG*PMLPI(IRPI,IML)
                  LMETSP2(1:NMOL,0:NDXX) => LMETSP(NTS_PXMLA:NTS_PXMLE)
                  LMETSP2(IML,0) = .TRUE.
                  LMETSP2(IML,IXSPZ) = .TRUE.
#else
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXML(IML+IXSPZ*NMOL,IRD)=
     .             PXML(IML+IXSPZ*NMOL,IRD)+WTRSIG*PMLPI(IRPI,IML)
                  LMETSP(NTS_PXMLA+IML) = .TRUE.
                  LMETSP(NTS_PXMLA+IML+IXSPZ*NMOL) = .TRUE.
#endif
                ENDIF
                LMETSP(NSPA+IML)=.TRUE.
              END IF
            ENDDO
C
            DO II=1,IPIOPI(IRPI,0)
              IIO=IPIOPI(IRPI,II)
              IF (.NOT.LOGION(IIO,ISTRA)) LOGION(IIO,ISTRA)=.TRUE.
              IF (LPXIO) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXIO(IIO,IRD)= PXIO(IIO,IRD)+WTRSIG*PIOPI(IRPI,IIO)
                IF (LSCX) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
                  PXIO2(1:NION,0:NDXX) => PXIO(:,IRD)
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXIO2(IIO,IXSPZ)=PXIO2(IIO,IXSPZ)+
     .                             WTRSIG*PIOPI(IRPI,IIO)
                  LMETSP2(1:NION,0:NDXX) => LMETSP(NTS_PXIOA:NTS_PXIOE)
                  LMETSP2(IIO,0) = .TRUE.
                  LMETSP2(IIO,IXSPZ) = .TRUE.
#else
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXIO(IIO+IXSPZ*NION,IRD)=
     .             PXIO(IIO+IXSPZ*NION,IRD)+WTRSIG*PIOPI(IRPI,IIO)
                  LMETSP(NTS_PXIOA+IIO) = .TRUE.
                  LMETSP(NTS_PXIOA+IIO+IXSPZ*NION) = .TRUE.
#endif
                ENDIF
                LMETSP(NSPAM+IIO)=.TRUE.
              END IF
            ENDDO

            DO IP=1,IPPLPI(IRPI,0)
              IPL=IPPLPI(IRPI,IP)
              IF (.NOT.LOGPLS(IPL,ISTRA)) LOGPLS(IPL,ISTRA)=.TRUE.
              IF (LPXPL) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                PXPL(IPL,IRD)= PXPL(IPL,IRD)+WTRSIG*PPLPI(IRPI,IPL)
                IF (LSCX) THEN
#if ( !defined(G95) && !defined(LEGACYCOMP) )
                  PXPL2(1:NPLS,0:NDXX) => PXPL(:,IRD)
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXPL2(IPL,IXSPZ)=PXPL2(IPL,IXSPZ)+
     .                             WTRSIG*PPLPI(IRPI,IPL)
                  LMETSP2(1:NPLS,0:NDXX) => LMETSP(NTS_PXPLA:NTS_PXPLE)
                  LMETSP2(IPL,0) = .TRUE.
                  LMETSP2(IPL,IXSPZ) = .TRUE.
#else
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  PXPL(IPL+IXSPZ*NPLS,IRD)=
     .             PXPL(IPL+IXSPZ*NPLS,IRD)+WTRSIG*PPLPI(IRPI,IPL)
                  LMETSP(NTS_PXPLA+IPL) = .TRUE.
                  LMETSP(NTS_PXPLA+IPL+IXSPZ*NPLS) = .TRUE.
#endif
                ENDIF
                LMETSP(NSPAMI+IPL)=.TRUE.
              END IF
            ENDDO

          ENDIF
C
C  PARTICLE BALANCE ESTIMATORS DONE.
C  NOW DEAL WITH ENERGY BALANCE ESTIMATORS
C  (STILL: PI PROCESSES)
C
          IF (IESTPI(IRPI,3).EQ.0) THEN
            IF (LEXEL) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
              EXEL(IRD)=EXEL(IRD)+WTRSIG*ESIGPI(IRPI,5)
            ENDIF
            IF (LRXEL) THEN
              KK=NELRPI(IRPI)
              IF(KK.GT.0) THEN
                DELE=DELPOT(KK)
              ELSE
                DELE=0.0_DP
              ENDIF
              IF (DELE.EQ.0.0_DP) THEN
                IF (ITYP.EQ.1) DELE=-EION(IXSPZ)
              END IF
              IF (NSTORDR >= NRAD) THEN
                ELEI = EELEI1(IREI,IRDO)
                EHEAVY = EHVEI1(IREI,IRDO)
              ELSE
                ELEI = EIRENE_FEELEI1(IREI,IRDO)
                EHEAVY = EIRENE_FEHVEI1(IREI,IRDO)
              END IF
              PRAD=ELEI+EHEAVY-DELE
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
              RXEL(IXSPZ,IRD)=RXEL(IXSPZ,IRD)+WTRSIG*PRAD
            END IF
          ENDIF

          IF (LEX) THEN
            IF (IESTPI(IRPI,3).NE.0) THEN
C
C  COLLISION ESTIMATOR
C  COMPENSATE PRE-COLLISION CONTRIBUTION
C
              IF (LEXX) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                EXX(IRD)=EXX(IRD)+WTRSIG*E0
              ENDIF
C
            ELSE
C
              IF (LEXAT) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                EXAT(IRD)=EXAT(IRD)+WTRSIG*ESIGPI(IRPI,1)
              ENDIF
              IF (LEXML) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                EXML(IRD)=EXML(IRD)+WTRSIG*ESIGPI(IRPI,2)
              ENDIF
              IF (LEXIO) THEN
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                EXIO(IRD)=EXIO(IRD)+WTRSIG*ESIGPI(IRPI,3)
              ENDIF
              IF (LEXPL) THEN
                DO IP=1,IPPLPI(IRPI,0)
                  IPL=IPPLPI(IRPI,IP)
                  IF (.NOT.LOGPLS(IPL,ISTRA)) LOGPLS(IPL,ISTRA)=.TRUE.
cdr  Same issue as above for EI processes.
cdr  This is incorrect. esigpi is sum over ipl species.
cdr  it only happens to be correct if the post-collision bulk species are all the same (ipl),
cdr  because then esigpi is the total for this species.
cdr  Must be fragmented into individual ipl contributions
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                  EXPL(IPL,IRD)=EXPL(IPL,IRD)+WTRSIG*ESIGPI(IRPI,4)
                  LMETSP(NSPAMI+IPL)=.TRUE.
                ENDDO
              END IF
            ENDIF
          ENDIF
   58   CONTINUE

   59   CONTINUE
C
C.........................................................................
C
C   MOMENTUM EXCHANGE RATE: DYN/CM**3,  WITH TEST PARTICLE IXSPZ
C
C   CONTRIBUTIONS FROM CX, EI, PI, EL
C   PI: TO BE WRITTEN
C
C.........................................................................
C
C
C  PROJECTIONS, FIND COMPONENTS PARALLEL, PERP and DIAMAG: ICO=0,1,2
C
C
        IF (LMXPL_VEC) THEN
cdr  cartesian components BX,BY,BZ of Bpar, Bper, Bdia
          CALL EIRENE_BFIELD (IRDO, X0, Y0, Z0,
     .                              BX, BY, BZ, BF, .FALSE.)

          DO IPL=1,NPLSI
            IF (INDPRO(4) == 8) THEN
              XC=0.
              YC=0.
              ZC=0.
              CALL EIRENE_VECUSR (2,IRDO,XC,YC,ZC,
     .             VX(IPL),VY(IPL),VZ(IPL),IPL,.FALSE.)
            ELSE
              IPLV=MPLSV(IPL)
              VX(IPL)=VXIN(IPLV,IRDO)
              VY(IPL)=VYIN(IPLV,IRDO)
              VZ(IPL)=VZIN(IPLV,IRDO)
            END IF
          END DO

c  set parameters for momentum of incident bulk particle
c  val_parb   : velocity vector components, incl. sign, relative to B
c  vsig_parb  : momentum vector components, incl. sign, relative to B

          VAL_PARB (0:2,1:NPLSI) = 0._DP
          VSIG_PARB(0:2,1:NPLSI) = 0._DP

          IF ((INDPRO(4) == 8) .AND. (INDPRO(5) == 8)) THEN
cdr vdion: for which ipl?
            vion=EIRENE_vdion(irdo)
            VAL_PARB(0,1:NPLSI) =VION
            VSIG_PARB(0,1:NPLSI)=CNDYNP(1:NPLSI)*vion
cdr  perp. and diamagn. components not available in this model
cdr         VAL_PARB(1:2,1:NPLSI) =0._DP
cdr         VSIG_PARB(1:2,1:NPLSI)=0._DP

          ELSE IF ((INDPRO(4) == 8) .OR. (INDPRO(5) == 8)) THEN
C  PMOM_VEC AND BV_VEC ARE NOT KNOWN FROM PLASMA_DERIV
            DO IPL=1,NPLSI
              VAL_PARB(0,IPL) =
     .            VX(IPL)*BX(0)+VY(IPL)*BY(0)+VZ(IPL)*BZ(0)
              VSIG_PARB(0,IPL)=CNDYNP(IPL)*VAL_PARB(0,IPL)
cdr           VAL_PARB(1:2,1:NPLSI) =0._DP
cdr           VSIG_PARB(1:2,1:NPLSI)=0._DP
            END DO
cdr use the regular eirene B field input tallies
          ELSE

            IF (LBV_VEC) THEN
              DO IPL=1,NPLSI
              DO ICO=0,2
                kk=ico*nplsv
cdr 3 vector components: par, perp, dia, for ico=0,1,2, resp.
                VAL_PARB(ICO,IPL) = BV_VEC(kk+MPLSV(IPL),IRDO)
              ENDDO
              ENDDO
            END IF
            IF (LPMOM_VEC) THEN
              DO IPL=1,NPLSI
              DO ICO=0,2
                kk=ico*npls
cdr 3 vector components: par, perp, dia, for ico=0,1,2, resp.
                VSIG_PARB(ICO,IPL) = PMOM_VEC(kk+IPL,IRDO)
              ENDDO
              ENDDO
            END IF

          END IF
c
c  set parameters for momentum of incident test particle
c  v0_parb   : velocity components, par, perp, dia.
c  pmom_0    : momentum components, par, perp, dia.
          DO ICO=0,2
            V0_PARB(ICO)=VEL*(VELX*BX(ICO)+VELY*BY(ICO)+VELZ*BZ(ICO))
            PMOM_0(ICO) =V0_PARB(ICO)*CNDYNX
csig                       *SIGN(1._DP,VAL_PARB(IPL))  !this sign factor is now removed
          ENDDO

C  CHARGE EXCHANGE CONTRIBUTION FROM SPECIES IXSPZ
C
          IF (LGXCX(0,0).EQ.0) GOTO 159
          DO 156 IXCX=1,NXCXI
            IRCX=LGXCX(IXCX,0)
            IPLS=LGXCX(IXCX,1)
            IF (LGVAC(IRDO,IPLS)) GOTO 156
C
C  COLLISION ESTIMATOR IN SUBR. COLLIDE ?
            IF (IESTCX(IRCX,2).NE.0) GOTO 156
C
C  PRESENTLY: PARALLEL COMPONENT OF VSIGCX(IRCX) IS NOT AVAILABLE
C             FROM FUNCTION FPATH
C  DEFAULT TRACKLENGTH ESTIMATOR ("PERFECT IDENTITY EXCHANGE" APPROXIMATION,
C                                  AS FOR EL, and neglecting vel. dep. in rate)

C
            WTRSIG=WTR*SIGVCX(IRCX)
C  PREVIOUS BULK ION IPLS, NOW LOST.  REMOVE ITS MOMENTUM
            DO ICO=0,2
              KK=ICO*NPLS
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
              MXPL_VEC(KK+IPLS,IRD)=MXPL_VEC(KK+IPLS,IRD)-
     .                              WTRSIG*VSIG_PARB(ICO,IPLS)
              LMETSP(NSPAMI+KK+IPLS)=.TRUE.

C  NEW BULK ION ISP1 from former incident bulk ion
              ISP1=N1STX(IRCX,2)
CDR           MASS OF INCIDENT TEST PARTICLE = MASS OF ISP2?
              IPL=ISP1 ! ??
              IF (N1STX(IRCX,1).EQ.4) THEN
                NSP1=NSPAMI+ISP1
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                MXPL_VEC(KK+ISP1,IRD)=MXPL_VEC(KK+ISP1,IRD)+
     .                                WTRSIG*VSIG_PARB(ICO,IPL)
                LMETSP(NSP1+KK)=.TRUE.
              ENDIF

cdr  here should come: generation limit, in case n1stx le 3,
cdr  with R=VSIG_PARB(ICO,IPL), ico=0,1,2

C  NEW BULK ION ISP2 from former incident test particle
              ISP2=N2NDX(IRCX,2)
CDR           MASS OF INCIDENT TEST PARTICLE = MASS OF ISP2?
              IF (N2NDX(IRCX,1).EQ.4) THEN
                NSP2=NSPAMI+ISP2
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                MXPL_VEC(KK+ISP2,IRD)=MXPL_VEC(KK+ISP2,IRD)+WTRSIG*
     .                      PMOM_0(ICO)
csig .                     *SIGN(1._DP,VAL_PARB(IPL))
                LMETSP(NSP2+KK)=.TRUE.
              ENDIF

cdr  here should come: generation limit, in case n2ndx le 3,
cdr  with R=PMOM_0(ICO), ico=0,1,2

            ENDDO
  156     CONTINUE
  159     CONTINUE
C
C  ELECTRON IMPACT CONTRIBUTION
C
          DO 161 IXEI=1,NXEII
            IREI=LGXEI(IXEI)
C
C  COLLISION ESTIMATOR IN SUBR. COLLIDE ?
            IF (IESTEI(IREI,2).NE.0) GOTO 161

            IF (PPLEI(IREI,0).GT.0) THEN
              DO 162 IPL=1,NPLSI
                P=PPLEI(IREI,IPL)
                IF (P.GT.0) THEN
                  RMRATIO=RMASSP(IPL)/RMASSX
                  WTRSIG=WTR*SIGVEI(IREI)*P*RMRATIO
C  NEW BULK ION IPL
                  DO ICO=0,2
                    KK=ICO*NPLS
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
                    MXPL_VEC(KK+IPL,IRD)=MXPL_VEC(KK+IPL,IRD)+
     .                          WTRSIG*PMOM_0(ICO)
csig .                         *SIGN(1._DP,VAL_PARB(IPL))
                    LMETSP(NSPAMI+KK+IPL)=.TRUE.
                  ENDDO
                ENDIF
  162         CONTINUE
            ENDIF
  161     CONTINUE
C
C  ION IMPACT CONTRIBUTION: NOT READY
C
C
C  ELASTIC CONTRIBUTION FROM SPECIES IXSPZ
C
          IF (LGXEL(0,0).EQ.0) GOTO 180

C  PRESENTLY: PARALLEL COMPONENT OF VSIGEL(IREL) IS NOT AVAILABLE
C             FROM FUNCTION FPATH
C  DEFAULT TRACKLENGTH ESTIMATOR ("PERFECT IDENTITY EXCHANGE" APPROXIMATION,
C                                  AS FOR CX, and neglecting vel. dep. in rate)
cdr By default we switch to collision estimator. May be too restrictive?
          DO 181 IXEL=1,NXELI
            IREL=LGXEL(IXEL,0)
            IPLS=LGXEL(IXEL,1)
            IBGK=NPBGKP(IPLS,1)
C
            IF (IBGK.NE.0) GOTO 181
C  THIS SPECIES IS A BGK VIRTUAL BACKGROUND SPECIES.
C  MAPL_VEC NEEDS NOT BE UPDATED HERE, ALTHOUGH IT WOULD NOT CAUSE PROBLEMS, BECAUSE
C       DISTINCT FROM EAPL THIS TALLY DOES HAVE A BULK SPECIES INDEX.
cdr  Has changed a couple of years ago: now eapl also has a species index.
cdr  On the other hand: for velocity indep. bgk reactions we can
cdr  find MXPL_VEC a posteriori, from vdenx tallies and bgk rate (is done in modbgk.f).
C
C  COLLISION ESTIMATOR IN SUBR. COLLIDE ?
            IF (IESTEL(IREL,2).NE.0) GOTO 181
C
            WTRSIG=WTR*SIGVEL(IREL)
C
            DO ICO=0,2
              KK=ICO*NPLS
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
              MXPL_VEC(KK+IPLS,IRD)=MXPL_VEC(KK+IPLS,IRD)-
     .                              WTRSIG*VSIG_PARB(ICO,IPLS)
              LMETSP(NSPAMI+KK+IPLS)=.TRUE.
              IPL2=IPLS
#if ( defined(USE_EXT_OPENMP) || ( defined(USE_OPENMP) && defined(EIRENE_SHARED_TALLIES) ) )
!$OMP ATOMIC
#endif
              MXPL_VEC(KK+IPL2,IRD)=MXPL_VEC(KK+IPL2,IRD)+WTRSIG*
     .                     PMOM_0(ICO)
csig .                    *SIGN(1._DP,VAL_PARB(IPL2))
              LMETSP(NSPAMI+KK+IPL2)=.TRUE.
            ENDDO
  181     CONTINUE
  180     CONTINUE
C
        END IF
   51 CONTINUE
      RETURN
      END SUBROUTINE EIRENE_UPDATE

      SUBROUTINE EIRENE_UPDATE_REINIT
      IMPLICIT NONE

      RETURN
      END SUBROUTINE EIRENE_UPDATE_REINIT
