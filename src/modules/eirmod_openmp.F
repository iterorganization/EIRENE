!     HJL Container for openmp persistent variables and openMP specific routines

      MODULE EIRMOD_OPENMP

      USE EIRMOD_COMXS
      USE EIRMOD_REFLEC
      USE EIRMOD_STATIS
      USE EIRMOD_CLAST
      USE EIRMOD_CFPLK, ONLY: FNUIAR
!HJL ADDED FOR ROUTINE MOVE FROM EIRMOD_MCARLO
      USE EIRMOD_COMSPL
      USE EIRMOD_COMSOU
      USE EIRMOD_COMPRT
      USE EIRMOD_CSDVI
      USE EIRMOD_CGRID
      USE EIRMOD_CUPD
      USE EIRMOD_PARMMOD
      USE EIRMOD_PRECISION
      USE EIRMOD_CESTIM, ONLY: ESTV, ESTS, ESTIMV, ESTIMS,
     .                         EIRENE_ALLOC_CESTIM_THREAD
#ifdef USE_EXT_OPENMP
      USE EIRMOD_SPUTER, ONLY: ETH,Q,M2M1,ES,ETF
#endif

#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
      USE OMP_LIB               !IGNORE
#endif

      IMPLICIT NONE

      PRIVATE

      PUBLIC :: EIRENE_INIT_OPENMP, EIRENE_PREPARE_OPENMP,
     .          EIRENE_DEALLOCATE_OPENMP,
     .          EIRENE_REDUCE_TALLIES_OPENMP,
     .          EIRENE_OMP_TIMER_START, EIRENE_OMP_TIMER_COUNT,
     .          EIRENE_OMP_TIMER_STOP, EIRENE_OMP_TIMER_REPORT,
     .          EIRENE_OMP_TIMER_LAP

      INTEGER, PUBLIC, SAVE :: EIRENE_ITHREAD, EIRENE_NTHREADS
      LOGICAL, PUBLIC, SAVE :: LGEXIT

#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP THREADPRIVATE(EIRENE_ITHREAD,EIRENE_NTHREADS)
!$OMP THREADPRIVATE(LGEXIT)
#endif

C  Private-tally scheme: shared table of every thread's tally storage,
C  used to sum the thread copies after each stratum.
C  Entry 0 is the master's ESTIMV/ESTIMS (the arrays used for output).
      TYPE :: EIRENE_TALLY_REF
        REAL(DP), POINTER :: V(:,:) => NULL()
        REAL(DP), POINTER :: S(:,:) => NULL()
      END TYPE EIRENE_TALLY_REF
      TYPE(EIRENE_TALLY_REF), ALLOCATABLE, SAVE :: TALLY_REF(:)

C  Per-thread timing of the particle loop (diagnostics, one line per
C  stratum). Second index = thread; first index pads to 64 bytes.
      REAL(DP), ALLOCATABLE, SAVE :: OMPT_T(:,:)
      INTEGER, ALLOCATABLE, SAVE :: OMPT_N(:,:)
      REAL(DP), SAVE :: OMPT_RED = 0._DP

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c     ym shared variables used as buffer to initialize private pointer variables
c     ym copyin does not work for allocatable pointer arrrays

#ifdef USE_EXT_OPENMP
      INTEGER :: BISTRA
      INTEGER, TARGET, ALLOCATABLE :: BISDVI(:)
      INTEGER, TARGET, ALLOCATABLE :: BIPSTD(:),BICMSPL(:)
      REAL(DP), TARGET, ALLOCATABLE :: BRPST(:),BRCMSPL(:),
     ,                                 BXSTOR(:,:),BXSTORV(:)
      LOGICAL, TARGET, ALLOCATABLE :: BLCMSOU(:,:)
      REAL(DP), DIMENSION(28,0:11) :: BETH,BQ,BM2M1,BETF
      REAL(DP), DIMENSION(12,12) :: BZIDED,BZIDE
      REAL(DP), DIMENSION(0:12) :: BZENGY,BZRANGE,BZR,BE0AV
      REAL(DP), DIMENSION(0:11) :: BQUOTR,BQUOTE
      REAL(DP), DIMENSION(12) :: BZDE,BZDEL
      REAL(DP), DIMENSION(28) :: BES
#endif

      CONTAINS

!     Initialisation routine that calls allocate and array copy routines
!     The preprocessor directives differentiate between the parallel region
!     being created in eirmod_mcarlo and being created by an external coupled code.
!
!     There is also a parallel region in eirene_main that allows for compilation
!     of the standalone code while using the EXT_OPENMP flag, this is not seen
!     by a coupled code as it is before the coupling ENTRY point

      SUBROUTINE EIRENE_INIT_OPENMP

#if ( !defined(USE_EXT_OPENMP) && defined(USE_OPENMP) )
!$OMP PARALLEL DEFAULT(SHARED)
#endif

#ifdef USE_OPENMP
      EIRENE_ITHREAD  = OMP_GET_THREAD_NUM()
      EIRENE_NTHREADS = OMP_GET_NUM_THREADS()
#else
      EIRENE_ITHREAD  = 0
      EIRENE_NTHREADS = 1
#endif
!HJL Needed to avoid circular dependency with comprt
      NTHREAD = EIRENE_NTHREADS
      LGEXIT = .FALSE.

#if ( !defined(USE_EXT_OPENMP) && defined(USE_OPENMP) )
!$OMP END PARALLEL
#endif

      RETURN
      END SUBROUTINE EIRENE_INIT_OPENMP

      SUBROUTINE EIRENE_PREPARE_OPENMP

#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP BARRIER
#endif

#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
!$OMP MASTER
      write(iunout,*)"Compiled with OpenMP - NTHREADS =",EIRENE_NTHREADS
!$OMP END MASTER
#elif ( !defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
      write(iunout,*)"Compiled without OpenMP support"
#endif

      CALL EIRENE_CHECK_STDEV()

#if ( !defined(USE_EXT_OPENMP) && defined(USE_OPENMP) )
!$OMP PARALLEL DEFAULT(SHARED)
#endif

#if ( defined(USE_EXT_OPENMP) && !defined(USE_OPENMP) )
      IF(EIRENE_ITHREAD==0) THEN
        CALL EIRENE_INIT_BUFFERS_OPENMP()
      ELSE
#endif
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
        CALL EIRENE_ALLOCATE_OPENMP()
#endif
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && !defined(EIRENE_SHARED_TALLIES) )
        CALL EIRENE_SETUP_PRIVATE_TALLIES()
#endif
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
!$OMP SINGLE
        IF (ALLOCATED(OMPT_T)) DEALLOCATE(OMPT_T, OMPT_N)
        ALLOCATE(OMPT_T(8,0:EIRENE_NTHREADS-1))
        ALLOCATE(OMPT_N(16,0:EIRENE_NTHREADS-1))
        OMPT_T = 0._DP
        OMPT_N = 0
!$OMP END SINGLE
#endif
#if ( defined(USE_EXT_OPENMP) && !defined(USE_OPENMP) )
      ENDIF

#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP BARRIER
#endif

      IF(EIRENE_ITHREAD>0) THEN
        CALL EIRENE_COPY_BUFFERS_OPENMP()
      ENDIF

#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP BARRIER
#endif

      IF(EIRENE_ITHREAD==0) THEN
        CALL EIRENE_DEALLOCATE_BUFFERS_OPENMP()
      ENDIF
#elif ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
!$OMP END PARALLEL
#endif

      RETURN
      END SUBROUTINE EIRENE_PREPARE_OPENMP

#ifdef USE_OPENMP
!!! Allocate THREAD_PRIVATE arrays for non master threads
      SUBROUTINE EIRENE_ALLOCATE_OPENMP

      IF(EIRENE_ITHREAD==0) RETURN

      IF(ALLOCATED(ISDVI)) RETURN

      ALLOCATE (ISDVI(MSDVI))
      ALLOCATE (LCMSOU(14,NSTRA))
      ALLOCATE (TIMINT(NRADS))
      ALLOCATE (TIMPOL(N1STS,N2NDPLGS))
      ALLOCATE (NTIM(NRADS))
      ALLOCATE (IIMPOL(N1STS,N2NDPLGS))
      ALLOCATE (IIMINT(NRADS))

      ALLOCATE (RPST(NPARTC))
      ALLOCATE (IPSTD(MPARTC+1))
      ALLOCATE (RCMSPL(NCMSPL))
      ALLOCATE (ICMSPL(MCMSPL))

      ALLOCATE (ALPD(N2ND))
      ALLOCATE (BLPD(N3RD))
      ALLOCATE (CLPD(N2ND+N3RD))

      ALLOCATE (JUPC(N2ND))
      ALLOCATE (KUPC(N3RD))
      ALLOCATE (NUPC(N2ND+N3RD))
      ALLOCATE (NCOUNP(N2ND+N3RD))
      ALLOCATE (NCOUNT(N2ND+N3RD))
      ALLOCATE (LUPC(N2ND))
      ALLOCATE (MUPC(N2ND))

!!      ALLOCATE (RCGRID(NCGRD))

      ALLOCATE (EREDUC(NSPZ,0:NLIMPS))
      ALLOCATE (FREDUC(NSPZ,0:NLIMPS))
      ALLOCATE (IREDUC(NSPZ,0:NLIMPS))
      ALLOCATE (ZIDED(12,12))
      ALLOCATE (ZRANGE(0:12))
      ALLOCATE (ZIDE(12,12))
      ALLOCATE (ZENGY(0:12))
      ALLOCATE (QUOTE(0:11))
      ALLOCATE (QUOTR(0:11))
      ALLOCATE (E0AV(0:12))
      ALLOCATE (ZR(0:12))
      ALLOCATE (ZDEL(12))
      ALLOCATE (ZDE(12))

      AllOCATE (IIND(NRTAL))
      ALLOCATE (XSTOR(MSTOR1,MSTOR2))
      ALLOCATE (XSTORV(NSTORV))

c     ym arrays from eirmod_clast - these are not pointers
      ALLOCATE (XCMEAN(NRCX))
      ALLOCATE (SGCVMX(NRCX))
      ALLOCATE (XEMEAN(NREL))
      ALLOCATE (SGEVMX(NREL))
      ALLOCATE (XPMEAN(NRPI))
      ALLOCATE (SGPVMX(NRPI))

      ALLOCATE (NCMEAN(NRCX))
      ALLOCATE (IFLRCX(NRCX))
      ALLOCATE (NEMEAN(NREL))
      ALLOCATE (IFLREL(NREL))
      ALLOCATE (NPMEAN(NRPI))
      ALLOCATE (IFLRPI(NRPI))

c     ym test iter
      ALLOCATE (RSPLST(NPARTC,MAXLEVEL))
      ALLOCATE (ISPLST(MPARTC,MAXLEVEL))

      RSPLST = 0._DP
      ISPLST = 0

c     ym make sure the clast variables do not take exotic values
      call eirene_init_clast

      ALLOCATE (FNUIAR(NPLS))
      FNUIAR = 0._DP

      NCLMT  => ISDVI(8)
      NCLMTS => ISDVI(9)
      NWLMT  => ISDVI(10)
      NWLMTS => ISDVI(11)
      ICLMT  => ISDVI(12+2*NSD+2*NSDW+NCV+NRTAL :
     .     11+2*NSD+2*NSDW+NCV+2*NRTAL)
      IMETCL => ISDVI(12+2*NSD+2*NSDW+NCV :
     .     11+2*NSD+2*NSDW+NCV+NRTAL)
      IMETWL => ISDVI(12+2*NSD+2*NSDW+NCV+2*NRTAL :
     .     11+2*NSD+2*NSDW+NCV+2*NRTAL+NLIMPS)
      IWLMT  => ISDVI(12+2*NSD+2*NSDW+NCV+2*NRTAL+NLIMPS : MSDVI)

!cym      ISPZ   => IPSTD( 9)
!HJL      NT3RD  => ICGRID( 8)

      NLRAY  => LCMSOU(14,:)

      RPSTT  => RPST

      X0     => RPST( 1)
      Y0     => RPST( 2)
      Z0     => RPST( 3)
      VEL    => RPST( 4)
      VELX   => RPST( 5)
      VELY   => RPST( 6)
      VELZ   => RPST( 7)
      E0     => RPST( 8)
      WEIGHT => RPST( 9)
      TIME   => RPST(10)
      PHI    => RPST(11)
      XGENER => RPST(12)

      IPST   => IPSTD(2:MPARTC+1)
      IPSTT  => IPSTD(1:MPARTT)

      NPANU  => IPSTD(1)
      IPOLG  => IPSTD(2)
      IPERID => IPSTD(3)
      NCELL  => IPSTD(4)
      ITIME  => IPSTD(5)
      IFPATH => IPSTD(6)
      IUPDTE => IPSTD(7)
      !HJL Put this back
      ISTRA  => IPSTD(8)
      ISPZ   => IPSTD(9)
      MRSURF => IPSTD(10)
      MPSURF => IPSTD(11)
      MTSURF => IPSTD(12)
      MASURF => IPSTD(13)
      MSURF  => IPSTD(14)

      MSURFG => IPSTD(15)
      WMINV  => RCMSPL(1)
      WMINS  => RCMSPL(2)
      WMINC  => RCMSPL(3)
      WMINL  => RCMSPL(4)
      SPLPAR => RCMSPL(5)
      RNUMB  => RCMSPL(6:5+ N1ST+N2ND+N3RD+NLIM)
      PRMSPL => RCMSPL(6+   N1ST+N2ND+N3RD+NLIM : NCMSPL)

      MAXLEV => ICMSPL(1)
      NLEVEL => ICMSPL(2)
      MAXRAD => ICMSPL(3)
      MAXPOL => ICMSPL(4)
      MAXTOR => ICMSPL(5)
      MAXADD => ICMSPL(6)

      NODES  => ICMSPL(7:6+ MAXLEVEL)
      NSSPL  => ICMSPL(7  + MAXLEVEL:MCMSPL)

      SIGVCX => XSTOR(:,1)
      SIGVPI => XSTOR(:,2)
      SIGVEI => XSTOR(:,3)
      SIGVEL => XSTOR(:,4)
      SIGVPH => XSTOR(:,22)

      ESIGCX => XSTOR(:,5:6)
      ESIGPI => XSTOR(:,7:11)
      ESIGEI => XSTOR(:,12:16)
      ESIGEL => XSTOR(:,17:18)
      ESIGPH => XSTOR(:,23:24)

      VSIGCX => XSTOR(:,19)
      VSIGPI => XSTOR(:,20)
      VSIGEL => XSTOR(:,21)

      SIGCXT  => XSTORV(1)
      SIGPIT  => XSTORV(2)
      SIGEIT  => XSTORV(3)
      SIGELT  => XSTORV(4)
      SIGPHT  => XSTORV(5)
      SIGTOT  => XSTORV(6)
      SIGBGK  => XSTORV(7)
      ZMFPI   => XSTORV(8)

      RETURN
      END SUBROUTINE EIRENE_ALLOCATE_OPENMP
#endif

!!! Deallocate THREADPRIVATE arrays
      SUBROUTINE EIRENE_DEALLOCATE_OPENMP

      IF(EIRENE_ITHREAD == 0 ) RETURN

      DEALLOCATE (ISDVI)
      DEALLOCATE (TIMINT)
      DEALLOCATE (TIMPOL)
      DEALLOCATE (NTIM)
      DEALLOCATE (IIMPOL)
      DEALLOCATE (IIMINT)

      DEALLOCATE (RPST)
      DEALLOCATE (IPSTD)
      DEALLOCATE (RCMSPL)
      DEALLOCATE (ICMSPL)

      DEALLOCATE (ALPD)
      DEALLOCATE (BLPD)
      DEALLOCATE (CLPD)

      DEALLOCATE (JUPC)
      DEALLOCATE (KUPC)
      DEALLOCATE (LUPC)
      DEALLOCATE (MUPC)
      DEALLOCATE (NUPC)
      DEALLOCATE (NCOUNP)
      DEALLOCATE (NCOUNT)

      DEALLOCATE (EREDUC)
      DEALLOCATE (FREDUC)
      DEALLOCATE (IREDUC)
      DEALLOCATE (ZRANGE)
      DEALLOCATE (ZIDED)
      DEALLOCATE (ZENGY)
      DEALLOCATE (QUOTE)
      DEALLOCATE (QUOTR)
      DEALLOCATE (ZIDE)
      DEALLOCATE (ZDEL)
      DEALLOCATE (E0AV)
      DEALLOCATE (ZDE)
      DEALLOCATE (ZR)

      DEALLOCATE (XSTOR)
      DEALLOCATE (XSTORV)
      DEALLOCATE (LCMSOU)

      DEALLOCATE (IIND)

      DEALLOCATE (XCMEAN)
      DEALLOCATE (SGCVMX)
      DEALLOCATE (XEMEAN)
      DEALLOCATE (SGEVMX)
      DEALLOCATE (XPMEAN)
      DEALLOCATE (SGPVMX)

      DEALLOCATE (NCMEAN)
      DEALLOCATE (IFLRCX)
      DEALLOCATE (NEMEAN)
      DEALLOCATE (IFLREL)
      DEALLOCATE (NPMEAN)
      DEALLOCATE (IFLRPI)

      DEALLOCATE (FNUIAR)

      DEALLOCATE (RSPLST)
      DEALLOCATE (ISPLST)

      RETURN
      END SUBROUTINE EIRENE_DEALLOCATE_OPENMP

#ifdef USE_EXT_OPENMP
!!! Allocate shared arrays and copy in the data from master
      SUBROUTINE EIRENE_INIT_BUFFERS_OPENMP
      IMPLICIT NONE

      ALLOCATE (BISDVI(MSDVI))
      BISDVI=ISDVI
      ALLOCATE (BIPSTD(MPARTC+1))
      BIPSTD=IPSTD
      ALLOCATE (BRPST(NPARTC))
      BRPST=RPST
      ALLOCATE (BRCMSPL(NCMSPL))
      BRCMSPL=RCMSPL
      ALLOCATE (BICMSPL(MCMSPL))
      BICMSPL=ICMSPL
      ALLOCATE (BLCMSOU(14,NSTRA))
      BLCMSOU=LCMSOU
      ALLOCATE (BXSTOR(MSTOR1,MSTOR2))
      BXSTOR=XSTOR
      ALLOCATE (BXSTORV(NSTORV))
      BXSTORV=XSTORV
      BZRANGE=ZRANGE
      BQUOTR=QUOTR
      BQUOTE=QUOTE
      BZIDED=ZIDED
      BZENGY=ZENGY
      BZIDE=ZIDE
      BZDEL=ZDEL
      BE0AV=E0AV
      BZDE=ZDE
      BZR=ZR
      ! New for complete threading
      BISTRA=ISTRA
      BETH=ETH
      BQ=Q
      BM2M1=M2M1
      BETF=ETF
      BES=ES

      RETURN
      END SUBROUTINE EIRENE_INIT_BUFFERS_OPENMP


!!! Copy the shared buffers into the thread private arrays
      SUBROUTINE EIRENE_COPY_BUFFERS_OPENMP
      IMPLICIT NONE

      ISDVI=BISDVI
      IPSTD=BIPSTD
      RPST=BRPST
      RCMSPL=BRCMSPL
      ICMSPL=BICMSPL
      LCMSOU=BLCMSOU
      XSTOR=BXSTOR
      XSTORV=BXSTORV
      ZRANGE=BZRANGE
      QUOTR=BQUOTR
      QUOTE=BQUOTE
      ZIDED=BZIDED
      ZENGY=BZENGY
      ZIDE=BZIDE
      ZDEL=BZDEL
      E0AV=BE0AV
      ZDE=BZDE
      ZR=BZR
!      RCGRID=BRCGRID
!     New for complete threading
      ISTRA=BISTRA
      ETH=BETH
      Q=BQ
      M2M1=BM2M1
      ETF=BETF
      ES=BES

      RETURN
      END SUBROUTINE EIRENE_COPY_BUFFERS_OPENMP


!!! Allocate shared arrays and copy in the data from master
      SUBROUTINE EIRENE_DEALLOCATE_BUFFERS_OPENMP
      IMPLICIT NONE

      DEALLOCATE(BISDVI)
      DEALLOCATE(BIPSTD)
      DEALLOCATE(BRPST)
      DEALLOCATE(BRCMSPL)
      DEALLOCATE(BICMSPL)
      DEALLOCATE(BLCMSOU)
      DEALLOCATE(BXSTOR)
      DEALLOCATE(BXSTORV)

      RETURN
      END SUBROUTINE EIRENE_DEALLOCATE_BUFFERS_OPENMP
#endif


!!! Private-tally scheme (internal parallel region only).
!!! Every thread other than the master gets its own copy of the volume
!!! and surface tally arrays; all tally pointers of that thread point there.
!!! Must be called by all threads of the parallel region.
      SUBROUTINE EIRENE_SETUP_PRIVATE_TALLIES
      INTEGER :: IT

!$OMP SINGLE
      IF (ALLOCATED(TALLY_REF)) THEN
        IF (SIZE(TALLY_REF) /= EIRENE_NTHREADS) DEALLOCATE(TALLY_REF)
      END IF
      IF (.NOT.ALLOCATED(TALLY_REF))
     .  ALLOCATE(TALLY_REF(0:EIRENE_NTHREADS-1))
      DO IT=0,EIRENE_NTHREADS-1
        NULLIFY(TALLY_REF(IT)%V, TALLY_REF(IT)%S)
      END DO
!$OMP END SINGLE

      IF (EIRENE_ITHREAD > 0) THEN
        CALL EIRENE_ALLOC_CESTIM_THREAD()
C  safety net: a worker must never score into the master's arrays
        IF (ASSOCIATED(ESTV, ESTIMV) .OR. ASSOCIATED(ESTS, ESTIMS)) THEN
          WRITE (*,*) 'EIRENE_SETUP_PRIVATE_TALLIES: thread ',
     .                EIRENE_ITHREAD,' shares master tally storage'
          STOP 'EIRENE_SETUP_PRIVATE_TALLIES'
        END IF
        TALLY_REF(EIRENE_ITHREAD)%V => ESTV
        TALLY_REF(EIRENE_ITHREAD)%S => ESTS
C  per-history species markers (thread-private)
        IF (ALLOCATED(LMETSP)) THEN
          IF (SIZE(LMETSP) /= NSPZTOT) DEALLOCATE(LMETSP)
        END IF
        IF (ALLOCATED(LMETSPW)) THEN
          IF (SIZE(LMETSPW) /= NSPZTOTW) DEALLOCATE(LMETSPW)
        END IF
        IF (.NOT.ALLOCATED(LMETSP)) ALLOCATE(LMETSP(NSPZTOT))
        IF (.NOT.ALLOCATED(LMETSPW)) ALLOCATE(LMETSPW(NSPZTOTW))
        LMETSP  = .FALSE.
        LMETSPW = .FALSE.
      ELSE
        TALLY_REF(0)%V => ESTIMV
        TALLY_REF(0)%S => ESTIMS
      END IF

!$OMP BARRIER
!$OMP MASTER
      write(iunout,'(A,I4,A,F10.1,A)')
     .  ' OpenMP: private tallies, ',EIRENE_NTHREADS-1,
     .  ' extra copies of ',
     .  REAL(SIZE(ESTIMV)+SIZE(ESTIMS),DP)*8._DP/1.D6,
     .  ' MB each'
!$OMP END MASTER

      RETURN
      END SUBROUTINE EIRENE_SETUP_PRIVATE_TALLIES

!!! Sum the per-thread tally copies into the master's ESTIMV/ESTIMS.
!!! Must be called by all threads, inside the parallel region, after the
!!! particle loop of a stratum and before the master post-processes it.
!!! Thread copies are not zeroed here: EIRENE_CLEAR_STRATUM does that
!!! at the start of the next stratum.
      SUBROUTINE EIRENE_REDUCE_TALLIES_OPENMP
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && !defined(EIRENE_SHARED_TALLIES) )
      INTEGER :: I, J, IT, N1, N2
      REAL(DP), POINTER :: P0(:,:), PT(:,:)

      REAL(DP) :: TR0

      IF (EIRENE_NTHREADS <= 1) RETURN

!$OMP BARRIER
!$OMP MASTER
      TR0 = OMP_GET_WTIME()
!$OMP END MASTER
C  volume tallies, split over cells
      P0 => TALLY_REF(0)%V
      N1 = SIZE(P0,1)
      N2 = SIZE(P0,2)
!$OMP DO SCHEDULE(STATIC)
      DO J=1,N2
        DO IT=1,EIRENE_NTHREADS-1
          PT => TALLY_REF(IT)%V
          DO I=1,N1
            P0(I,J)=P0(I,J)+PT(I,J)
          END DO
        END DO
      END DO
!$OMP END DO NOWAIT
C  surface tallies, split over surfaces
      P0 => TALLY_REF(0)%S
      N1 = SIZE(P0,1)
      N2 = SIZE(P0,2)
!$OMP DO SCHEDULE(STATIC)
      DO J=1,N2
        DO IT=1,EIRENE_NTHREADS-1
          PT => TALLY_REF(IT)%S
          DO I=1,N1
            P0(I,J)=P0(I,J)+PT(I,J)
          END DO
        END DO
      END DO
!$OMP END DO
!$OMP MASTER
      OMPT_RED = OMP_GET_WTIME() - TR0
!$OMP END MASTER
#endif
      RETURN
      END SUBROUTINE EIRENE_REDUCE_TALLIES_OPENMP


!!! Particle-loop timing per thread (diagnostics).
!!! START: all threads, just before the particle loop.
      SUBROUTINE EIRENE_OMP_TIMER_START
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
      OMPT_T(1,EIRENE_ITHREAD) = OMP_GET_WTIME()
      OMPT_T(2,EIRENE_ITHREAD) = 0._DP
      OMPT_N(1,EIRENE_ITHREAD) = 0
#endif
      RETURN
      END SUBROUTINE EIRENE_OMP_TIMER_START

!!! COUNT: once per history, inside the particle loop.
      SUBROUTINE EIRENE_OMP_TIMER_COUNT
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
      OMPT_N(1,EIRENE_ITHREAD) = OMPT_N(1,EIRENE_ITHREAD) + 1
#endif
      RETURN
      END SUBROUTINE EIRENE_OMP_TIMER_COUNT

!!! LAP: end of every history (terminal statement of the particle loop).
      SUBROUTINE EIRENE_OMP_TIMER_LAP
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
      OMPT_T(3,EIRENE_ITHREAD) = OMP_GET_WTIME()
#endif
      RETURN
      END SUBROUTINE EIRENE_OMP_TIMER_LAP

!!! STOP: all threads, after the worksharing loop.
!!! Busy time = end of the thread's last history - loop start; this
!!! excludes any synchronisation inside the OpenMP runtime at loop end.
      SUBROUTINE EIRENE_OMP_TIMER_STOP
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
      IF (OMPT_N(1,EIRENE_ITHREAD) > 0) THEN
        OMPT_T(2,EIRENE_ITHREAD) = OMPT_T(3,EIRENE_ITHREAD)
     .                           - OMPT_T(1,EIRENE_ITHREAD)
      ELSE
        OMPT_T(2,EIRENE_ITHREAD) = 0._DP
      END IF
#endif
      RETURN
      END SUBROUTINE EIRENE_OMP_TIMER_STOP

!!! REPORT: master only, after the loop and the tally reduction.
      SUBROUTINE EIRENE_OMP_TIMER_REPORT(ISTRA)
      INTEGER, INTENT(IN) :: ISTRA
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) )
      INTEGER :: IT
      REAL(DP) :: TMIN, TMAX, TAVG
      TMIN = MINVAL(OMPT_T(2,:))
      TMAX = MAXVAL(OMPT_T(2,:))
      TAVG = SUM(OMPT_T(2,:))/REAL(EIRENE_NTHREADS,DP)
      WRITE (iunout,'(A,I4,A,3F10.3,A,F8.3,A,F8.4)')
     .  ' OMPTIME stratum',ISTRA,' busy min/avg/max [s]',TMIN,TAVG,TMAX,
     .  '  imbalance max/avg',TMAX/MAX(TAVG,1.D-30),
     .  '  reduce [s]',OMPT_RED
      WRITE (iunout,'(A,I4,A,64(1X,F8.3))')
     .  ' OMPTIME stratum',ISTRA,' busy per thread [s]',
     .  (OMPT_T(2,IT),IT=0,EIRENE_NTHREADS-1)
      WRITE (iunout,'(A,I4,A,64(1X,I8))')
     .  ' OMPTIME stratum',ISTRA,' particles/thread   ',
     .  (OMPT_N(1,IT),IT=0,EIRENE_NTHREADS-1)
#endif
      RETURN
      END SUBROUTINE EIRENE_OMP_TIMER_REPORT

      SUBROUTINE EIRENE_CHECK_STDEV
      IMPLICIT NONE

CHJL At present the standard deviation calculations are incorrect when using
CHJL OpenMP threads and anyway result in the code crashing, this routine turns
CHJL off standard deviation calculations

      IF(EIRENE_NTHREADS>1) THEN
        IF(NSIGI>0) THEN
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP MASTER
#endif
          write(iunout,*)"***************WARNING*******************"
          write(iunout,*)"The standard deviation calculations have"
          write(iunout,*)"not been implemented for OpenMP threads."
          write(iunout,*)"Standard deviation calculations have been"
          write(iunout,*)"turned off."
          write(iunout,*)"INPUT FILE:",NSIGI,NSIGVI,NSIGSI,NSIGCI
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP END MASTER
!$OMP BARRIER
#endif
          NSIGVI=0
          NSIGSI=0
          NSIGCI=0
          NSIGI_SPC=0
          NSIGI=0
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP MASTER
#endif
          write(iunout,*)"NOW:",NSIGI,NSIGVI,NSIGSI,NSIGCI
          write(iunout,*)"***************WARNING*******************"
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP END MASTER
#endif
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE EIRENE_CHECK_STDEV

      END MODULE EIRMOD_OPENMP
