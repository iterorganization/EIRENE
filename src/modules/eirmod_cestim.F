c   march 19, 2006:  corrected pointer for spttot in "associate_cestim"
!   20.06.07:        deallocate ESTIML and SMESTL
cdr 14.10.14:        naming of arrays in smestl adapted to those of other eirene std. dev. tallies
cdr                  two further tallies introduced (gg, stv) for stand. dev.
cdr                  of sum over strata
cdr dec  15:  species index added for eapl,empl,eipl,ephpl,eppl
cdr mar  17:  comments added
cpb Dec. 17: remove type SPECT_ARRAY, not needed in Fortran 2003
cdr Apr. 22: preparing for vectorial in/out tallies:
cdr          unnecessary array dimensions removed: PXX, PXX2. tbd: RXEL?

      MODULE EIRMOD_CESTIM

      USE EIRMOD_PRECISION
      USE EIRMOD_PARMMOD

      IMPLICIT NONE

      PRIVATE

      PUBLIC :: EIRENE_ALLOC_CESTIM, EIRENE_DEALLOC_CESTIM,
     P          EIRENE_ASSOCIATE_CESTIM,  ! pointers to tally targets
     P          EIRENE_INIT_CESTIM, EIRENE_BROADCAST_CESTIM,
     P          EIRENE_ALLOC_CESTIM_THREAD,
     P          EIRENE_DEALLOC_CESTIM_THREAD


      TYPE(EIRENE_SPECTRUM), PUBLIC, ALLOCATABLE, TARGET, SAVE ::
     .        ESTIML(:)
      TYPE(EIRENE_SPECTRUM), PUBLIC, ALLOCATABLE, TARGET, SAVE ::
     .        SMESTL(:)

      INTEGER, PUBLIC, SAVE ::
     I NESTM1, NESTM2, NESTIM

      REAL(DP), PUBLIC, TARGET, ALLOCATABLE, SAVE ::
     R        ESTIMV(:,:), ESTIMS(:,:)

      REAL(DP), PUBLIC, TARGET, ALLOCATABLE, SAVE ::
     R          CEMETERYV(:,:), CEMETERYS(:,:)

C  NESTM1, REAL, VOLUME-AVERAGED TALLIES
      REAL(DP), PUBLIC, POINTER, SAVE ::
     R PDENA(:,:), PDENM(:,:), PDENI(:,:), PDENPH(:,:),
     R EDENA(:,:), EDENM(:,:), EDENI(:,:), EDENPH(:,:),

     R PAEL(:),    PAAT(:,:),  PAML(:,:),  PAIO(:,:),  PAPHT(:,:),
     R PAPL(:,:),
     R PMEL(:),    PMAT(:,:),  PMML(:,:),  PMIO(:,:),  PMPHT(:,:),
     R PMPL(:,:),
     R PIEL(:),    PIAT(:,:),  PIML(:,:),  PIIO(:,:),  PIPHT(:,:),
     R PIPL(:,:),
     R PPHEL(:),   PPHAT(:,:), PPHML(:,:), PPHIO(:,:), PPHPHT(:,:),
     R PPHPL(:,:),
     R RAEL(:,:),  RMEL(:,:),  RIEL(:,:),  RPHEL(:,:),
     R EAEL(:),  EAAT(:),  EAML(:),  EAIO(:),  EAPHT(:),  EAPL(:,:),
     R EMEL(:),  EMAT(:),  EMML(:),  EMIO(:),  EMPHT(:),  EMPL(:,:),
     R EIEL(:),  EIAT(:),  EIML(:),  EIIO(:),  EIPHT(:),  EIPL(:,:),
     R EPHEL(:), EPHAT(:), EPHML(:), EPHIO(:), EPHPHT(:), EPHPL(:,:),
c  additional (non-default) tallies: range: 57 --62. special treatment re scaling
     R ADDV(:,:),  COLV(:,:),  SNAPV(:,:),
     R COPV(:,:),  BGKV(:,:),  ALGV(:,:),
c  more recent tallies  63 --100
     R PGENA(:,:), PGENM(:,:), PGENI(:,:), PGENPH(:,:),
     R EGENA(:,:), EGENM(:,:), EGENI(:,:), EGENPH(:,:),
     R VGENA(:,:), VGENM(:,:), VGENI(:,:), VGENPH(:,:),
cdr from bulk to test particles, i.e.: primary bulk losses.
cdr PPPL (ok), MPPL_VEC (not available), EPPL (ok), EPEL (not available)
     R PPAT(:,:),  PPML(:,:),  PPIO(:,:),  PPPHT(:,:), PPPL(:,:),
cdr "direct" momentum source rates MPAT_VEC,..., MPPL_VEC etc:
cdr  missing (strictly: not needed inside eirene).
cdr These momentum tallies are currently available only in INFCOP: MPPL_COP,...
cdr and only in closed analytic form, not their sampled tally counterparts.
     R EPAT(:),    EPML(:),    EPIO(:),    EPPHT(:),   EPPL(:,:),
cdr test particle momentum density vectors (e.g. used for BGK iterations)
     R VXDENA(:,:), VXDENM(:,:), VXDENI(:,:), VXDENPH(:,:),
     R VYDENA(:,:), VYDENM(:,:), VYDENI(:,:), VYDENPH(:,:),
     R VZDENA(:,:), VZDENM(:,:), VZDENI(:,:), VZDENPH(:,:),
cdr momentum sources/sinks, from test particles A,M,I,PH to bulk particles PL
     R MAPL_VEC(:,:), MMPL_VEC(:,:), MIPL_VEC(:,:), MPHPL_VEC(:,:)

cdr  begin threadprivate here

c  POINTER FOR "A,M,I,PH"-UNIFIED SUBROUTINES
cdr added feb 22: pxpht, expht, pgenx, egenx, vgenx,
cdr               for unified treatment in subr. COLLIDE.f
      REAL(DP), PUBLIC, POINTER, SAVE ::
     R PDENX(:),  EDENX(:),
     R PXEL(:),   PXAT(:,:), PXML(:,:), PXIO(:,:),
     R PXPHT(:,:), PXPL(:,:),
     R EXEL(:),   EXAT(:),   EXML(:),   EXIO(:),
     R EXPHT(:),  EXPL(:,:),
     R VXDENX(:), VYDENX(:), VZDENX(:),
     R PGENX(:),  EGENX(:),  VGENX(:),
     R MXPL_VEC(:,:),
     R RXEL(:,:)  ! I think this should also be a "reflexive" tally,
                  ! 1D rather 2D array

c   Next: "reflexive" tallies for identical donor and target species:
c         e.g iatm --> iatm, etc.
cdr Used for pre-collision (collisional loss) terms.
cdr Remove unnecessary leading dimensions in these arrays
cdr Careful: changing dimension of arrays in pointer-target structure
cdr may be illegal code?
cdr MXX is not available (no global test particle momentum flux balances are done so far)
      REAL(DP), PUBLIC, POINTER, SAVE ::
     R PXX(:,:),  EXX(:)

#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP  THREADPRIVATE(PDENX,EDENX,PXEL,PXAT,PXML,PXIO,PXPHT,PXPL,
!$OMP& EXEL,EXAT,EXML,EXIO,EXPHT,EXPL,VXDENX,VYDENX,VZDENX,
!$OMP& PGENX,EGENX,VGENX,MXPL_VEC,RXEL,PXX,EXX)
#endif

C  NESTM2, REAL, SURFACE-AVERAGED TALLIES
      REAL(DP), PUBLIC, POINTER, SAVE ::
     R POTAT(:,:),
     R PRFAAT(:,:), PRFMAT(:,:), PRFIAT(:,:), PRFPHAT(:,:),
     R PRFPAT(:,:),
C
     R POTML(:,:),
     R PRFAML(:,:), PRFMML(:,:), PRFIML(:,:), PRFPHML(:,:),
     R PRFPML(:,:),
C
     R POTIO(:,:),
     R PRFAIO(:,:), PRFMIO(:,:), PRFIIO(:,:), PRFPHIO(:,:),
     R PRFPIO(:,:),
C
     R POTPHT(:,:),
     R PRFAPHT(:,:), PRFMPHT(:,:), PRFIPHT(:,:), PRFPHPHT(:,:),
     R PRFPPHT(:,:),
C
     R POTPL(:,:)
C
      REAL(DP), PUBLIC, POINTER, SAVE ::
     R EOTAT(:,:),
     R ERFAAT(:,:), ERFMAT(:,:), ERFIAT(:,:), ERFPHAT(:,:),
     R ERFPAT(:,:),
C
     R EOTML(:,:),
     R ERFAML(:,:), ERFMML(:,:), ERFIML(:,:), ERFPHML(:,:),
     R ERFPML(:,:),
C
     R EOTIO(:,:),
     R ERFAIO(:,:), ERFMIO(:,:), ERFIIO(:,:), ERFPHIO(:,:),
     R ERFPIO(:,:),
C
     R EOTPHT(:,:),
     R ERFAPHT(:,:), ERFMPHT(:,:), ERFIPHT(:,:), ERFPHPHT(:,:),
     R ERFPPHT(:,:),
C
     R EOTPL(:,:),
C  FULL MATRIX: SPUTTERED FLUXES RESOLVED BY INCIDENT TYPE
C               AND EMITTED TYPE AND SPECIES
     R SPTAAT(:,:), SPTMAT(:,:), SPTIAT(:,:), SPTPHAT(:,:),
     R SPTPAT(:,:),
     R SPTAML(:,:), SPTMML(:,:), SPTIML(:,:), SPTPHML(:,:),
     R SPTPML(:,:),
     R SPTAIO(:,:), SPTMIO(:,:), SPTIIO(:,:), SPTPHIO(:,:),
     R SPTPIO(:,:),
     R SPTAPHT(:,:), SPTMPHT(:,:), SPTIPHT(:,:), SPTPHPHT(:,:),
     R SPTPPHT(:,:),
     R SPTAPL(:,:), SPTMPL(:,:), SPTIPL(:,:), SPTPHPL(:,:),
     R SPTPPL(:,:),
! next: incident type: atoms, molecs., test ions, photons, bulk ions,
! but no emitted species index, only surface index
! analog to spttot, but: a,m,i,pl,ph, in tally name, incident type-resolved
     R sptatot(:), sptmtot(:), sptitot(:), sptphtot(:), sptpltot(:),
     R SPTTOT(:),
C
     R ADDS(:,:),  ALGS(:,:),
     R SPUMP(:,:)

! helper pointers for species resolved tallies
      REAL(DP), PUBLIC, POINTER ::
     R PAAT2(:,:), PAML2(:,:), PAIO2(:,:), PAPHT2(:,:), PAPL2(:,:),
     R PMAT2(:,:), PMML2(:,:), PMIO2(:,:), PMPHT2(:,:), PMPL2(:,:),
     R PIAT2(:,:), PIML2(:,:), PIIO2(:,:), PIPHT2(:,:), PIPL2(:,:),
     R PPHAT2(:,:), PPHML2(:,:), PPHIO2(:,:), PPHPHT2(:,:), PPHPL2(:,:)
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP  THREADPRIVATE(PAAT2,PAML2,PAIO2,PAPHT2,PAPL2,PMAT2,PMML2,PMIO2,
!$OMP& PMPHT2,PMPL2,PIAT2,PIML2,PIIO2,PIPHT2,PIPL2,PPHAT2,PPHML2,
!$OMP& PPHIO2,PPHPHT2,PPHPL2)
#endif

      REAL(DP), PUBLIC, POINTER ::
     R PRFAAT2(:,:), PRFMAT2(:,:), PRFIAT2(:,:), PRFPHAT2(:,:),
     R PRFAML2(:,:), PRFMML2(:,:), PRFIML2(:,:), PRFPHML2(:,:),
     R PRFAIO2(:,:), PRFMIO2(:,:), PRFIIO2(:,:), PRFPHIO2(:,:),
     R PRFAPHT2(:,:), PRFMPHT2(:,:), PRFIPHT2(:,:), PRFPHPHT2(:,:)
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP  THREADPRIVATE(PRFAAT2,PRFMAT2,PRFIAT2,PRFPHAT2,PRFAML2,
!$OMP& PRFMML2,PRFIML2,PRFPHML2,PRFAIO2,PRFMIO2,PRFIIO2,PRFPHIO2,
!$OMP& PRFAPHT2,PRFMPHT2,PRFIPHT2,PRFPHPHT2)
#endif

      REAL(DP), PUBLIC, POINTER ::
     R SPTAAT2(:,:), SPTMAT2(:,:), SPTIAT2(:,:), SPTPHAT2(:,:),
     R SPTPAT2(:,:), SPTAML2(:,:), SPTMML2(:,:), SPTIML2(:,:),
     R SPTPHML2(:,:), SPTPML2(:,:), SPTAIO2(:,:), SPTMIO2(:,:),
     R SPTIIO2(:,:), SPTPHIO2(:,:), SPTPIO2(:,:), SPTAPHT2(:,:),
     R SPTMPHT2(:,:), SPTIPHT2(:,:), SPTPHPHT2(:,:), SPTPPHT2(:,:),
     R SPTAPL2(:,:), SPTMPL2(:,:), SPTIPL2(:,:), SPTPHPL2(:,:),
     R SPTPPL2(:,:)
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP  THREADPRIVATE(SPTAAT2,SPTMAT2,SPTIAT2,SPTPHAT2,SPTPAT2,SPTAML2,
!$OMP& SPTMML2,SPTIML2,SPTPHML2,SPTPML2,SPTAIO2,SPTMIO2,SPTIIO2,
!$OMP& SPTPHIO2,SPTPIO2,SPTAPHT2,SPTMPHT2,SPTIPHT2,SPTPHPHT2,SPTPPHT2,
!$OMP& SPTAPL2,SPTMPL2,SPTIPL2,SPTPHPL2,SPTPPL2)
#endif

C  FROM HERE: NO POINTERS ?
      INTEGER, PUBLIC, ALLOCATABLE, SAVE ::
     I NFIRST(:), NADDV(:),
     I IRESC1(:), IRESC2(:),
     I NFRSTW(:), NADDW(:)

!  lower boundaries of species resolved tallies
      INTEGER, PUBLIC, SAVE :: LB_ATM, LB_MOL, LB_ION, LB_PHOT
      INTEGER, TARGET, SAVE :: NTSAR(20), NTWSAR(16)
      INTEGER, PUBLIC, POINTER, SAVE::
     I NTS_AA, NTS_MA, NTS_IA, NTS_PHA, NTS_PA,
     I NTS_AM, NTS_MM, NTS_IM, NTS_PHM, NTS_PM,
     I NTS_AI, NTS_MI, NTS_II, NTS_PHI, NTS_PI,
     I NTS_APH, NTS_MPH, NTS_IPH, NTS_PHPH, NTS_PPH
      INTEGER, PUBLIC, POINTER, SAVE::
     I NTWS_AA, NTWS_AM, NTWS_AI, NTWS_APH,
     I NTWS_MA, NTWS_MM, NTWS_MI, NTWS_MPH,
     I NTWS_IA, NTWS_IM, NTWS_II, NTWS_IPH,
     I NTWS_PHA, NTWS_PHM, NTWS_PHI, NTWS_PHPH

      LOGICAL, PUBLIC, TARGET, ALLOCATABLE, SAVE ::
     L LIVTALV(:), LIVTALS(:)
      LOGICAL, PUBLIC, TARGET, ALLOCATABLE, SAVE ::
     L LMISTALV(:), LMISTALS(:)
c  logical, for each volume-averaged tally.
c  either active tally (if true) or deactivated tally, no storage (if false)
      LOGICAL, PUBLIC, POINTER, SAVE ::
     L LPDENA, LPDENM, LPDENI, LPDENPH,
     L LEDENA, LEDENM, LEDENI, LEDENPH,
     L LPAEL,  LPAAT,  LPAML,  LPAIO,   LPAPHT,  LPAPL,
     L LPMEL,  LPMAT,  LPMML,  LPMIO,   LPMPHT,  LPMPL,
     L LPIEL,  LPIAT,  LPIML,  LPIIO,   LPIPHT,  LPIPL,
     L LPPHEL, LPPHAT, LPPHML, LPPHIO,  LPPHPHT, LPPHPL,

     L LEAEL,  LEAAT,  LEAML,  LEAIO,   LEAPHT,  LEAPL,
     L LEMEL,  LEMAT,  LEMML,  LEMIO,   LEMPHT,  LEMPL,
     L LEIEL,  LEIAT,  LEIML,  LEIIO,   LEIPHT,  LEIPL,
     L LEPHEL, LEPHAT, LEPHML, LEPHIO,  LEPHPHT, LEPHPL,
c  additional tallies
     L LADDV,  LCOLV,  LSNAPV,
     L LCOPV,  LBGKV,  LALGV,
c  generation (fluid) limit tallies
     L LPGENA, LPGENM, LPGENI, LPGENPH,
     L LEGENA, LEGENM, LEGENI, LEGENPH,
     L LVGENA, LVGENM, LVGENI, LVGENPH,
c  volumetric primary source (field particle) tallies
     L LPPAT,  LPPML,  LPPIO,  LPPPHT,  LPPPL,
     L LEPAT,  LEPML,  LEPIO,  LEPPHT,  LEPPL,
c  test particle flow velocity densities
     L LVXDENA, LVXDENM, LVXDENI, LVXDENPH,
     L LVYDENA, LVYDENM, LVYDENI, LVYDENPH,
     L LVZDENA, LVZDENM, LVZDENI, LVZDENPH,
c  parallel (to B field) momentum source tallies
     L LMAPL_VEC,  LMMPL_VEC,  LMIPL_VEC,  LMPHPL_VEC,
c  radiation tallies
     L LRAEL,  LRMEL,  LRIEL
cdr  ? next line: tbd.: also a pointer ?
      LOGICAL, PUBLIC, TARGET, SAVE :: LRPHEL

cdr  begin threadprivate here

c  POINTER FOR "A,M,I,PH"-UNIFIED SUBROUTINES
      LOGICAL, PUBLIC, POINTER, SAVE ::
     L LPDENX,  LEDENX,
     L LPXEL,   LPXAT,   LPXML,   LPXIO, LPXPHT, LPXPL,
     L LEXEL,   LEXAT,   LEXML,   LEXIO, LEXPHT, LEXPL,
     L LVXDENX, LVYDENX, LVZDENX,
     L LPGENX,  LEGENX,  LVGENX,
     L LMXPL_VEC,   LRXEL,   LPXX,    LEXX,
     L LSCX

      INTEGER, PUBLIC, SAVE :: NDXX, NDXXA, NDXXE,
     I NTS_PXATA, NTS_PXATE, NTS_PXMLA, NTS_PXMLE,
     I NTS_PXIOA, NTS_PXIOE, NTS_PXPHA, NTS_PXPHE,
     I NTS_PXPLA, NTS_PXPLE

#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP  THREADPRIVATE(LPDENX,LEDENX,LPXEL,LPXAT,LPXML,LPXIO,LPXPHT,LPXPL,
!$OMP& LEXEL,LEXAT,LEXML,LEXIO,LEXPHT,LEXPL,LVXDENX,LVYDENX,LVZDENX,
!$OMP& LPGENX,LEGENX,LVGENX,LMXPL_VEC,LRXEL,
!$OMP& LPXX,LEXX,LSCX,NDXX,NDXXA,NDXXE,NTS_PXATA,NTS_PXATE,NTS_PXMLA,
!$OMP& NTS_PXMLE,NTS_PXIOA,NTS_PXIOE,NTS_PXPHA,NTS_PXPHE,
!$OMP& NTS_PXPLA,NTS_PXPLE)
#endif

      LOGICAL, PUBLIC, POINTER, SAVE ::
     L LMSPDENA, LMSPDENM, LMSPDENI, LMSPDENPH,
     L LMSEDENA, LMSEDENM, LMSEDENI, LMSEDENPH,
     L LMSPAEL,  LMSPAAT,  LMSPAML,  LMSPAIO,   LMSPAPHT,  LMSPAPL,
     L LMSPMEL,  LMSPMAT,  LMSPMML,  LMSPMIO,   LMSPMPHT,  LMSPMPL,
     L LMSPIEL,  LMSPIAT,  LMSPIML,  LMSPIIO,   LMSPIPHT,  LMSPIPL,
     L LMSPPHEL, LMSPPHAT, LMSPPHML, LMSPPHIO,  LMSPPHPHT, LMSPPHPL,
     L LMSEAEL,  LMSEAAT,  LMSEAML,  LMSEAIO,   LMSEAPHT,  LMSEAPL,
     L LMSEMEL,  LMSEMAT,  LMSEMML,  LMSEMIO,   LMSEMPHT,  LMSEMPL,
     L LMSEIEL,  LMSEIAT,  LMSEIML,  LMSEIIO,   LMSEIPHT,  LMSEIPL,
     L LMSEPHEL, LMSEPHAT, LMSEPHML, LMSEPHIO,  LMSEPHPHT, LMSEPHPL,
     L LMSADDV,  LMSCOLV,  LMSSNAPV,
     L LMSCOPV,  LMSBGKV,  LMSALGV,
     L LMSPGENA, LMSPGENM, LMSPGENI, LMSPGENPH,
     L LMSEGENA, LMSEGENM, LMSEGENI, LMSEGENPH,
     L LMSVGENA, LMSVGENM, LMSVGENI, LMSVGENPH,
     L LMSPPAT,  LMSPPML,  LMSPPIO,  LMSPPPHT,  LMSPPPL,
     L LMSEPAT,  LMSEPML,  LMSEPIO,  LMSEPPHT,  LMSEPPL,
     L LMSVXDENA, LMSVXDENM, LMSVXDENI, LMSVXDENPH,
     L LMSVYDENA, LMSVYDENM, LMSVYDENI, LMSVYDENPH,
     L LMSVZDENA, LMSVZDENM, LMSVZDENI, LMSVZDENPH,
     L LMSMAPL_VEC,  LMSMMPL_VEC,  LMSMIPL_VEC,  LMSMPHPL_VEC,
     L LMSRAEL,  LMSRMEL,  LMSRIEL  !  ph tally still missing?
cdr  ? next line: tbd.: also a pointer ?
      LOGICAL, PUBLIC, TARGET, SAVE :: LMSRPHEL

c  logical, for each surface-averaged tally, particle flux.
c  either active tally (if true) or deactivated tally, no storage (if false)
      LOGICAL, PUBLIC, POINTER, SAVE ::
     L LPOTAT,
     L LPRFAAT, LPRFMAT, LPRFIAT, LPRFPHAT,
     L LPRFPAT,
C
     L LPOTML,
     L LPRFAML, LPRFMML, LPRFIML, LPRFPHML,
     L LPRFPML,
C
     L LPOTIO,
     L LPRFAIO, LPRFMIO, LPRFIIO, LPRFPHIO,
     L LPRFPIO,
C
     L LPOTPHT,
     L LPRFAPHT, LPRFMPHT, LPRFIPHT, LPRFPHPHT,
     L LPRFPPHT,
C
     L LPOTPL

      LOGICAL, PUBLIC, POINTER, SAVE ::
     L LMSPOTAT,
     L LMSPRFAAT, LMSPRFMAT, LMSPRFIAT, LMSPRFPHAT,
     L LMSPRFPAT,
C
     L LMSPOTML,
     L LMSPRFAML, LMSPRFMML, LMSPRFIML, LMSPRFPHML,
     L LMSPRFPML,
C
     L LMSPOTIO,
     L LMSPRFAIO, LMSPRFMIO, LMSPRFIIO, LMSPRFPHIO,
     L LMSPRFPIO,
C
     L LMSPOTPHT,
     L LMSPRFAPHT, LMSPRFMPHT, LMSPRFIPHT, LMSPRFPHPHT,
     L LMSPRFPPHT,
C
     L LMSPOTPL
C
c  logical, for each surface-averaged tally, energy flux.
c  either active tally (if true) or deactivated tally, no storage (if false)
      LOGICAL, PUBLIC, POINTER, SAVE ::
     L LEOTAT,
     L LERFAAT, LERFMAT, LERFIAT, LERFPHAT, LERFPAT,
C
     L LEOTML,
     L LERFAML, LERFMML, LERFIML, LERFPHML, LERFPML,
C
     L LEOTIO,
     L LERFAIO, LERFMIO, LERFIIO, LERFPHIO, LERFPIO,
C
     L LEOTPHT,
     L LERFAPHT, LERFMPHT, LERFIPHT, LERFPHPHT, LERFPPHT,
C
     L LEOTPL,
C
     L LSPTAAT,  LSPTMAT,  LSPTIAT,  LSPTPHAT,  LSPTPAT,
     L LSPTAML,  LSPTMML,  LSPTIML,  LSPTPHML,  LSPTPML,
     L LSPTAIO,  LSPTMIO,  LSPTIIO,  LSPTPHIO,  LSPTPIO,
     L LSPTAPHT, LSPTMPHT, LSPTIPHT, LSPTPHPHT, LSPTPPHT,
     L LSPTAPL,  LSPTMPL,  LSPTIPL,  LSPTPHPL,  LSPTPPL,
     L Lsptatot, Lsptmtot, Lsptitot, Lsptpltot, Lsptphtot,
     L LSPTTOT,

     L LADDS,  LALGS,
     L LSPUMP
C
      LOGICAL, PUBLIC, POINTER, SAVE ::
     L LMSEOTAT,
     L LMSERFAAT, LMSERFMAT, LMSERFIAT, LMSERFPHAT, LMSERFPAT,
C
     L LMSEOTML,
     L LMSERFAML, LMSERFMML, LMSERFIML, LMSERFPHML, LMSERFPML,
C
     L LMSEOTIO,
     L LMSERFAIO, LMSERFMIO, LMSERFIIO, LMSERFPHIO, LMSERFPIO,
C
     L LMSEOTPHT,
     L LMSERFAPHT, LMSERFMPHT, LMSERFIPHT, LMSERFPHPHT, LMSERFPPHT,
C
     L LMSEOTPL,
C
     L LMSSPTAAT,  LMSSPTMAT,  LMSSPTIAT,  LMSSPTPHAT,  LMSSPTPAT,
     L LMSSPTAML,  LMSSPTMML,  LMSSPTIML,  LMSSPTPHML,  LMSSPTPML,
     L LMSSPTAIO,  LMSSPTMIO,  LMSSPTIIO,  LMSSPTPHIO,  LMSSPTPIO,
     L LMSSPTAPHT, LMSSPTMPHT, LMSSPTIPHT, LMSSPTPHPHT, LMSSPTPPHT,
     L LMSSPTAPL,  LMSSPTMPL,  LMSSPTIPL,  LMSSPTPHPL,  LMSSPTPPL,
     L LMSSPTTOT,
     L Lmssptatot, Lmssptmtot, Lmssptitot, Lmssptpltot, Lmssptphtot,
     L LMSADDS,  LMSALGS,
     L LMSSPUMP

!  DECLARATION AS TARGET ARRAYS FOR POINTERS USED BY UNIFIED SUBROUTINES
      LOGICAL, PUBLIC, TARGET, SAVE :: LEA, LEM, LEIO, LEPH

!  POINTER FOR "A,M,I,PH"-UNIFIED SUBROUTINES: ENERGY RATE TALLIES
      LOGICAL, PUBLIC, POINTER, SAVE :: LEX
C
#if ( defined(USE_OPENMP) || defined(USE_EXT_OPENMP) )
!$OMP  THREADPRIVATE(LEX)
#endif
C


C  PRIVATE-TALLY OPENMP SCHEME (USE_OPENMP, internal parallel region):
C  ESTV/ESTS/CEMV/CEMS point to the tally storage owned by the calling
C  thread. The master thread points them to ESTIMV/ESTIMS/CEMETERYV/S;
C  every other thread allocates its own copy (EIRENE_ALLOC_CESTIM_THREAD).
C  All tally pointers below are associated with the thread's own storage,
C  so scoring needs no atomics. Thread copies are summed into ESTIMV/ESTIMS
C  after each stratum (EIRENE_REDUCE_TALLIES_OPENMP in eirmod_openmp).
C  Compile with -DEIRENE_SHARED_TALLIES to restore the old shared/atomic scheme.
      REAL(DP), PUBLIC, POINTER, SAVE ::
     R        ESTV(:,:) => NULL(), ESTS(:,:) => NULL(),
     R        CEMV(:,:) => NULL(), CEMS(:,:) => NULL()
C  LOWN_EST: set only by non-master threads once they own their copy
C  (never set on the master, so it cannot leak into other threads).
      LOGICAL, SAVE :: LOWN_EST = .FALSE.
#if ( defined(USE_OPENMP) && !defined(USE_EXT_OPENMP) && !defined(EIRENE_SHARED_TALLIES) )
!$OMP  THREADPRIVATE(ESTV,ESTS,CEMV,CEMS,LOWN_EST)
!$OMP  THREADPRIVATE(PDENA,PDENM,PDENI,PDENPH,EDENA,EDENM,EDENI,EDENPH,
!$OMP& PAEL,PAAT,PAML,PAIO,PAPHT,PAPL,PMEL,PMAT,PMML,PMIO,PMPHT,PMPL,
!$OMP& PIEL,PIAT,PIML,PIIO,PIPHT,PIPL,PPHEL,PPHAT,PPHML,PPHIO,PPHPHT,
!$OMP& PPHPL,EAEL,EAAT,EAML,EAIO,EAPHT,EAPL,EMEL,EMAT,EMML,EMIO,EMPHT,
!$OMP& EMPL,EIEL,EIAT,EIML,EIIO,EIPHT,EIPL,EPHEL,EPHAT,EPHML,EPHIO,
!$OMP& EPHPHT,EPHPL,ADDV,COLV,SNAPV,COPV,BGKV,ALGV,PGENA,PGENM,PGENI,
!$OMP& PGENPH,EGENA,EGENM,EGENI,EGENPH,VGENA,VGENM,VGENI,VGENPH,PPAT,
!$OMP& PPML,PPIO,PPPHT,PPPL,EPAT,EPML,EPIO,EPPHT,EPPL,VXDENA,VXDENM,
!$OMP& VXDENI,VXDENPH,VYDENA,VYDENM,VYDENI,VYDENPH,VZDENA,VZDENM,
!$OMP& VZDENI,VZDENPH,MAPL_VEC,MMPL_VEC,MIPL_VEC,MPHPL_VEC,RAEL,RMEL,
!$OMP& RIEL,RPHEL,POTAT,PRFAAT,PRFMAT,PRFIAT,PRFPHAT,PRFPAT,POTML,
!$OMP& PRFAML,PRFMML,PRFIML,PRFPHML,PRFPML,POTIO,PRFAIO,PRFMIO,PRFIIO,
!$OMP& PRFPHIO,PRFPIO,POTPHT,PRFAPHT,PRFMPHT,PRFIPHT,PRFPHPHT,PRFPPHT,
!$OMP& POTPL,EOTAT,ERFAAT,ERFMAT,ERFIAT,ERFPHAT,ERFPAT,EOTML,ERFAML,
!$OMP& ERFMML,ERFIML,ERFPHML,ERFPML,EOTIO,ERFAIO,ERFMIO,ERFIIO,ERFPHIO,
!$OMP& ERFPIO,EOTPHT,ERFAPHT,ERFMPHT,ERFIPHT,ERFPHPHT,ERFPPHT,EOTPL,
!$OMP& SPTAAT,SPTMAT,SPTIAT,SPTPHAT,SPTPAT,SPTAML,SPTMML,SPTIML,
!$OMP& SPTPHML,SPTPML,SPTAIO,SPTMIO,SPTIIO,SPTPHIO,SPTPIO,SPTAPHT,
!$OMP& SPTMPHT,SPTIPHT,SPTPHPHT,SPTPPHT,SPTAPL,SPTMPL,SPTIPL,SPTPHPL,
!$OMP& SPTPPL,SPTATOT,SPTMTOT,SPTITOT,SPTPHTOT,SPTPLTOT,SPTTOT,ADDS,
!$OMP& ALGS,SPUMP)
#endif

      CONTAINS


      SUBROUTINE EIRENE_ALLOC_CESTIM(ICAL)

      INTEGER, INTENT(IN) :: ICAL

      IF (ICAL == 1) THEN

        IF (ALLOCATED(LIVTALV)) RETURN

        ALLOCATE (LIVTALV(NTALV))
        ALLOCATE (LIVTALS(NTALS))
        ALLOCATE (LMISTALV(NTALV))
        ALLOCATE (LMISTALS(NTALS))

        ALLOCATE (NFIRST(NTALV))
        ALLOCATE (NADDV(NTALV))
        ALLOCATE (IRESC1(NTALV))
        ALLOCATE (IRESC2(NTALV))
        ALLOCATE (NFRSTW(NTALS))
        ALLOCATE (NADDW(NTALS))

        WRITE (IUNMEM,'(A,T25,I15)')
     .      ' CESTIM(1) ',4*(NTALV+NTALS) + (4*NTALV+2*NTALS)*4

      ELSE IF (ICAL == 2) THEN

        IF (ALLOCATED(ESTIMV)) THEN
          ESTV => ESTIMV
          ESTS => ESTIMS
          CEMV => CEMETERYV
          CEMS => CEMETERYS
          RETURN
        END IF

        NESTM1=NVOLTL*NRTAL
        NESTM2=NSRFTL*NLMPGS
        NESTIM=NESTM1+NESTM2

        ALLOCATE (ESTIMV(NVOLTL,NRTAL))
        ALLOCATE (ESTIMS(NSRFTL,NLMPGS))

        ALLOCATE (CEMETERYV(0:0,NRTAL))
        ALLOCATE (CEMETERYS(0:0,NLMPGS))

        ESTV => ESTIMV
        ESTS => ESTIMS
        CEMV => CEMETERYV
        CEMS => CEMETERYS

        WRITE (IUNMEM,'(A,T25,I15)')
     .      ' CESTIM(2) ',(NESTIM+NRTAL+NLMPGS)*8

      END IF

      CALL EIRENE_INIT_CESTIM(ICAL)

      RETURN
      END SUBROUTINE EIRENE_ALLOC_CESTIM


      SUBROUTINE EIRENE_ASSOCIATE_CESTIM

C  VOLUME-AVERAGED TALLIES:
C     if tally is active in this run     : Pointer to allocatable array ESTIMV
C     if tally is deactivated in this run: Pointer to CEMETERYV

      IF (LPDENA) THEN
        PDENA => ESTV(NADDV(1)+1:NADDV(2),:)
      ELSE
        PDENA => CEMV(0:0,:)
      END IF
      IF (LPDENM) THEN
        PDENM => ESTV(NADDV(2)+1:NADDV(3),:)
      ELSE
        PDENM => CEMV(0:0,:)
      END IF
      IF (LPDENI) THEN
        PDENI => ESTV(NADDV(3)+1:NADDV(4),:)
      ELSE
        PDENI => CEMV(0:0,:)
      END IF
      IF (LPDENPH) THEN
        PDENPH => ESTV(NADDV(4)+1:NADDV(5),:)
      ELSE
        PDENPH => CEMV(0:0,:)
      END IF

      IF (LEDENA) THEN
        EDENA => ESTV(NADDV(5)+1:NADDV(6),:)
      ELSE
        EDENA => CEMV(0:0,:)
      END IF
      IF (LEDENM) THEN
        EDENM => ESTV(NADDV(6)+1:NADDV(7),:)
      ELSE
        EDENM => CEMV(0:0,:)
      END IF
      IF (LEDENI) THEN
        EDENI => ESTV(NADDV(7)+1:NADDV(8),:)
      ELSE
        EDENI => CEMV(0:0,:)
      END IF
      IF (LEDENPH) THEN
        EDENPH => ESTV(NADDV(8)+1:NADDV(9),:)
      ELSE
        EDENPH => CEMV(0:0,:)
      END IF

      IF (LPAEL) THEN
cdr  1D tally no. 9. Here: naddv(9)+1 = naddv(10)
cdr     PAEL => ESTV(NADDV(9)+1:NADDV(10),:), but this target has rank 1 only.
        PAEL => ESTV(NADDV(9)+1,:)
      ELSE
        PAEL => CEMV(0,:)
      END IF
      IF (LPAAT) THEN
        PAAT => ESTV(NADDV(10)+1:NADDV(11),:)
      ELSE
        PAAT => CEMV(0:0,:)
      END IF
      IF (LPAML) THEN
        PAML => ESTV(NADDV(11)+1:NADDV(12),:)
      ELSE
        PAML => CEMV(0:0,:)
      END IF
      IF (LPAIO) THEN
        PAIO => ESTV(NADDV(12)+1:NADDV(13),:)
      ELSE
        PAIO => CEMV(0:0,:)
      END IF
      IF (LPAPHT) THEN
        PAPHT => ESTV(NADDV(13)+1:NADDV(14),:)
      ELSE
        PAPHT => CEMV(0:0,:)
      END IF
      IF (LPAPL) THEN
        PAPL => ESTV(NADDV(14)+1:NADDV(15),:)
      ELSE
        PAPL => CEMV(0:0,:)
      END IF

      IF (LPMEL) THEN
        PMEL => ESTV(NADDV(16),:)
      ELSE
        PMEL => CEMV(0,:)
      END IF
      IF (LPMAT) THEN
        PMAT => ESTV(NADDV(16)+1:NADDV(17),:)
      ELSE
        PMAT => CEMV(0:0,:)
      END IF
      IF (LPMML) THEN
        PMML => ESTV(NADDV(17)+1:NADDV(18),:)
      ELSE
        PMML => CEMV(0:0,:)
      END IF
      IF (LPMIO) THEN
        PMIO => ESTV(NADDV(18)+1:NADDV(19),:)
      ELSE
        PMIO => CEMV(0:0,:)
      END IF
      IF (LPMPHT) THEN
        PMPHT => ESTV(NADDV(19)+1:NADDV(20),:)
      ELSE
        PMPHT => CEMV(0:0,:)
      END IF
      IF (LPMPL) THEN
        PMPL => ESTV(NADDV(20)+1:NADDV(21),:)
      ELSE
        PMPL => CEMV(0:0,:)
      END IF

      IF (LPIEL) THEN
        PIEL => ESTV(NADDV(22),:)
      ELSE
        PIEL => CEMV(0,:)
      END IF
      IF (LPIAT) THEN
        PIAT => ESTV(NADDV(22)+1:NADDV(23),:)
      ELSE
        PIAT => CEMV(0:0,:)
      END IF
      IF (LPIML) THEN
        PIML => ESTV(NADDV(23)+1:NADDV(24),:)
      ELSE
        PIML => CEMV(0:0,:)
      END IF
      IF (LPIIO) THEN
        PIIO => ESTV(NADDV(24)+1:NADDV(25),:)
      ELSE
        PIIO => CEMV(0:0,:)
      END IF
      IF (LPIPHT) THEN
        PIPHT => ESTV(NADDV(25)+1:NADDV(26),:)
      ELSE
        PIPHT => CEMV(0:0,:)
      END IF
      IF (LPIPL) THEN
        PIPL => ESTV(NADDV(26)+1:NADDV(27),:)
      ELSE
        PIPL => CEMV(0:0,:)
      END IF

      IF (LPPHEL) THEN
        PPHEL => ESTV(NADDV(28),:)
      ELSE
        PPHEL => CEMV(0,:)
      END IF
      IF (LPPHAT) THEN
        PPHAT => ESTV(NADDV(28)+1:NADDV(29),:)
      ELSE
        PPHAT => CEMV(0:0,:)
      END IF
      IF (LPPHML) THEN
        PPHML => ESTV(NADDV(29)+1:NADDV(30),:)
      ELSE
        PPHML => CEMV(0:0,:)
      END IF
      IF (LPPHIO) THEN
        PPHIO => ESTV(NADDV(30)+1:NADDV(31),:)
      ELSE
        PPHIO => CEMV(0:0,:)
      END IF
      IF (LPPHPHT) THEN
        PPHPHT => ESTV(NADDV(31)+1:NADDV(32),:)
      ELSE
        PPHPHT => CEMV(0:0,:)
      END IF
      IF (LPPHPL) THEN
        PPHPL => ESTV(NADDV(32)+1:NADDV(33),:)
      ELSE
        PPHPL => CEMV(0:0,:)
      END IF

      IF (LEAEL) THEN
cdr  1D tally no. 33. Here: naddv(33)+1 = naddv(34)
cdr     EAEL => ESTV(NADDV(33)+1:NADDV(34),:), but this target has rank 1 only.
        EAEL => ESTV(NADDV(33)+1,:)
      ELSE
        EAEL => CEMV(0,:)
      END IF
      IF (LEAAT) THEN
        EAAT => ESTV(NADDV(35),:)
      ELSE
        EAAT => CEMV(0,:)
      END IF
      IF (LEAML) THEN
        EAML => ESTV(NADDV(36),:)
      ELSE
        EAML => CEMV(0,:)
      END IF
      IF (LEAIO) THEN
        EAIO => ESTV(NADDV(37),:)
      ELSE
        EAIO => CEMV(0,:)
      END IF
      IF (LEAPHT) THEN
        EAPHT => ESTV(NADDV(38),:)
      ELSE
        EAPHT => CEMV(0,:)
      END IF
      IF (LEAPL) THEN
        EAPL => ESTV(NADDV(38)+1:NADDV(39),:)
      ELSE
        EAPL => CEMV(0:0,:)
      END IF

      IF (LEMEL) THEN
        EMEL => ESTV(NADDV(40),:)
      ELSE
        EMEL => CEMV(0,:)
      END IF
      IF (LEMAT) THEN
        EMAT => ESTV(NADDV(41),:)
      ELSE
        EMAT => CEMV(0,:)
      END IF
      IF (LEMML) THEN
        EMML => ESTV(NADDV(42),:)
      ELSE
        EMML => CEMV(0,:)
      END IF
      IF (LEMIO) THEN
        EMIO => ESTV(NADDV(43),:)
      ELSE
        EMIO => CEMV(0,:)
      END IF
      IF (LEMPHT) THEN
        EMPHT => ESTV(NADDV(44),:)
      ELSE
        EMPHT => CEMV(0,:)
      END IF
      IF (LEMPL) THEN
        EMPL => ESTV(NADDV(44)+1:NADDV(45),:)
      ELSE
        EMPL => CEMV(0:0,:)
      END IF

      IF (LEIEL) THEN
        EIEL => ESTV(NADDV(46),:)
      ELSE
        EIEL => CEMV(0,:)
      END IF
      IF (LEIAT) THEN
        EIAT => ESTV(NADDV(47),:)
      ELSE
        EIAT => CEMV(0,:)
      END IF
      IF (LEIML) THEN
        EIML => ESTV(NADDV(48),:)
      ELSE
        EIML => CEMV(0,:)
      END IF
      IF (LEIIO) THEN
        EIIO => ESTV(NADDV(49),:)
      ELSE
        EIIO => CEMV(0,:)
      END IF
      IF (LEIPHT) THEN
        EIPHT => ESTV(NADDV(50),:)
      ELSE
        EIPHT => CEMV(0,:)
      END IF
      IF (LEIPL) THEN
        EIPL => ESTV(NADDV(50)+1:NADDV(51),:)
      ELSE
        EIPL => CEMV(0:0,:)
      END IF

      IF (LEPHEL) THEN
        EPHEL => ESTV(NADDV(52),:)
      ELSE
        EPHEL => CEMV(0,:)
      END IF
      IF (LEPHAT) THEN
        EPHAT => ESTV(NADDV(53),:)
      ELSE
        EPHAT => CEMV(0,:)
      END IF
      IF (LEPHML) THEN
        EPHML => ESTV(NADDV(54),:)
      ELSE
        EPHML => CEMV(0,:)
      END IF
      IF (LEPHIO) THEN
        EPHIO => ESTV(NADDV(55),:)
      ELSE
        EPHIO => CEMV(0,:)
      END IF
      IF (LEPHPHT) THEN
        EPHPHT => ESTV(NADDV(56),:)
      ELSE
        EPHPHT => CEMV(0,:)
      END IF
      IF (LEPHPL) THEN
        EPHPL => ESTV(NADDV(56)+1:NADDV(57),:)
      ELSE
        EPHPL => CEMV(0:0,:)
      END IF

      IF (LADDV) THEN
c  ntala =57
        ADDV => ESTV(NADDV(NTALA)+1:NADDV(NTALA+1),:)
      ELSE
        ADDV => CEMV(0:0,:)
      END IF
      IF (LCOLV) THEN
c  ntalc =58
        COLV => ESTV(NADDV(NTALC)+1:NADDV(NTALC+1),:)
      ELSE
        COLV => CEMV(0:0,:)
      END IF
      IF (LSNAPV) THEN
c  ntalt =59
        SNAPV => ESTV(NADDV(NTALT)+1:NADDV(NTALT+1),:)
      ELSE
        SNAPV => CEMV(0:0,:)
      END IF
      IF (LCOPV) THEN
c  ntalm =60
        COPV => ESTV(NADDV(NTALM)+1:NADDV(NTALM+1),:)
      ELSE
        COPV => CEMV(0:0,:)
      END IF
      IF (LBGKV) THEN
c  ntalb =61
        BGKV => ESTV(NADDV(NTALB)+1:NADDV(NTALB+1),:)
      ELSE
        BGKV => CEMV(0:0,:)
      END IF
      IF (LALGV) THEN
c  ntalr =62
        ALGV => ESTV(NADDV(NTALR)+1:NADDV(NTALR+1),:)
      ELSE
        ALGV => CEMV(0:0,:)
      END IF

      IF (LPGENA) THEN
        PGENA => ESTV(NADDV(63)+1:NADDV(64),:)
      ELSE
        PGENA => CEMV(0:0,:)
      END IF
      IF (LPGENM) THEN
        PGENM => ESTV(NADDV(64)+1:NADDV(65),:)
      ELSE
        PGENM => CEMV(0:0,:)
      END IF
      IF (LPGENI) THEN
        PGENI => ESTV(NADDV(65)+1:NADDV(66),:)
      ELSE
        PGENI => CEMV(0:0,:)
      END IF
      IF (LPGENPH) THEN
        PGENPH => ESTV(NADDV(66)+1:NADDV(67),:)
      ELSE
        PGENPH => CEMV(0:0,:)
      END IF
      IF (LEGENA) THEN
        EGENA => ESTV(NADDV(67)+1:NADDV(68),:)
      ELSE
        EGENA => CEMV(0:0,:)
      END IF
      IF (LEGENM) THEN
        EGENM => ESTV(NADDV(68)+1:NADDV(69),:)
      ELSE
        EGENM => CEMV(0:0,:)
      END IF
      IF (LEGENI) THEN
        EGENI => ESTV(NADDV(69)+1:NADDV(70),:)
      ELSE
        EGENI => CEMV(0:0,:)
      END IF
      IF (LEGENPH) THEN
        EGENPH => ESTV(NADDV(70)+1:NADDV(71),:)
      ELSE
        EGENPH => CEMV(0:0,:)
      END IF
      IF (LVGENA) THEN
        VGENA => ESTV(NADDV(71)+1:NADDV(72),:)
      ELSE
        VGENA => CEMV(0:0,:)
      END IF
      IF (LVGENM) THEN
        VGENM => ESTV(NADDV(72)+1:NADDV(73),:)
      ELSE
        VGENM => CEMV(0:0,:)
      END IF
      IF (LVGENI) THEN
        VGENI => ESTV(NADDV(73)+1:NADDV(74),:)
      ELSE
        VGENI => CEMV(0:0,:)
      END IF
      IF (LVGENPH) THEN
        VGENPH => ESTV(NADDV(74)+1:NADDV(75),:)
      ELSE
        VGENPH => CEMV(0:0,:)
      END IF

      IF (LPPAT) THEN
        PPAT => ESTV(NADDV(75)+1:NADDV(76),:)
      ELSE
        PPAT => CEMV(0:0,:)
      END IF
      IF (LPPML) THEN
        PPML => ESTV(NADDV(76)+1:NADDV(77),:)
      ELSE
        PPML => CEMV(0:0,:)
      END IF
      IF (LPPIO) THEN
        PPIO => ESTV(NADDV(77)+1:NADDV(78),:)
      ELSE
        PPIO => CEMV(0:0,:)
      END IF
      IF (LPPPHT) THEN
        PPPHT => ESTV(NADDV(78)+1:NADDV(79),:)
      ELSE
        PPPHT => CEMV(0:0,:)
      END IF
      IF (LPPPL) THEN
        PPPL => ESTV(NADDV(79)+1:NADDV(80),:)
      ELSE
        PPPL => CEMV(0:0,:)
      END IF
cdr:  here should come the missing ppel tally?
cdr   naddv(80)+1:naddv(81)

      IF (LEPAT) THEN
        EPAT => ESTV(NADDV(81),:)
      ELSE
        EPAT => CEMV(0,:)
      END IF
      IF (LEPML) THEN
        EPML => ESTV(NADDV(82),:)
      ELSE
        EPML => CEMV(0,:)
      END IF
      IF (LEPIO) THEN
        EPIO => ESTV(NADDV(83),:)
      ELSE
        EPIO => CEMV(0,:)
      END IF
      IF (LEPPHT) THEN
        EPPHT => ESTV(NADDV(84),:)
      ELSE
        EPPHT => CEMV(0,:)
      END IF
      IF (LEPPL) THEN
        EPPL => ESTV(NADDV(84)+1:NADDV(85),:)
      ELSE
        EPPL => CEMV(0:0,:)
      END IF
cdr:  here we would put epel tally. E.g. electron energy source
cdr:  from recombination processes RC

      IF (LVXDENA) THEN
        VXDENA => ESTV(NADDV(85)+1:NADDV(86),:)
      ELSE
        VXDENA => CEMV(0:0,:)
      END IF
      IF (LVXDENM) THEN
        VXDENM => ESTV(NADDV(86)+1:NADDV(87),:)
      ELSE
        VXDENM => CEMV(0:0,:)
      END IF
      IF (LVXDENI) THEN
        VXDENI => ESTV(NADDV(87)+1:NADDV(88),:)
      ELSE
        VXDENI => CEMV(0:0,:)
      END IF
      IF (LVXDENPH) THEN
        VXDENPH => ESTV(NADDV(88)+1:NADDV(89),:)
      ELSE
        VXDENPH => CEMV(0:0,:)
      END IF
      IF (LVYDENA) THEN
        VYDENA => ESTV(NADDV(89)+1:NADDV(90),:)
      ELSE
        VYDENA => CEMV(0:0,:)
      END IF
      IF (LVYDENM) THEN
        VYDENM => ESTV(NADDV(90)+1:NADDV(91),:)
      ELSE
        VYDENM => CEMV(0:0,:)
      END IF
      IF (LVYDENI) THEN
        VYDENI => ESTV(NADDV(91)+1:NADDV(92),:)
      ELSE
        VYDENI => CEMV(0:0,:)
      END IF
      IF (LVYDENPH) THEN
        VYDENPH => ESTV(NADDV(92)+1:NADDV(93),:)
      ELSE
        VYDENPH => CEMV(0:0,:)
      END IF
      IF (LVZDENA) THEN
        VZDENA => ESTV(NADDV(93)+1:NADDV(94),:)
      ELSE
        VZDENA => CEMV(0:0,:)
      END IF
      IF (LVZDENM) THEN
        VZDENM => ESTV(NADDV(94)+1:NADDV(95),:)
      ELSE
        VZDENM => CEMV(0:0,:)
      END IF
      IF (LVZDENI) THEN
        VZDENI => ESTV(NADDV(95)+1:NADDV(96),:)
      ELSE
        VZDENI => CEMV(0:0,:)
      END IF
      IF (LVZDENPH) THEN
        VZDENPH => ESTV(NADDV(96)+1:NADDV(97),:)
      ELSE
        VZDENPH => CEMV(0:0,:)
      END IF
      IF (LMAPL_VEC) THEN
        MAPL_VEC => ESTV(NADDV(97)+1:NADDV(98),:)
      ELSE
        MAPL_VEC => CEMV(0:0,:)
      END IF
      IF (LMMPL_VEC) THEN
        MMPL_VEC => ESTV(NADDV(98)+1:NADDV(99),:)
      ELSE
        MMPL_VEC => CEMV(0:0,:)
      END IF
      IF (LMIPL_VEC) THEN
        MIPL_VEC => ESTV(NADDV(99)+1:NADDV(100),:)
      ELSE
        MIPL_VEC => CEMV(0:0,:)
      END IF
      IF (LMPHPL_VEC) THEN
        MPHPL_VEC => ESTV(NADDV(100)+1:NADDV(101),:)
      ELSE
        MPHPL_VEC => CEMV(0:0,:)
      END IF
      IF (LRAEL) THEN
        RAEL => ESTV(NADDV(101)+1:NADDV(102),:)
      ELSE
        RAEL => CEMV(0:0,:)
      END IF
      IF (LRMEL) THEN
        RMEL => ESTV(NADDV(102)+1:NADDV(103),:)
      ELSE
        RMEL => CEMV(0:0,:)
      END IF
      IF (LRIEL) THEN
!pb   I would have expected the compiler to find the length of
!pb   array ESTIMV automatically but ifort version 12.0.4 does not
!       RIEL => ESTV(NADDV(103)+1: ,:)
        RIEL => ESTV(NADDV(103)+1:NVOLTL ,:)
cdr     RIEL => ESTV(NADDV(103)+1:NADDV(104),:)  ! Clearer.
cdr Instead check: nvoltl=naddv(104) for consistency?
      ELSE
        RIEL => CEMV(0:0,:)
      END IF
      RPHEL => CEMV(0:0,:)

C  SURFACE-AVERAGED TALLIES:
cdr particle currents, outgoing, atoms, wrt. surface normal
C     if tally is active in this run     : Pointer to allocatable array ESTIMS
C     if tally is deactivated in this run: Pointer to CEMETERYS
      IF (LPOTAT) THEN
        POTAT => ESTS(1:NADDW(2),:)
      ELSE
        POTAT => CEMS(0:0,:)
      END IF
cdr particle currents, ingoing, atoms, wrt. surface normal
      IF (LPRFAAT) THEN
        PRFAAT => ESTS(NADDW(2)+1:NADDW(3),:)
      ELSE
        PRFAAT => CEMS(0:0,:)
      END IF
      IF (LPRFMAT) THEN
        PRFMAT => ESTS(NADDW(3)+1:NADDW(4),:)
      ELSE
        PRFMAT => CEMS(0:0,:)
      END IF
      IF (LPRFIAT) THEN
        PRFIAT => ESTS(NADDW(4)+1:NADDW(5),:)
      ELSE
        PRFIAT => CEMS(0:0,:)
      END IF
      IF (LPRFPHAT) THEN
        PRFPHAT => ESTS(NADDW(5)+1:NADDW(6),:)
      ELSE
        PRFPHAT => CEMS(0:0,:)
      END IF
      IF (LPRFPAT) THEN
        PRFPAT => ESTS(NADDW(6)+1:NADDW(7),:)
      ELSE
        PRFPAT => CEMS(0:0,:)
      END IF
C
      IF (LPOTML) THEN
        POTML => ESTS(NADDW(7)+1:NADDW(8),:)
      ELSE
        POTML => CEMS(0:0,:)
      END IF

      IF (LPRFAML) THEN
        PRFAML => ESTS(NADDW(8)+1:NADDW(9),:)
      ELSE
        PRFAML => CEMS(0:0,:)
      END IF
      IF (LPRFMML) THEN
        PRFMML => ESTS(NADDW(9)+1:NADDW(10),:)
      ELSE
        PRFMML => CEMS(0:0,:)
      END IF
      IF (LPRFIML) THEN
        PRFIML => ESTS(NADDW(10)+1:NADDW(11),:)
      ELSE
        PRFIML => CEMS(0:0,:)
      END IF
      IF (LPRFPHML) THEN
        PRFPHML => ESTS(NADDW(11)+1:NADDW(12),:)
      ELSE
        PRFPHML => CEMS(0:0,:)
      END IF
      IF (LPRFPML) THEN
        PRFPML => ESTS(NADDW(12)+1:NADDW(13),:)
      ELSE
        PRFPML => CEMS(0:0,:)
      END IF
C
      IF (LPOTIO) THEN
        POTIO => ESTS(NADDW(13)+1:NADDW(14),:)
      ELSE
        POTIO => CEMS(0:0,:)
      END IF

      IF (LPRFAIO) THEN
        PRFAIO => ESTS(NADDW(14)+1:NADDW(15),:)
      ELSE
        PRFAIO => CEMS(0:0,:)
      END IF
      IF (LPRFMIO) THEN
        PRFMIO => ESTS(NADDW(15)+1:NADDW(16),:)
      ELSE
        PRFMIO => CEMS(0:0,:)
      END IF
      IF (LPRFIIO) THEN
        PRFIIO => ESTS(NADDW(16)+1:NADDW(17),:)
      ELSE
        PRFIIO => CEMS(0:0,:)
      END IF
      IF (LPRFPHIO) THEN
        PRFPHIO => ESTS(NADDW(17)+1:NADDW(18),:)
      ELSE
        PRFPHIO => CEMS(0:0,:)
      END IF
      IF (LPRFPIO) THEN
        PRFPIO => ESTS(NADDW(18)+1:NADDW(19),:)
      ELSE
        PRFPIO => CEMS(0:0,:)
      END IF
C
      IF (LPOTPHT) THEN
        POTPHT => ESTS(NADDW(19)+1:NADDW(20),:)
      ELSE
        POTPHT => CEMS(0:0,:)
      END IF

      IF (LPRFAPHT) THEN
        PRFAPHT => ESTS(NADDW(20)+1:NADDW(21),:)
      ELSE
        PRFAPHT => CEMS(0:0,:)
      END IF
      IF (LPRFMPHT) THEN
        PRFMPHT => ESTS(NADDW(21)+1:NADDW(22),:)
      ELSE
        PRFMPHT => CEMS(0:0,:)
      END IF
      IF (LPRFIPHT) THEN
        PRFIPHT => ESTS(NADDW(22)+1:NADDW(23),:)
      ELSE
        PRFIPHT => CEMS(0:0,:)
      END IF
      IF (LPRFPHPHT) THEN
        PRFPHPHT => ESTS(NADDW(23)+1:NADDW(24),:)
      ELSE
        PRFPHPHT => CEMS(0:0,:)
      END IF
      IF (LPRFPPHT) THEN
        PRFPPHT => ESTS(NADDW(24)+1:NADDW(25),:)
      ELSE
        PRFPPHT => CEMS(0:0,:)
      END IF
C
      IF (LPOTPL) THEN
        POTPL => ESTS(NADDW(25)+1:NADDW(26),:)
      ELSE
        POTPL => CEMS(0:0,:)
      END IF
C
      IF (LEOTAT) THEN
        EOTAT => ESTS(NADDW(26)+1:NADDW(27),:)
      ELSE
        EOTAT => CEMS(0:0,:)
      END IF

      IF (LERFAAT) THEN
        ERFAAT => ESTS(NADDW(27)+1:NADDW(28),:)
      ELSE
        ERFAAT => CEMS(0:0,:)
      END IF
      IF (LERFMAT) THEN
        ERFMAT => ESTS(NADDW(28)+1:NADDW(29),:)
      ELSE
        ERFMAT => CEMS(0:0,:)
      END IF
      IF (LERFIAT) THEN
        ERFIAT => ESTS(NADDW(29)+1:NADDW(30),:)
      ELSE
        ERFIAT => CEMS(0:0,:)
      END IF
      IF (LERFPHAT) THEN
        ERFPHAT => ESTS(NADDW(30)+1:NADDW(31),:)
      ELSE
        ERFPHAT => CEMS(0:0,:)
      END IF
      IF (LERFPAT) THEN
        ERFPAT => ESTS(NADDW(31)+1:NADDW(32),:)
      ELSE
        ERFPAT => CEMS(0:0,:)
      END IF
C
      IF (LEOTML) THEN
        EOTML => ESTS(NADDW(32)+1:NADDW(33),:)
      ELSE
        EOTML => CEMS(0:0,:)
      END IF
      IF (LERFAML) THEN
        ERFAML => ESTS(NADDW(33)+1:NADDW(34),:)
      ELSE
        ERFAML => CEMS(0:0,:)
      END IF
      IF (LERFMML) THEN
        ERFMML => ESTS(NADDW(34)+1:NADDW(35),:)
      ELSE
        ERFMML => CEMS(0:0,:)
      END IF
      IF (LERFIML) THEN
        ERFIML => ESTS(NADDW(35)+1:NADDW(36),:)
      ELSE
        ERFIML => CEMS(0:0,:)
      END IF
      IF (LERFPHML) THEN
        ERFPHML => ESTS(NADDW(36)+1:NADDW(37),:)
      ELSE
        ERFPHML => CEMS(0:0,:)
      END IF
      IF (LERFPML) THEN
        ERFPML => ESTS(NADDW(37)+1:NADDW(38),:)
      ELSE
        ERFPML => CEMS(0:0,:)
      END IF
C
      IF (LEOTIO) THEN
        EOTIO => ESTS(NADDW(38)+1:NADDW(39),:)
      ELSE
        EOTIO => CEMS(0:0,:)
      END IF
      IF (LERFAIO) THEN
        ERFAIO => ESTS(NADDW(39)+1:NADDW(40),:)
      ELSE
        ERFAIO => CEMS(0:0,:)
      END IF
      IF (LERFMIO) THEN
        ERFMIO => ESTS(NADDW(40)+1:NADDW(41),:)
      ELSE
        ERFMIO => CEMS(0:0,:)
      END IF
      IF (LERFIIO) THEN
        ERFIIO => ESTS(NADDW(41)+1:NADDW(42),:)
      ELSE
        ERFIIO => CEMS(0:0,:)
      END IF
      IF (LERFPHIO) THEN
        ERFPHIO => ESTS(NADDW(42)+1:NADDW(43),:)
      ELSE
        ERFPHIO => CEMS(0:0,:)
      END IF
      IF (LERFPIO) THEN
        ERFPIO => ESTS(NADDW(43)+1:NADDW(44),:)
      ELSE
        ERFPIO => CEMS(0:0,:)
      END IF
C
      IF (LEOTPHT) THEN
        EOTPHT => ESTS(NADDW(44)+1:NADDW(45),:)
      ELSE
        EOTPHT => CEMS(0:0,:)
      END IF
      IF (LERFAPHT) THEN
        ERFAPHT => ESTS(NADDW(45)+1:NADDW(46),:)
      ELSE
        ERFAPHT => CEMS(0:0,:)
      END IF
      IF (LERFMPHT) THEN
        ERFMPHT => ESTS(NADDW(46)+1:NADDW(47),:)
      ELSE
        ERFMPHT => CEMS(0:0,:)
      END IF
      IF (LERFIPHT) THEN
        ERFIPHT => ESTS(NADDW(47)+1:NADDW(48),:)
      ELSE
        ERFIPHT => CEMS(0:0,:)
      END IF
      IF (LERFPHPHT) THEN
        ERFPHPHT =>ESTS(NADDW(48)+1:NADDW(49),:)
      ELSE
        ERFPHPHT => CEMS(0:0,:)
      END IF
      IF (LERFPPHT) THEN
        ERFPPHT => ESTS(NADDW(49)+1:NADDW(50),:)
      ELSE
        ERFPPHT => CEMS(0:0,:)
      END IF
C
      IF (LEOTPL) THEN
        EOTPL => ESTS(NADDW(50)+1:NADDW(51),:)
      ELSE
        EOTPL => CEMS(0:0,:)
      END IF
C
C  SPUTTER TALLIES
C
C  EMITTED TYPE: ATOMS
      IF (LSPTAAT) THEN
        SPTAAT => ESTS(NADDW(51)+1:NADDW(52),:)
      ELSE
        SPTAAT => CEMS(0:0,:)
      END IF
      IF (LSPTMAT) THEN
        SPTMAT => ESTS(NADDW(52)+1:NADDW(53),:)
      ELSE
        SPTMAT => CEMS(0:0,:)
      END IF
      IF (LSPTIAT) THEN
        SPTIAT => ESTS(NADDW(53)+1:NADDW(54),:)
      ELSE
        SPTIAT => CEMS(0:0,:)
      END IF
      IF (LSPTPHAT) THEN
        SPTPHAT => ESTS(NADDW(54)+1:NADDW(55),:)
      ELSE
        SPTPHAT => CEMS(0:0,:)
      END IF
      IF (LSPTPAT) THEN
        SPTPAT => ESTS(NADDW(55)+1:NADDW(56),:)
      ELSE
        SPTPAT => CEMS(0:0,:)
      END IF

C  EMITTED TYPE: MOLECULES
      IF (LSPTAML) THEN
        SPTAML => ESTS(NADDW(56)+1:NADDW(57),:)
      ELSE
        SPTAML => CEMS(0:0,:)
      END IF
      IF (LSPTMML) THEN
        SPTMML => ESTS(NADDW(57)+1:NADDW(58),:)
      ELSE
        SPTMML => CEMS(0:0,:)
      END IF
      IF (LSPTIML) THEN
        SPTIML => ESTS(NADDW(58)+1:NADDW(59),:)
      ELSE
        SPTIML => CEMS(0:0,:)
      END IF
      IF (LSPTPHML) THEN
        SPTPHML => ESTS(NADDW(59)+1:NADDW(60),:)
      ELSE
        SPTPHML => CEMS(0:0,:)
      END IF
      IF (LSPTPML) THEN
        SPTPML => ESTS(NADDW(60)+1:NADDW(61),:)
      ELSE
        SPTPML => CEMS(0:0,:)
      END IF

C  EMITTED TYPE: TEST IONS
      IF (LSPTAIO) THEN
        SPTAIO => ESTS(NADDW(61)+1:NADDW(62),:)
      ELSE
        SPTAIO => CEMS(0:0,:)
      END IF
      IF (LSPTMIO) THEN
        SPTMIO => ESTS(NADDW(62)+1:NADDW(63),:)
      ELSE
        SPTMIO => CEMS(0:0,:)
      END IF
      IF (LSPTIIO) THEN
        SPTIIO => ESTS(NADDW(63)+1:NADDW(64),:)
      ELSE
        SPTIIO => CEMS(0:0,:)
      END IF
      IF (LSPTPHIO) THEN
        SPTPHIO => ESTS(NADDW(64)+1:NADDW(65),:)
      ELSE
        SPTPHIO => CEMS(0:0,:)
      END IF
      IF (LSPTPIO) THEN
        SPTPIO => ESTS(NADDW(65)+1:NADDW(66),:)
      ELSE
        SPTPIO => CEMS(0:0,:)
      END IF

C  EMITTED TYPE: PHOTONS
      IF (LSPTAPHT) THEN
        SPTAPHT => ESTS(NADDW(66)+1:NADDW(67),:)
      ELSE
        SPTAPHT => CEMS(0:0,:)
      END IF
      IF (LSPTMPHT) THEN
        SPTMPHT => ESTS(NADDW(67)+1:NADDW(68),:)
      ELSE
        SPTMPHT => CEMS(0:0,:)
      END IF
      IF (LSPTIPHT) THEN
        SPTIPHT => ESTS(NADDW(68)+1:NADDW(69),:)
      ELSE
        SPTIPHT => CEMS(0:0,:)
      END IF
      IF (LSPTPHPHT) THEN
        SPTPHPHT => ESTS(NADDW(69)+1:NADDW(70),:)
      ELSE
        SPTPHPHT => CEMS(0:0,:)
      END IF
      IF (LSPTPPHT) THEN
        SPTPPHT => ESTS(NADDW(70)+1:NADDW(71),:)
      ELSE
        SPTPPHT => CEMS(0:0,:)
      END IF

C  EMITTED TYPE: BULK IONS
      IF (LSPTAPL) THEN
        SPTAPL => ESTS(NADDW(71)+1:NADDW(72),:)
      ELSE
        SPTAPL => CEMS(0:0,:)
      END IF
      IF (LSPTMPL) THEN
        SPTMPL => ESTS(NADDW(72)+1:NADDW(73),:)
      ELSE
        SPTMPL => CEMS(0:0,:)
      END IF
      IF (LSPTIPL) THEN
        SPTIPL => ESTS(NADDW(73)+1:NADDW(74),:)
      ELSE
        SPTIPL => CEMS(0:0,:)
      END IF
      IF (LSPTPHPL) THEN
        SPTPHPL => ESTS(NADDW(74)+1:NADDW(75),:)
      ELSE
        SPTPHPL => CEMS(0:0,:)
      END IF
      IF (LSPTPPL) THEN
        SPTPPL => ESTS(NADDW(75)+1:NADDW(76),:)
      ELSE
        SPTPPL => CEMS(0:0,:)
      END IF

C  TOTALS
      IF (LSPTATOT) THEN
        SPTATOT => ESTS(NADDW(76)+1,:)
      ELSE
        SPTATOT => CEMS(0,:)
      END IF
      IF (LSPTMTOT) THEN
        SPTMTOT => ESTS(NADDW(77)+1,:)
      ELSE
        SPTMTOT => CEMS(0,:)
      END IF
      IF (LSPTITOT) THEN
        SPTITOT => ESTS(NADDW(78)+1,:)
      ELSE
        SPTITOT => CEMS(0,:)
      END IF
      IF (LSPTPHTOT) THEN
        SPTPHTOT => ESTS(NADDW(79)+1,:)
      ELSE
        SPTPHTOT => CEMS(0,:)
      END IF
      IF (LSPTPLTOT) THEN
        SPTPLTOT => ESTS(NADDW(80)+1,:)
      ELSE
        SPTPLTOT => CEMS(0,:)
      END IF
      IF (LSPTTOT) THEN
        SPTTOT => ESTS(NADDW(81)+1,:)
      ELSE
        SPTTOT => CEMS(0,:)
      END IF

C  ADDITIONAL SURFACE TALLIES
      IF (LADDS) THEN
        ADDS => ESTS(NADDW(82)+1:NADDW(83),:)
      ELSE
        ADDS => CEMS(0:0,:)
      END IF

C  ALGEBRAIC SURFACE TALLIES
      IF (LALGS) THEN
        ALGS => ESTS(NADDW(83)+1:NADDW(84),:)
      ELSE
        ALGS => CEMS(0:0,:)
      END IF

C  PUMPED FLUXES
      IF (LSPUMP) THEN
cdr this coding now seems inconsistent with corresponding coding for last vol. av. tally.
        SPUMP => ESTS(NADDW(84)+1:,:)
cdr     SPUMP => ESTS(NADDW(84)+1:NADDW(85),:)   ! clearer, safer ? see above, for vol. av. tallies
      ELSE
        SPUMP => CEMS(0:0,:)
      END IF

      RETURN
      END SUBROUTINE EIRENE_ASSOCIATE_CESTIM

      SUBROUTINE EIRENE_DEALLOC_CESTIM
      INTEGER :: I
C
      IF (ALLOCATED(ESTIMV)) THEN
         DEALLOCATE (ESTIMV)
         DEALLOCATE (ESTIMS)
         IF (NADSPC > 0) THEN
c  spectra tallies: standard deviation
           DO I=1,NADSPC
             DEALLOCATE(ESTIML(I)%SPC)
             IF (ASSOCIATED(ESTIML(I)%SDV)) THEN
               DEALLOCATE(ESTIML(I)%SDV)
               DEALLOCATE(ESTIML(I)%SGM)
               DEALLOCATE(ESTIML(I)%GG)
               DEALLOCATE(ESTIML(I)%STV)
             END IF
c  spectra tallies: standard deviation for sum over strata, intermediate storage
             IF (NSMSTRA > 0) THEN
               DEALLOCATE(SMESTL(I)%SPC)
               IF (ASSOCIATED(SMESTL(I)%SDV)) THEN
                 DEALLOCATE(SMESTL(I)%SDV)
                 DEALLOCATE(SMESTL(I)%SGM)
                 DEALLOCATE(SMESTL(I)%GG)
                 DEALLOCATE(SMESTL(I)%STV)
               END IF
             END IF
           END DO
           DEALLOCATE (ESTIML)
cdr  heinke frerichs, juli 2016
           IF (NSMSTRA > 0) DEALLOCATE (SMESTL)
         ELSE
           IF (ALLOCATED(ESTIML)) DEALLOCATE (ESTIML)
           IF (ALLOCATED(SMESTL)) DEALLOCATE (SMESTL)
         END IF
         DEALLOCATE (NFIRST)
         DEALLOCATE (NADDV)
         DEALLOCATE (IRESC1)
         DEALLOCATE (IRESC2)
         DEALLOCATE (NFRSTW)
         DEALLOCATE (NADDW)

         DEALLOCATE (CEMETERYV)
         DEALLOCATE (CEMETERYS)
         NULLIFY (ESTV, ESTS, CEMV, CEMS)
      END IF

      IF (ALLOCATED(LIVTALV)) THEN
         DEALLOCATE (LIVTALV)
         DEALLOCATE (LIVTALS)
         DEALLOCATE (LMISTALV)
         DEALLOCATE (LMISTALS)
      END IF

      RETURN
      END SUBROUTINE EIRENE_DEALLOC_CESTIM



      SUBROUTINE EIRENE_ALLOC_CESTIM_THREAD
C  Called by each non-master OpenMP thread (inside a parallel region):
C  allocate private tally storage and point all tally pointers at it.
C  Storage is zeroed here by the owning thread (first touch -> NUMA-local).
      IF (LOWN_EST) THEN
        IF (SIZE(ESTV,1) == NVOLTL .AND. SIZE(ESTV,2) == NRTAL .AND.
     .      SIZE(ESTS,1) == NSRFTL .AND. SIZE(ESTS,2) == NLMPGS) THEN
          CALL EIRENE_ASSOCIATE_CESTIM
          RETURN
        END IF
        CALL EIRENE_DEALLOC_CESTIM_THREAD
      END IF
      ALLOCATE (ESTV(NVOLTL,NRTAL))
      ALLOCATE (ESTS(NSRFTL,NLMPGS))
      ALLOCATE (CEMV(0:0,NRTAL))
      ALLOCATE (CEMS(0:0,NLMPGS))
      ESTV = 0._DP
      ESTS = 0._DP
      CEMV = 0._DP
      CEMS = 0._DP
      LOWN_EST = .TRUE.
      CALL EIRENE_ASSOCIATE_CESTIM
      RETURN
      END SUBROUTINE EIRENE_ALLOC_CESTIM_THREAD


      SUBROUTINE EIRENE_DEALLOC_CESTIM_THREAD
C  Non-master threads only: release private tally storage.
      IF (.NOT.LOWN_EST) RETURN
      DEALLOCATE (ESTV)
      DEALLOCATE (ESTS)
      DEALLOCATE (CEMV)
      DEALLOCATE (CEMS)
      NULLIFY (ESTV, ESTS, CEMV, CEMS)
      LOWN_EST = .FALSE.
      RETURN
      END SUBROUTINE EIRENE_DEALLOC_CESTIM_THREAD


      SUBROUTINE EIRENE_INIT_CESTIM(ICAL)

      INTEGER, INTENT(IN) :: ICAL
C
      IF (ICAL == 0) THEN

        NTSAR = 0
        NTS_AA  => NTSAR(1)
        NTS_MA  => NTSAR(2)
        NTS_IA  => NTSAR(3)
        NTS_PHA => NTSAR(4)
        NTS_PA  => NTSAR(5)

        NTS_AM  => NTSAR(6)
        NTS_MM  => NTSAR(7)
        NTS_IM  => NTSAR(8)
        NTS_PHM => NTSAR(9)
        NTS_PM  => NTSAR(10)

        NTS_AI  => NTSAR(11)
        NTS_MI  => NTSAR(12)
        NTS_II  => NTSAR(13)
        NTS_PHI => NTSAR(14)
        NTS_PI  => NTSAR(15)

        NTS_APH => NTSAR(16)
        NTS_MPH => NTSAR(17)
        NTS_IPH => NTSAR(18)
        NTS_PHPH=> NTSAR(19)
        NTS_PPH => NTSAR(20)

        NTWSAR = 0
        NTWS_AA  => NTWSAR(1)
        NTWS_AM  => NTWSAR(2)
        NTWS_AI  => NTWSAR(3)
        NTWS_APH => NTWSAR(4)

        NTWS_MA  => NTWSAR(5)
        NTWS_MM  => NTWSAR(6)
        NTWS_MI  => NTWSAR(7)
        NTWS_MPH => NTWSAR(8)

        NTWS_IA  => NTWSAR(9)
        NTWS_IM  => NTWSAR(10)
        NTWS_II  => NTWSAR(11)
        NTWS_IPH => NTWSAR(12)

        NTWS_PHA => NTWSAR(13)
        NTWS_PHM => NTWSAR(14)
        NTWS_PHI => NTWSAR(15)
        NTWS_PHPH=> NTWSAR(16)

        NTS_AA  = NSPZTOTS + NATM*NATMP
        NTS_MA  = NTS_AA   + NMOL*NATMP
        NTS_IA  = NTS_MA   + NION*NATMP
        NTS_PHA = NTS_IA   + NPHOT*NATMP
        NTS_PA  = NTS_PHA  + NPLS*NATMP

        NTS_AM  = NTS_PA   + NATM*NMOLP
        NTS_MM  = NTS_AM   + NMOL*NMOLP
        NTS_IM  = NTS_MM   + NION*NMOLP
        NTS_PHM = NTS_IM   + NPHOT*NMOLP
        NTS_PM  = NTS_PHM  + NPLS*NMOLP

        NTS_AI  = NTS_PM   + NATM*NIONP
        NTS_MI  = NTS_AI   + NMOL*NIONP
        NTS_II  = NTS_MI   + NION*NIONP
        NTS_PHI = NTS_II   + NPHOT*NIONP
        NTS_PI  = NTS_PHI  + NPLS*NIONP

        NTS_APH = NTS_PI   + NATM*NPHOTP
        NTS_MPH = NTS_APH  + NMOL*NPHOTP
        NTS_IPH = NTS_MPH  + NION*NPHOTP
        NTS_PHPH= NTS_IPH  + NPHOT*NPHOTP
        NTS_PPH = NTS_PHPH + NPLS*NPHOTP

        NTWS_AA  = NSPZTOTWS + NATM*NATMP
        NTWS_AM  = NTWS_AA   + NATM*NMOLP
        NTWS_AI  = NTWS_AM   + NATM*NIONP
        NTWS_APH = NTWS_AI   + NATM*NPHOTP

        NTWS_MA  = NTWS_APH  + NMOL*NATMP
        NTWS_MM  = NTWS_MA   + NMOL*NMOLP
        NTWS_MI  = NTWS_MM   + NMOL*NIONP
        NTWS_MPH = NTWS_MI   + NMOL*NPHOTP

        NTWS_IA  = NTWS_MPH  + NION*NATMP
        NTWS_IM  = NTWS_IA   + NION*NMOLP
        NTWS_II  = NTWS_IM   + NION*NIONP
        NTWS_IPH = NTWS_II   + NION*NPHOTP

        NTWS_PHA  = NTWS_IPH  + NPHOT*NATMP
        NTWS_PHM  = NTWS_PHA  + NPHOT*NMOLP
        NTWS_PHI  = NTWS_PHM  + NPHOT*NIONP
        NTWS_PHPH = NTWS_PHI  + NPHOT*NPHOTP

      ELSE IF (ICAL == 1) THEN

cdr  default: all tallies turned on
        LIVTALV = .TRUE.
        LIVTALS = .TRUE.
cdr  default: no tallies turned off in input block 11
        LMISTALV = .FALSE.
        LMISTALS = .FALSE.

! volume-averaged tallies

        LPDENA   => LIVTALV(1)
        LPDENM   => LIVTALV(2)
        LPDENI   => LIVTALV(3)
        LPDENPH  => LIVTALV(4)
        LEDENA   => LIVTALV(5)
        LEDENM   => LIVTALV(6)
        LEDENI   => LIVTALV(7)
        LEDENPH  => LIVTALV(8)
        LPAEL    => LIVTALV(9)
        LPAAT    => LIVTALV(10)
        LPAML    => LIVTALV(11)
        LPAIO    => LIVTALV(12)
        LPAPHT   => LIVTALV(13)
        LPAPL    => LIVTALV(14)
        LPMEL    => LIVTALV(15)
        LPMAT    => LIVTALV(16)
        LPMML    => LIVTALV(17)
        LPMIO    => LIVTALV(18)
        LPMPHT   => LIVTALV(19)
        LPMPL    => LIVTALV(20)
        LPIEL    => LIVTALV(21)
        LPIAT    => LIVTALV(22)
        LPIML    => LIVTALV(23)
        LPIIO    => LIVTALV(24)
        LPIPHT   => LIVTALV(25)
        LPIPL    => LIVTALV(26)
        LPPHEL   => LIVTALV(27)
        LPPHAT   => LIVTALV(28)
        LPPHML   => LIVTALV(29)
        LPPHIO   => LIVTALV(30)
        LPPHPHT  => LIVTALV(31)
        LPPHPL   => LIVTALV(32)
        LEAEL    => LIVTALV(33)
        LEAAT    => LIVTALV(34)
        LEAML    => LIVTALV(35)
        LEAIO    => LIVTALV(36)
        LEAPHT   => LIVTALV(37)
        LEAPL    => LIVTALV(38)
        LEMEL    => LIVTALV(39)
        LEMAT    => LIVTALV(40)
        LEMML    => LIVTALV(41)
        LEMIO    => LIVTALV(42)
        LEMPHT   => LIVTALV(43)
        LEMPL    => LIVTALV(44)
        LEIEL    => LIVTALV(45)
        LEIAT    => LIVTALV(46)
        LEIML    => LIVTALV(47)
        LEIIO    => LIVTALV(48)
        LEIPHT   => LIVTALV(49)
        LEIPL    => LIVTALV(50)
        LEPHEL   => LIVTALV(51)
        LEPHAT   => LIVTALV(52)
        LEPHML   => LIVTALV(53)
        LEPHIO   => LIVTALV(54)
        LEPHPHT  => LIVTALV(55)
        LEPHPL   => LIVTALV(56)
        LADDV    => LIVTALV(57)
        LCOLV    => LIVTALV(58)
        LSNAPV   => LIVTALV(59)
        LCOPV    => LIVTALV(60)
        LBGKV    => LIVTALV(61)
        LALGV    => LIVTALV(62)
        LPGENA   => LIVTALV(63)
        LPGENM   => LIVTALV(64)
        LPGENI   => LIVTALV(65)
        LPGENPH  => LIVTALV(66)
        LEGENA   => LIVTALV(67)
        LEGENM   => LIVTALV(68)
        LEGENI   => LIVTALV(69)
        LEGENPH  => LIVTALV(70)
        LVGENA   => LIVTALV(71)
        LVGENM   => LIVTALV(72)
        LVGENI   => LIVTALV(73)
        LVGENPH  => LIVTALV(74)

        LPPAT    => LIVTALV(75)
        LPPML    => LIVTALV(76)
        LPPIO    => LIVTALV(77)
        LPPPHT   => LIVTALV(78)
        LPPPL    => LIVTALV(79)

        LEPAT    => LIVTALV(80)
        LEPML    => LIVTALV(81)
        LEPIO    => LIVTALV(82)
        LEPPHT   => LIVTALV(83)
        LEPPL    => LIVTALV(84)

        LVXDENA  => LIVTALV(85)
        LVXDENM  => LIVTALV(86)
        LVXDENI  => LIVTALV(87)
        LVXDENPH => LIVTALV(88)
        LVYDENA  => LIVTALV(89)
        LVYDENM  => LIVTALV(90)
        LVYDENI  => LIVTALV(91)
        LVYDENPH => LIVTALV(92)
        LVZDENA  => LIVTALV(93)
        LVZDENM  => LIVTALV(94)
        LVZDENI  => LIVTALV(95)
        LVZDENPH => LIVTALV(96)

        LMAPL_VEC  => LIVTALV(97)
        LMMPL_VEC  => LIVTALV(98)
        LMIPL_VEC  => LIVTALV(99)
        LMPHPL_VEC => LIVTALV(100)

        LRAEL    => LIVTALV(101)
        LRMEL    => LIVTALV(102)
        LRIEL    => LIVTALV(103)
        LRPHEL   = .FALSE.

        LMSPDENA   => LMISTALV(1)
        LMSPDENM   => LMISTALV(2)
        LMSPDENI   => LMISTALV(3)
        LMSPDENPH  => LMISTALV(4)
        LMSEDENA   => LMISTALV(5)
        LMSEDENM   => LMISTALV(6)
        LMSEDENI   => LMISTALV(7)
        LMSEDENPH  => LMISTALV(8)
        LMSPAEL    => LMISTALV(9)
        LMSPAAT    => LMISTALV(10)
        LMSPAML    => LMISTALV(11)
        LMSPAIO    => LMISTALV(12)
        LMSPAPHT   => LMISTALV(13)
        LMSPAPL    => LMISTALV(14)
        LMSPMEL    => LMISTALV(15)
        LMSPMAT    => LMISTALV(16)
        LMSPMML    => LMISTALV(17)
        LMSPMIO    => LMISTALV(18)
        LMSPMPHT   => LMISTALV(19)
        LMSPMPL    => LMISTALV(20)
        LMSPIEL    => LMISTALV(21)
        LMSPIAT    => LMISTALV(22)
        LMSPIML    => LMISTALV(23)
        LMSPIIO    => LMISTALV(24)
        LMSPIPHT   => LMISTALV(25)
        LMSPIPL    => LMISTALV(26)
        LMSPPHEL   => LMISTALV(27)
        LMSPPHAT   => LMISTALV(28)
        LMSPPHML   => LMISTALV(29)
        LMSPPHIO   => LMISTALV(30)
        LMSPPHPHT  => LMISTALV(31)
        LMSPPHPL   => LMISTALV(32)
        LMSEAEL    => LMISTALV(33)
        LMSEAAT    => LMISTALV(34)
        LMSEAML    => LMISTALV(35)
        LMSEAIO    => LMISTALV(36)
        LMSEAPHT   => LMISTALV(37)
        LMSEAPL    => LMISTALV(38)
        LMSEMEL    => LMISTALV(39)
        LMSEMAT    => LMISTALV(40)
        LMSEMML    => LMISTALV(41)
        LMSEMIO    => LMISTALV(42)
        LMSEMPHT   => LMISTALV(43)
        LMSEMPL    => LMISTALV(44)
        LMSEIEL    => LMISTALV(45)
        LMSEIAT    => LMISTALV(46)
        LMSEIML    => LMISTALV(47)
        LMSEIIO    => LMISTALV(48)
        LMSEIPHT   => LMISTALV(49)
        LMSEIPL    => LMISTALV(50)
        LMSEPHEL   => LMISTALV(51)
        LMSEPHAT   => LMISTALV(52)
        LMSEPHML   => LMISTALV(53)
        LMSEPHIO   => LMISTALV(54)
        LMSEPHPHT  => LMISTALV(55)
        LMSEPHPL   => LMISTALV(56)
        LMSADDV    => LMISTALV(57)
        LMSCOLV    => LMISTALV(58)
        LMSSNAPV   => LMISTALV(59)
        LMSCOPV    => LMISTALV(60)
        LMSBGKV    => LMISTALV(61)
        LMSALGV    => LMISTALV(62)
        LMSPGENA   => LMISTALV(63)
        LMSPGENM   => LMISTALV(64)
        LMSPGENI   => LMISTALV(65)
        LMSPGENPH  => LMISTALV(66)
        LMSEGENA   => LMISTALV(67)
        LMSEGENM   => LMISTALV(68)
        LMSEGENI   => LMISTALV(69)
        LMSEGENPH  => LMISTALV(70)
        LMSVGENA   => LMISTALV(71)
        LMSVGENM   => LMISTALV(72)
        LMSVGENI   => LMISTALV(73)
        LMSVGENPH  => LMISTALV(74)
        LMSPPAT    => LMISTALV(75)
        LMSPPML    => LMISTALV(76)
        LMSPPIO    => LMISTALV(77)
        LMSPPPHT   => LMISTALV(78)
        LMSPPPL    => LMISTALV(79)
        LMSEPAT    => LMISTALV(80)
        LMSEPML    => LMISTALV(81)
        LMSEPIO    => LMISTALV(82)
        LMSEPPHT   => LMISTALV(83)
        LMSEPPL    => LMISTALV(84)
        LMSVXDENA  => LMISTALV(85)
        LMSVXDENM  => LMISTALV(86)
        LMSVXDENI  => LMISTALV(87)
        LMSVXDENPH => LMISTALV(88)
        LMSVYDENA  => LMISTALV(89)
        LMSVYDENM  => LMISTALV(90)
        LMSVYDENI  => LMISTALV(91)
        LMSVYDENPH => LMISTALV(92)
        LMSVZDENA  => LMISTALV(93)
        LMSVZDENM  => LMISTALV(94)
        LMSVZDENI  => LMISTALV(95)
        LMSVZDENPH => LMISTALV(96)
        LMSMAPL_VEC  => LMISTALV(97)
        LMSMMPL_VEC  => LMISTALV(98)
        LMSMIPL_VEC  => LMISTALV(99)
        LMSMPHPL_VEC => LMISTALV(100)

        LMSRAEL    => LMISTALV(101)
        LMSRMEL    => LMISTALV(102)
        LMSRIEL    => LMISTALV(103)
        LMSRPHEL   = .FALSE.

! surface-averaged tallies

        LPOTAT    => LIVTALS(1)
        LPRFAAT   => LIVTALS(2)
        LPRFMAT   => LIVTALS(3)
        LPRFIAT   => LIVTALS(4)
        LPRFPHAT  => LIVTALS(5)
        LPRFPAT   => LIVTALS(6)
        LPOTML    => LIVTALS(7)
        LPRFAML   => LIVTALS(8)
        LPRFMML   => LIVTALS(9)
        LPRFIML   => LIVTALS(10)
        LPRFPHML  => LIVTALS(11)
        LPRFPML   => LIVTALS(12)
        LPOTIO    => LIVTALS(13)
        LPRFAIO   => LIVTALS(14)
        LPRFMIO   => LIVTALS(15)
        LPRFIIO   => LIVTALS(16)
        LPRFPHIO  => LIVTALS(17)
        LPRFPIO   => LIVTALS(18)
        LPOTPHT   => LIVTALS(19)
        LPRFAPHT  => LIVTALS(20)
        LPRFMPHT  => LIVTALS(21)
        LPRFIPHT  => LIVTALS(22)
        LPRFPHPHT => LIVTALS(23)
        LPRFPPHT  => LIVTALS(24)
        LPOTPL    => LIVTALS(25)
        LEOTAT    => LIVTALS(26)
        LERFAAT   => LIVTALS(27)
        LERFMAT   => LIVTALS(28)
        LERFIAT   => LIVTALS(29)
        LERFPHAT  => LIVTALS(30)
        LERFPAT   => LIVTALS(31)
        LEOTML    => LIVTALS(32)
        LERFAML   => LIVTALS(33)
        LERFMML   => LIVTALS(34)
        LERFIML   => LIVTALS(35)
        LERFPHML  => LIVTALS(36)
        LERFPML   => LIVTALS(37)
        LEOTIO    => LIVTALS(38)
        LERFAIO   => LIVTALS(39)
        LERFMIO   => LIVTALS(40)
        LERFIIO   => LIVTALS(41)
        LERFPHIO  => LIVTALS(42)
        LERFPIO   => LIVTALS(43)
        LEOTPHT   => LIVTALS(44)
        LERFAPHT  => LIVTALS(45)
        LERFMPHT  => LIVTALS(46)
        LERFIPHT  => LIVTALS(47)
        LERFPHPHT => LIVTALS(48)
        LERFPPHT  => LIVTALS(49)
        LEOTPL    => LIVTALS(50)
C  SPUTTER TALLIES: 51 -- 75
        LSPTAAT   => LIVTALS(51)
        LSPTAML   => LIVTALS(52)
        LSPTAIO   => LIVTALS(53)
        LSPTAPHT  => LIVTALS(54)
        LSPTAPL   => LIVTALS(55)
        LSPTMAT   => LIVTALS(56)
        LSPTMML   => LIVTALS(57)
        LSPTMIO   => LIVTALS(58)
        LSPTMPHT  => LIVTALS(59)
        LSPTMPL   => LIVTALS(60)
        LSPTIAT   => LIVTALS(61)
        LSPTIML   => LIVTALS(62)
        LSPTIIO   => LIVTALS(63)
        LSPTIPHT  => LIVTALS(64)
        LSPTIPL   => LIVTALS(65)
        LSPTPHAT  => LIVTALS(66)
        LSPTPHML  => LIVTALS(67)
        LSPTPHIO  => LIVTALS(68)
        LSPTPHPHT => LIVTALS(69)
        LSPTPHPL  => LIVTALS(70)
        LSPTPAT   => LIVTALS(71)
        LSPTPML   => LIVTALS(72)
        LSPTPIO   => LIVTALS(73)
        LSPTPPHT  => LIVTALS(74)
        LSPTPPL   => LIVTALS(75)
        LSPTATOT  => LIVTALS(76)
        LSPTMTOT  => LIVTALS(77)
        LSPTITOT  => LIVTALS(78)
        LSPTPHTOT => LIVTALS(79)
        LSPTPLTOT => LIVTALS(80)
C
        LSPTTOT   => LIVTALS(81)
C
        LADDS     => LIVTALS(82)
        LALGS     => LIVTALS(83)
        LSPUMP    => LIVTALS(84)

        LMSPOTAT    => LMISTALS(1)
        LMSPRFAAT   => LMISTALS(2)
        LMSPRFMAT   => LMISTALS(3)
        LMSPRFIAT   => LMISTALS(4)
        LMSPRFPHAT  => LMISTALS(5)
        LMSPRFPAT   => LMISTALS(6)
        LMSPOTML    => LMISTALS(7)
        LMSPRFAML   => LMISTALS(8)
        LMSPRFMML   => LMISTALS(9)
        LMSPRFIML   => LMISTALS(10)
        LMSPRFPHML  => LMISTALS(11)
        LMSPRFPML   => LMISTALS(12)
        LMSPOTIO    => LMISTALS(13)
        LMSPRFAIO   => LMISTALS(14)
        LMSPRFMIO   => LMISTALS(15)
        LMSPRFIIO   => LMISTALS(16)
        LMSPRFPHIO  => LMISTALS(17)
        LMSPRFPIO   => LMISTALS(18)
        LMSPOTPHT   => LMISTALS(19)
        LMSPRFAPHT  => LMISTALS(20)
        LMSPRFMPHT  => LMISTALS(21)
        LMSPRFIPHT  => LMISTALS(22)
        LMSPRFPHPHT => LMISTALS(23)
        LMSPRFPPHT  => LMISTALS(24)
        LMSPOTPL    => LMISTALS(25)
        LMSEOTAT    => LMISTALS(26)
        LMSERFAAT   => LMISTALS(27)
        LMSERFMAT   => LMISTALS(28)
        LMSERFIAT   => LMISTALS(29)
        LMSERFPHAT  => LMISTALS(30)
        LMSERFPAT   => LMISTALS(31)
        LMSEOTML    => LMISTALS(32)
        LMSERFAML   => LMISTALS(33)
        LMSERFMML   => LMISTALS(34)
        LMSERFIML   => LMISTALS(35)
        LMSERFPHML  => LMISTALS(36)
        LMSERFPML   => LMISTALS(37)
        LMSEOTIO    => LMISTALS(38)
        LMSERFAIO   => LMISTALS(39)
        LMSERFMIO   => LMISTALS(40)
        LMSERFIIO   => LMISTALS(41)
        LMSERFPHIO  => LMISTALS(42)
        LMSERFPIO   => LMISTALS(43)
        LMSEOTPHT   => LMISTALS(44)
        LMSERFAPHT  => LMISTALS(45)
        LMSERFMPHT  => LMISTALS(46)
        LMSERFIPHT  => LMISTALS(47)
        LMSERFPHPHT => LMISTALS(48)
        LMSERFPPHT  => LMISTALS(49)
        LMSEOTPL    => LMISTALS(50)
C  SPUTTER TALLIES: 51 -- 75
        LMSSPTAAT   => LMISTALS(51)
        LMSSPTAML   => LMISTALS(52)
        LMSSPTAIO   => LMISTALS(53)
        LMSSPTAPHT  => LMISTALS(54)
        LMSSPTAPL   => LMISTALS(55)
        LMSSPTMAT   => LMISTALS(56)
        LMSSPTMML   => LMISTALS(57)
        LMSSPTMIO   => LMISTALS(58)
        LMSSPTMPHT  => LMISTALS(59)
        LMSSPTMPL   => LMISTALS(60)
        LMSSPTIAT   => LMISTALS(61)
        LMSSPTIML   => LMISTALS(62)
        LMSSPTIIO   => LMISTALS(63)
        LMSSPTIPHT  => LMISTALS(64)
        LMSSPTIPL   => LMISTALS(65)
        LMSSPTPHAT  => LMISTALS(66)
        LMSSPTPHML  => LMISTALS(67)
        LMSSPTPHIO  => LMISTALS(68)
        LMSSPTPHPHT => LMISTALS(69)
        LMSSPTPHPL  => LMISTALS(70)
        LMSSPTPAT   => LMISTALS(71)
        LMSSPTPML   => LMISTALS(72)
        LMSSPTPIO   => LMISTALS(73)
        LMSSPTPPHT  => LMISTALS(74)
        LMSSPTPPL   => LMISTALS(75)
C
        LMSSPTATOT  => LMISTALS(76)
        LMSSPTMTOT  => LMISTALS(77)
        LMSSPTITOT  => LMISTALS(78)
        LMSSPTPHTOT => LMISTALS(79)
        LMSSPTPLTOT => LMISTALS(80)
        LMSSPTTOT   => LMISTALS(81)
        LMSADDS     => LMISTALS(82)
        LMSALGS     => LMISTALS(83)
        LMSSPUMP    => LMISTALS(84)

        NFIRST = 0
        NADDV  = 0
        IRESC1 = 0
        IRESC2 = 0
        NFRSTW = 0
        NADDW  = 0

      ELSE IF (ICAL == 2) THEN

        ESTIMV = 0._DP
        ESTIMS = 0._DP

        CEMETERYV = 0._DP
        CEMETERYS = 0._DP

      END IF

      RETURN
      END SUBROUTINE EIRENE_INIT_CESTIM


      SUBROUTINE EIRENE_BROADCAST_CESTIM(ME)
      USE EIRMOD_MPI
      INTEGER, INTENT(IN) :: ME
      INTEGER :: IER, I, NSPS
#if ( defined(USE_MPI) && !defined(OPEN_MPI) && !defined(GFORTRAN) && !defined(CRAY) )
      EXTERNAL :: MPI_BCAST
#endif

      IF (ME /= 0) THEN
        CALL EIRENE_ALLOC_CESTIM(0)
        CALL EIRENE_ALLOC_CESTIM(1)
      END IF

      CALL MPI_BCAST (NFIRST,NTALV,MPI_INTEGER,0,MPI_COMM_WORLD,ier)
      CALL MPI_BCAST (NADDV,NTALV,MPI_INTEGER,0,MPI_COMM_WORLD,ier)
      CALL MPI_BCAST (IRESC1,NTALV,MPI_INTEGER,0,MPI_COMM_WORLD,ier)
      CALL MPI_BCAST (IRESC2,NTALV,MPI_INTEGER,0,MPI_COMM_WORLD,ier)
      CALL MPI_BCAST (NFRSTW,NTALS,MPI_INTEGER,0,MPI_COMM_WORLD,ier)
      CALL MPI_BCAST (NADDW,NTALS,MPI_INTEGER,0,MPI_COMM_WORLD,ier)

      CALL MPI_BCAST (LB_ATM,1,MPI_INTEGER,0,MPI_COMM_WORLD,IER)
      CALL MPI_BCAST (LB_MOL,1,MPI_INTEGER,0,MPI_COMM_WORLD,IER)
      CALL MPI_BCAST (LB_ION,1,MPI_INTEGER,0,MPI_COMM_WORLD,IER)
      CALL MPI_BCAST (LB_PHOT,1,MPI_INTEGER,0,MPI_COMM_WORLD,IER)

      CALL MPI_BCAST (NTSAR,20,MPI_INTEGER,0,MPI_COMM_WORLD,ier)
      CALL MPI_BCAST (NTWSAR,16,MPI_INTEGER,0,MPI_COMM_WORLD,ier)

c  active and inactive tallies:
C  OUTPUT:
      CALL MPI_BCAST (LIVTALV,NTALV,MPI_LOGICAL,0,MPI_COMM_WORLD,ier)
      CALL MPI_BCAST (LIVTALS,NTALS,MPI_LOGICAL,0,MPI_COMM_WORLD,ier)
      CALL MPI_BCAST (LMISTALV,NTALV,MPI_LOGICAL,0,MPI_COMM_WORLD,ier)
      CALL MPI_BCAST (LMISTALS,NTALS,MPI_LOGICAL,0,MPI_COMM_WORLD,ier)
      CALL MPI_BCAST (LEA,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ier)
      CALL MPI_BCAST (LEM,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ier)
      CALL MPI_BCAST (LEIO,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ier)
      CALL MPI_BCAST (LEPH,1,MPI_LOGICAL,0,MPI_COMM_WORLD,ier)

      IF (ME .NE. 0) THEN
        CALL EIRENE_ALLOC_CESTIM(2)
        CALL EIRENE_ASSOCIATE_CESTIM
      END IF

      IF (NADSPC > 0) THEN
         IF (ME .NE. 0) THEN
            IF (.NOT.ALLOCATED(ESTIML)) THEN
              ALLOCATE(ESTIML(NADSPC))
              ALLOCATE(SMESTL(NADSPC))
            END IF
         END IF
         DO I=1,NADSPC
           CALL MPI_BARRIER(MPI_COMM_WORLD,ier)
           CALL MPI_BCAST (ESTIML(I)%SPCMIN,1,MPI_REAL8,0,
     .                     MPI_COMM_WORLD,ier)
           CALL MPI_BCAST (ESTIML(I)%SPCMAX,1,MPI_REAL8,0,
     .                     MPI_COMM_WORLD,ier)
           CALL MPI_BCAST (ESTIML(I)%SPCDEL,1,MPI_REAL8,0,
     .                     MPI_COMM_WORLD,ier)
           CALL MPI_BCAST (ESTIML(I)%SPCDELI,1,MPI_REAL8,0,
     .                     MPI_COMM_WORLD,ier)
           CALL MPI_BCAST (ESTIML(I)%ESP_MIN,1,MPI_REAL8,0,
     .                     MPI_COMM_WORLD,ier)
           CALL MPI_BCAST (ESTIML(I)%ESP_MAX,1,MPI_REAL8,0,
     .                     MPI_COMM_WORLD,ier)
           CALL MPI_BCAST (ESTIML(I)%ESP_00,1,MPI_REAL8,0,
     .                     MPI_COMM_WORLD,ier)
           CALL MPI_BCAST (ESTIML(I)%SPC_XPLT,1,MPI_REAL8,0,
     .                     MPI_COMM_WORLD,ier)
           CALL MPI_BCAST (ESTIML(I)%SPC_YPLT,1,MPI_REAL8,0,
     .                     MPI_COMM_WORLD,ier)
           CALL MPI_BCAST (ESTIML(I)%SPC_SAME,1,MPI_REAL8,0,
     .                     MPI_COMM_WORLD,ier)
           CALL MPI_BCAST (ESTIML(I)%SPCVX,1,MPI_REAL8,0,
     .                     MPI_COMM_WORLD,ier)
           CALL MPI_BCAST (ESTIML(I)%SPCVY,1,MPI_REAL8,0,
     .                     MPI_COMM_WORLD,ier)
           CALL MPI_BCAST (ESTIML(I)%SPCVZ,1,MPI_REAL8,0,
     .                     MPI_COMM_WORLD,ier)
           CALL MPI_BCAST (ESTIML(I)%NSPC,1,MPI_INTEGER,0,
     .                     MPI_COMM_WORLD,ier)
           CALL MPI_BCAST (ESTIML(I)%ISPCTYP,1,MPI_INTEGER,0,
     .                     MPI_COMM_WORLD,ier)
           CALL MPI_BCAST (ESTIML(I)%ISPCSRF,1,MPI_INTEGER,0,
     .                     MPI_COMM_WORLD,ier)
           CALL MPI_BCAST (ESTIML(I)%IPRTYP,1,MPI_INTEGER,0,
     .                     MPI_COMM_WORLD,ier)
           CALL MPI_BCAST (ESTIML(I)%IPRSP,1,MPI_INTEGER,0,
     .                     MPI_COMM_WORLD,ier)
           CALL MPI_BCAST (ESTIML(I)%IMETSP,1,MPI_INTEGER,0,
     .                     MPI_COMM_WORLD,ier)
           CALL MPI_BCAST (ESTIML(I)%ISRFCLL,1,MPI_INTEGER,0,
     .                     MPI_COMM_WORLD,ier)
           CALL MPI_BCAST (ESTIML(I)%IDIREC,1,MPI_INTEGER,0,
     .                     MPI_COMM_WORLD,ier)
           CALL MPI_BCAST (ESTIML(I)%LOG,1,MPI_LOGICAL,0,
     .                     MPI_COMM_WORLD,ier)

           IF (ME .NE. 0) THEN
             NSPS = ESTIML(I)%NSPC

             IF (.NOT.ASSOCIATED(ESTIML(I)%SPC)) THEN
               ALLOCATE(ESTIML(I)%SPC(0:NSPS+1))
               ALLOCATE(ESTIML(I)%SDV(0:NSPS+1))
               ALLOCATE(ESTIML(I)%SGM(0:NSPS+1))
               ALLOCATE(ESTIML(I)%STV(0:NSPS+1))
               ALLOCATE(ESTIML(I)%GG(0:NSPS+1))
C  variances for sum over strata
               ALLOCATE(SMESTL(I)%SPC(0:NSPS+1))
               ALLOCATE(SMESTL(I)%SDV(0:NSPS+1))
               ALLOCATE(SMESTL(I)%SGM(0:NSPS+1))
               ALLOCATE(SMESTL(I)%STV(0:NSPS+1))
               ALLOCATE(SMESTL(I)%GG(0:NSPS+1))
             END IF
             ESTIML(I)%SPC = 0._DP
             SMESTL(I) = ESTIML(I)
           END IF
         END DO
      ELSE
        IF (ME .NE. 0) THEN
          IF (.NOT.ALLOCATED(ESTIML)) THEN
            ALLOCATE(ESTIML(1))
          END IF
        END IF
      END IF

      CALL MPI_BARRIER(MPI_COMM_WORLD,ier)

      RETURN
      END SUBROUTINE EIRENE_BROADCAST_CESTIM

      END MODULE EIRMOD_CESTIM
