!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
MODULE m_gfprep_winpxml
   !Writes the self-contained inp.xml of a gfprep layer
   USE m_types_input
   USE m_types_sym
   USE m_types_atoms
   USE m_types_vacuum
   USE m_types_kpts
   USE m_types_mpinp
   USE m_types_hybinp
   USE m_types_gfinp
   USE m_types_hub1inp
   USE m_types_cell
   USE m_types_banddos
   USE m_types_sliceplot
   USE m_types_xcpot
   USE m_types_xcpot_inbuild_nofunction
   USE m_libxc_xctyp
   USE m_types_noco
   USE m_types_enparaxml
   USE m_types_dfpt
   USE m_juDFT
   USE m_constants
   IMPLICIT NONE
   PRIVATE
   PUBLIC :: gfprep_winpxml

CONTAINS

   SUBROUTINE gfprep_winpxml(atoms, vacuum, input, sliceplot, banddos, dfpt, cell, sym, xcpot, noco, &
                             mpinp, hybinp, kpts, enpara, gfinp, hub1inp, filename)
      TYPE(t_input), INTENT(IN)       :: input
      TYPE(t_sym), INTENT(IN)         :: sym
      TYPE(t_atoms), INTENT(IN)       :: atoms
      TYPE(t_vacuum), INTENT(IN)      :: vacuum
      TYPE(t_kpts), INTENT(IN)        :: kpts
      TYPE(t_mpinp), INTENT(IN)       :: mpinp
      TYPE(t_hybinp), INTENT(IN)      :: hybinp
      TYPE(t_cell), INTENT(IN)        :: cell
      TYPE(t_banddos), INTENT(IN)     :: banddos
      TYPE(t_dfpt), INTENT(IN)        :: dfpt
      TYPE(t_sliceplot), INTENT(IN)   :: sliceplot
      CLASS(t_xcpot), INTENT(IN)      :: xcpot
      TYPE(t_noco), INTENT(IN)        :: noco
      TYPE(t_gfinp), INTENT(IN)       :: gfinp
      TYPE(t_hub1inp), INTENT(IN)     :: hub1inp
      CLASS(t_enparaxml), INTENT(IN)  :: enpara
      CHARACTER(LEN=*), INTENT(IN)    :: filename

      INTEGER, PARAMETER :: fileNum = 98
      INTEGER            :: iSpecies, numSpecies, iAtomType, iContour
      INTEGER            :: speciesRepAtomType(atoms%ntype)
      CHARACTER(len=20)  :: speciesNames(atoms%ntype), speciesName
      CHARACTER(LEN=50)  :: tempStringA, tempStringB
      INTEGER            :: uIndices(2, atoms%ntype)
      INTEGER            :: i, i_u, ieq, l, n, na, ilo
      REAL               :: occ(2), rest
      CHARACTER(len=200) :: xcpotName, xName, cName
      LOGICAL            :: l_libxcID, l_auxGGA
      INTEGER            :: xID, cID, auxXID, auxCID
      CHARACTER(len=20)  :: mixingScheme
      CHARACTER(len=10)  :: loType, bzIntMode
      CHARACTER(len=100) :: line, posString(3)
      CHARACTER(len=7)   :: str
      REAL               :: tempTaual(3, atoms%nat), scpos(3)
      LOGICAL            :: l_nocoOpt, l_gfOpt, l_dfptOpt

      !gfprep registers -noco, -greensf and -dfpt to request these blocks
      l_nocoOpt = noco%l_noco .OR. juDFT_was_argument("-noco")
      l_gfOpt = gfinp%n > 0 .OR. juDFT_was_argument("-greensf")
      l_dfptOpt = dfpt%l_dfpt .OR. juDFT_was_argument("-dfpt")

      OPEN (fileNum, file=TRIM(ADJUSTL(filename)), form='formatted', status='replace')
      WRITE (fileNum, '(a)') '<?xml version="1.0" encoding="UTF-8" standalone="no"?>'
      WRITE (fileNum, '(a)') '<fleurInput fleurInputVersion="'//TRIM(ADJUSTL(inputFileVersion_const))//'">'

      WRITE (fileNum, '(a)') '   <comment>'
      WRITE (fileNum, '(a6,10a)') '      ', input%comment
      WRITE (fileNum, '(a)') '   </comment>'

      WRITE (fileNum, '(a)') '   <calculationSetup>'

110   FORMAT('      <cutoffs Kmax="', a, '" Gmax="', a, '" GmaxXC="', a, '" numbands="', i0, '"/>')
      WRITE (fileNum, 110) fr(input%rkmax), fr(input%gmax), fr(xcpot%gmaxxc), input%gw_neigd

120   FORMAT('      <scfLoop itmax="', i0, '" minDistance="', a, '" maxIterBroyd="', i0, '" imix="', a, &
             '" alpha="', a, '" precondParam="', a, '" spinf="', a, '" sdNocoIR="', l1, '"/>')
      SELECT CASE (input%imix)
      CASE (1)
         mixingScheme = 'straight'
      CASE (3)
         mixingScheme = 'Broyden1'
      CASE (5)
         mixingScheme = 'Broyden2'
      CASE (6)
         mixingScheme = 'AndersonSF'
      CASE (7)
         mixingScheme = 'Anderson'
      CASE (9)
         mixingScheme = 'Pulay'
      CASE DEFAULT
         mixingScheme = 'errorUnknownMixing'
      END SELECT
      WRITE (fileNum, 120) input%itmax, fr(input%minDistance), input%maxiter, TRIM(mixingScheme), fr(input%alpha), &
         fr(input%preconditioning_param), fr(input%spinf), input%sdNocoIR

130   FORMAT('      <coreElectrons ctail="', l1, '" frcor="', l1, '" kcrel="', i0, '" coretail_lmax="', i0, '"/>')
      WRITE (fileNum, 130) input%ctail .AND. .NOT. l_dfptOpt, input%frcor, input%kcrel, input%coretail_lmax

      SELECT TYPE (xcpot)
      CLASS IS (t_xcpot_inbuild_nf)
         xcpotName = TRIM(ADJUSTL(xcpot%inbuild_name))
         IF (xcpotName(1:5) == 'LibXC' .OR. l_dfptOpt) THEN
            IF (xcpotName(1:5) == 'LibXC') THEN
               CALL parse_libxc_xctyp(xcpotName, l_libxcID, xName, cName, xID, cID, l_auxGGA, auxXID, auxCID)
            ELSE
               l_libxcID = .FALSE.
               l_auxGGA = .FALSE.
            END IF
            !DFPT is only implemented for LDA, so it overrides the functional choice
            IF (l_dfptOpt) THEN
               l_libxcID = .FALSE.
               l_auxGGA = .FALSE.
               xName = 'lda_x'
               cName = 'lda_c_vwn'
            END IF
            WRITE (fileNum, '(a)') '      <xcFunctional name="LibXC" relativisticCorrections="F">'
            IF (l_libxcID) THEN
132            FORMAT('         <LibXCID exchange="', i0, '" correlation="', i0, '"/>')
               WRITE (fileNum, 132) xID, cID
            ELSE
133            FORMAT('         <LibXCName exchange="', a, '" correlation="', a, '"/>')
               WRITE (fileNum, 133) TRIM(xName), TRIM(cName)
            END IF
            IF (l_auxGGA) THEN
134            FORMAT('         <AuxGGA exchange="', i0, '" correlation="', i0, '"/>')
               WRITE (fileNum, 134) auxXID, auxCID
            END IF
            WRITE (fileNum, '(a)') '      </xcFunctional>'
         ELSE
135         FORMAT('      <xcFunctional name="', a, '" relativisticCorrections="', l1, '"/>')
            WRITE (fileNum, 135) TRIM(xcpot%get_name()), xcpot%relativistic_correction()
         END IF
      END SELECT

140   FORMAT('      <magnetism jspins="', i0, '" l_noco="', l1, '" l_ss="', l1, '">')
141   FORMAT('      <magnetism jspins="', i0, '"/>')
      IF (l_nocoOpt) THEN
         WRITE (fileNum, 140) input%jspins, noco%l_noco, noco%l_ss
162      FORMAT('         <qss>', a, ' ', a, ' ', a, '</qss>')
         WRITE (fileNum, 162) fr(noco%qss_inp(1)), fr(noco%qss_inp(2)), fr(noco%qss_inp(3))
164      FORMAT('         <mtNocoParams l_mperp="', l1, '" l_mtNocoPot="', l1, '" l_relaxSQA="', l1, &
                '" mag_mixing_scheme="', i1, '" mix_RelaxWeightOffD="', a, '" l_constrained="', l1, '" mix_constr="', a, '"/>')
         WRITE (fileNum, 164) noco%l_mperp, ANY(noco%l_unrestrictMT), ANY(noco%l_alignMT), noco%mag_mixing_scheme, &
            fr(MINVAL(noco%mix_RelaxWeightOffD)), ANY(noco%l_constrained), fr(noco%mix_b)
166      FORMAT('         <sourceFreeMag l_sourceFree="', l1, '" l_scaleMag="', l1, '" mag_scale="', a, '"/>')
         WRITE (fileNum, 166) noco%l_sourceFree, noco%l_scaleMag, fr(noco%mag_scale)
         WRITE (fileNum, '(a)') '      </magnetism>'
      ELSE
         WRITE (fileNum, 141) input%jspins
      END IF

150   FORMAT('      <soc l_soc="', l1, '" theta="', a, '" phi="', a, '" spav="', l1, '"/>')
      WRITE (fileNum, 150) noco%l_soc, fr(noco%theta_inp), fr(noco%phi_inp), noco%l_spav

      IF (hybinp%l_hybrid) THEN
155      FORMAT('      <prodBasis gcutm="', a, '" tolerance="', a, '" ewaldlambda="', i0, '" lexp="', i0, &
                '" bands="', i0, '" fftcut="', a, '"/>')
         WRITE (fileNum, 155) fr(mpinp%g_cutoff), fr(mpinp%linear_dep_tol), hybinp%ewaldlambda, hybinp%lexp, &
            hybinp%bands1, fr(hybinp%fftcut)
      END IF

180   FORMAT('      <expertModes spex="', i0, '" secvar="', l1, '"/>')
      WRITE (fileNum, 180) input%gw, input%secvar

190   FORMAT('      <geometryOptimization l_f="', l1, '" forcealpha="', a, '" forcemix="', a, '" epsdisp="', a, &
             '" epsforce="', a, '"/>')
      SELECT CASE (input%forcemix)
      CASE (0)
         mixingScheme = 'Straight'
      CASE (1)
         mixingScheme = 'CG'
      CASE (2)
         mixingScheme = 'BFGS'
      CASE DEFAULT
         mixingScheme = 'errorUnknownMixing'
      END SELECT
      WRITE (fileNum, 190) input%l_f, fr(input%forcealpha), TRIM(mixingScheme), fr(input%epsdisp), fr(input%epsforce)

      SELECT CASE (input%bz_integration)
      CASE (BZINT_METHOD_HIST)
         bzIntMode = 'hist'
      CASE (BZINT_METHOD_GAUSS)
         bzIntMode = 'gauss'
      CASE (BZINT_METHOD_TRIA)
         bzIntMode = 'tria'
      CASE (BZINT_METHOD_TETRA)
         bzIntMode = 'tetra'
      CASE DEFAULT
         CALL judft_error("Invalid brillouin zone integration mode", calledby="gfprep_winpxml")
      END SELECT

195   FORMAT('      <ldaU l_linMix="', l1, '" mixParam="', a, '" spinf="', a, '"/>')
      WRITE (fileNum, 195) input%ldauLinMix, fr(input%ldauMixParam), fr(input%ldauSpinf)

      IF (atoms%n_hia > 0) THEN
196      FORMAT('      <ldaHIA itmaxHubbard1="', i0, '" minoccDistance="', a, '" minmatDistance="', a, '" beta="', a, &
                '" dftspinpol="', l1, '"/>')
         WRITE (fileNum, 196) hub1inp%itmax, fr(hub1inp%minoccDistance), fr(hub1inp%minmatDistance), fr(hub1inp%beta), &
            hub1inp%l_dftspinpol
      END IF

      IF (l_gfOpt) THEN
205      FORMAT('      <greensFunction l_mperp="', l1, '">')
         WRITE (fileNum, 205) gfinp%l_mperp
206      FORMAT('         <realAxis ne="', i0, '" ellow="', a, '" elup="', a, '"/>')
         WRITE (fileNum, 206) gfinp%ne, fr(gfinp%ellow), fr(gfinp%elup)
         IF (gfinp%numberContours > 0) THEN
            DO iContour = 1, gfinp%numberContours
               SELECT CASE (gfinp%contour(iContour)%shape)
               CASE (CONTOUR_RECTANGLE_CONST)
207               FORMAT('         <contourRectangle n1="', i0, '" n2="', i0, '" n3="', i0, '" nmatsub="', i0, &
                         '" sigma="', f0.8, '" eb="', f0.8, '" label="', a, '"/>')
                  WRITE (fileNum, 207) gfinp%contour(iContour)%n1, gfinp%contour(iContour)%n2, gfinp%contour(iContour)%n3, &
                     gfinp%contour(iContour)%nmatsub, gfinp%contour(iContour)%sigma, gfinp%contour(iContour)%eb, &
                     gfinp%contour(iContour)%label
               CASE (CONTOUR_SEMICIRCLE_CONST)
208               FORMAT('         <contourSemicircle n="', i0, '" eb="', f0.8, '" et="', f0.8, '" alpha="', f0.8, &
                         '" label="', a, '"/>')
                  WRITE (fileNum, 208) gfinp%contour(iContour)%ncirc, gfinp%contour(iContour)%eb, gfinp%contour(iContour)%et, &
                     gfinp%contour(iContour)%alpha, gfinp%contour(iContour)%label
               CASE (CONTOUR_DOS_CONST)
209               FORMAT('         <contourDOS n="', i0, '" sigma="', f0.8, '" eb="', f0.8, '" et="', f0.8, &
                         '" analytical_cont="', l1, '" l_fermi="', l1, '" label="', a, '"/>')
                  WRITE (fileNum, 209) gfinp%contour(iContour)%nDOS, gfinp%contour(iContour)%sigmaDOS, gfinp%contour(iContour)%eb, &
                     gfinp%contour(iContour)%et, gfinp%contour(iContour)%l_anacont, gfinp%contour(iContour)%l_dosfermi, &
                     gfinp%contour(iContour)%label
               CASE DEFAULT
                  CALL judft_error("Unknown green's function contour mode", calledby="gfprep_winpxml")
               END SELECT
            END DO
         ELSE
            !default contour (semicircle)
            WRITE (fileNum, 208) 128, -1.0, 0.0, 1.0, "default"
         END IF
         WRITE (fileNum, '(a)') '      </greensFunction>'
      END IF

      WRITE (fileNum, '(a)') '   </calculationSetup>'
      WRITE (fileNum, '(a)') '   <cell>'

200   FORMAT('      <bzIntegration valenceElectrons="', a, '" mode="', a, '" fermiSmearingEnergy="', a, '">')
      WRITE (fileNum, 200) fr(input%zelec), TRIM(ADJUSTL(bzIntMode)), fr(input%tkb)
210   FORMAT('         <kPointListSelection listName="', a, '"/>')
      WRITE (fileNum, 210) TRIM(ADJUSTL(kpts%kptsName))
      WRITE (fileNum, '(a)') "         <kPointLists>"
      CALL kpts%print_XML(fileNum)
      WRITE (fileNum, '(a)') "         </kPointLists>"
      WRITE (fileNum, '(a)') '      </bzIntegration>'

      CALL sym%print_xml(fileNum)

      IF (input%film) THEN
241      FORMAT('      <filmLattice scale="', a, '" dVac="', a, '" dTilda="', a, '">')
         WRITE (fileNum, 241) "1.0", fr(vacuum%dvac), fr(cell%amat(3, 3))
         WRITE (fileNum, '(a)') '         <bravaisMatrixFilm>'
251      FORMAT('            <row-1>', f22.16, ' ', f22.16, '</row-1>')
         WRITE (fileNum, 251) cell%amat(:2, 1)
252      FORMAT('            <row-2>', f22.16, ' ', f22.16, '</row-2>')
         WRITE (fileNum, 252) cell%amat(:2, 2)
         WRITE (fileNum, '(a)') '         </bravaisMatrixFilm>'
268      FORMAT('         <vacuumEnergyParameters vacuum="', i0, '" spinUp="', a, '" spinDown="', a, '"/>')
         DO i = 1, vacuum%nvac
            WRITE (fileNum, 268) i, fr(enpara%evac0(i, 1)), fr(enpara%evac0(i, input%jspins))
         END DO
         WRITE (fileNum, '(a)') '      </filmLattice>'
      ELSE
242      FORMAT('      <bulkLattice scale="', a, '">')
         WRITE (fileNum, 242) fr(1.0)
         WRITE (fileNum, '(a)') '         <bravaisMatrix>'
250      FORMAT('            <row-1>', f22.16, ' ', f22.16, ' ', f22.16, '</row-1>')
         WRITE (fileNum, 250) cell%amat(:, 1)
260      FORMAT('            <row-2>', f22.16, ' ', f22.16, ' ', f22.16, '</row-2>')
         WRITE (fileNum, 260) cell%amat(:, 2)
270      FORMAT('            <row-3>', f22.16, ' ', f22.16, ' ', f22.16, '</row-3>')
         WRITE (fileNum, 270) cell%amat(:, 3)
         WRITE (fileNum, '(a)') '         </bravaisMatrix>'
         WRITE (fileNum, '(a)') '      </bulkLattice>'
      END IF
      WRITE (fileNum, '(a)') '   </cell>'

      uIndices = -1
      DO i_u = 1, atoms%n_u
         IF (uIndices(1, atoms%lda_u(i_u)%atomType) == -1) uIndices(1, atoms%lda_u(i_u)%atomType) = i_u
         uIndices(2, atoms%lda_u(i_u)%atomType) = i_u
      END DO

      !list of species, each represented by its first atom type
      speciesNames = ''
      numSpecies = 0
      DO n = 1, atoms%ntype
         IF (.NOT. ANY(TRIM(atoms%speciesname(n)) == speciesNames(:numSpecies))) THEN
            numSpecies = numSpecies + 1
            speciesNames(numSpecies) = TRIM(atoms%speciesname(n))
            speciesRepAtomType(numSpecies) = n
         END IF
      END DO

      WRITE (fileNum, '(a)') '   <atomSpecies>'
      DO iSpecies = 1, numSpecies
         iAtomType = speciesRepAtomType(iSpecies)
300      FORMAT('      <species name="', a, '" element="', a, '" atomicNumber="', i0, '">')
         speciesName = TRIM(ADJUSTL(speciesNames(iSpecies)))
         WRITE (fileNum, 300) TRIM(ADJUSTL(speciesName)), TRIM(ADJUSTL(namat_const(atoms%nz(iAtomType)))), atoms%nz(iAtomType)

310      FORMAT('         <mtSphere radius="', a, '" gridPoints="', i0, '" logIncrement="', a, '"/>')
         WRITE (fileNum, 310) fr(atoms%rmt(iAtomType)), atoms%jri(iAtomType), fr(atoms%dx(iAtomType))

320      FORMAT('         <atomicCutoffs lmax="', i0, '" lnonsphr="', i0, '"/>')
329      FORMAT('         <atomicCutoffs lmax="', i0, '" lnonsphr="', i0, '" lmaxAPW="', i0, '"/>')
         IF (atoms%lapw_l(iAtomType) >= 0) THEN
            WRITE (fileNum, 329) atoms%lmax(iAtomType), atoms%lnonsph(iAtomType), atoms%lapw_l(iAtomType)
         ELSE
            WRITE (fileNum, 320) atoms%lmax(iAtomType), atoms%lnonsph(iAtomType)
         END IF

         WRITE (fileNum, '(a)') '         <electronConfig flipSpins="F">'
322      FORMAT('            <coreConfig>', a, '</coreConfig>')
         WRITE (fileNum, 322) TRIM(ADJUSTL(atoms%econf(iAtomType)%coreconfig))
323      FORMAT('            <valenceConfig>', a, '</valenceConfig>')
         IF (LEN_TRIM(atoms%econf(iAtomType)%valenceconfig) > 1) THEN
            WRITE (fileNum, 323) TRIM(ADJUSTL(atoms%econf(iAtomType)%valenceconfig))
         END IF
         DO i = 1, MERGE(atoms%econf(iAtomType)%num_states, atoms%econf(iAtomType)%num_core_states, &
                         (LEN_TRIM(atoms%econf(iAtomType)%valenceconfig) > 1))
            occ = atoms%econf(iAtomType)%occupation(i, :)
            IF (ABS(occ(1) - occ(2)) > 1E-5 .OR. ABS(occ(1) - ABS(atoms%econf(iAtomType)%kappa(i))) > 1E-5) THEN
               !state not fully occupied
325            FORMAT('            <stateOccupation state="', a, '" spinUp="', a, '" spinDown="', a, '"/>')
               str = atoms%econf(iAtomType)%get_state_string(i)
               WRITE (fileNum, 325) str, fr(occ(1)), fr(occ(2))
            END IF
         END DO
         WRITE (fileNum, '(a)') '         </electronConfig>'

321      FORMAT('         <energyParameters s="', i0, '" p="', i0, '" d="', i0, '" f="', i0, '"/>')
         WRITE (fileNum, 321) enpara%qn_el(0:3, iAtomType, 1)
         IF (hybinp%l_hybrid) THEN
315         FORMAT('         <prodBasis lcutm="', i0, '" lcutwf="', i0, '" select="', a, '"/>')
            line = ''
            WRITE (line, '(i0,1x,i0,1x,i0,1x,i0)') hybinp%select1(1:4, iAtomType)
            WRITE (fileNum, 315) hybinp%lcutm1(iAtomType), hybinp%lcutwf(iAtomType), TRIM(ADJUSTL(line))
         END IF

         IF (uIndices(1, iAtomType) /= -1) THEN
            DO i_u = uIndices(1, iAtomType), uIndices(2, iAtomType)
326            FORMAT('         <ldaU l="', i0, '" U="', a, '" J="', a, '" l_amf="', l1, '"/>')
               WRITE (fileNum, 326) atoms%lda_u(i_u)%l, fr(atoms%lda_u(i_u)%u), fr(atoms%lda_u(i_u)%j), atoms%lda_u(i_u)%l_amf
            END DO
         END IF

         IF (l_gfOpt) THEN
316         FORMAT('         <greensfCalculation l_sphavg="', l1, '" label="', a, '" nshells="', i0, '" kkintgrCutoff="', a, '">')
318         FORMAT('            <diagElements s="', l1, '" p="', l1, '" d="', l1, '" f="', l1, '"/>')
            WRITE (fileNum, 316) .TRUE., "default", 0, "calc"
            WRITE (fileNum, 318) .FALSE., .FALSE., .FALSE., .FALSE.
            WRITE (fileNum, '(a)') '         </greensfCalculation>'
         END IF

         DO ilo = 1, atoms%nlo(iAtomType)
            l = atoms%llo(ilo, iAtomType)
            n = enpara%qn_ello(ilo, iAtomType, 1)
            loType = 'SCLO'
            IF (n < 0) loType = 'HELO'
            IF (atoms%l_relLO(ilo, iAtomType)) loType = 'relLO'
            IF (atoms%l_dulo(ilo, iAtomType)) loType = 'APW'
            n = ABS(n)
324         FORMAT('         <lo type="', a, '" l="', i0, '" n="', i0, '" eDeriv="', i0, '"/>')
            WRITE (fileNum, 324) TRIM(ADJUSTL(loType)), l, n, atoms%ulo_der(ilo, iAtomType)
         END DO

         WRITE (fileNum, '(a)') '      </species>'
      END DO
      WRITE (fileNum, '(a)') '   </atomSpecies>'

      WRITE (fileNum, '(a)') '   <atomGroups>'
      na = 0
      DO iAtomType = 1, atoms%ntype
330      FORMAT('      <atomGroup species="', a, '">')
         speciesName = TRIM(ADJUSTL(atoms%speciesName(iAtomType)))
         WRITE (fileNum, 330) TRIM(ADJUSTL(speciesName))

         DO ieq = 1, atoms%neq(iAtomType)
            na = na + 1
            tempTaual(:, na) = atoms%taual(:, na)
            !write simple fractions as x/n
            scpos = 1.0
            DO i = 2, 40
               rest = ABS(i*tempTaual(1, na) - NINT(i*tempTaual(1, na)))
               IF ((scpos(1) == 1.0) .AND. (rest < (i*0.000001))) scpos(1) = REAL(i)
               rest = ABS(i*tempTaual(2, na) - NINT(i*tempTaual(2, na)))
               IF ((scpos(2) == 1.0) .AND. (rest < (i*0.000001))) scpos(2) = REAL(i)
               IF (.NOT. input%film) THEN
                  rest = ABS(i*tempTaual(3, na) - NINT(i*tempTaual(3, na)))
                  IF ((scpos(3) == 1.0) .AND. (rest < (i*0.000001))) scpos(3) = REAL(i)
               END IF
            END DO
            tempTaual(1:2, na) = tempTaual(1:2, na)*scpos(1:2)
            IF (input%film) THEN
               tempTaual(3, na) = cell%amat(3, 3)*tempTaual(3, na)
            ELSE
               tempTaual(3, na) = tempTaual(3, na)*scpos(3)
            END IF
            posString(:) = ''
            DO i = 1, MERGE(2, 3, input%film)
               IF ((scpos(i) /= 1.0) .AND. (tempTaual(i, na) /= 0.0)) THEN
                  WRITE (posString(i), '(f0.3,a1,f0.3)') tempTaual(i, na), '/', scpos(i)
               ELSE
                  WRITE (posString(i), '(f0.10)') tempTaual(i, na)
               END IF
            END DO
            IF (input%film) THEN
               WRITE (posString(3), '(f0.10)') tempTaual(3, na)
340            FORMAT('         <filmPos label="', a20, '">', a, ' ', a, ' ', a, '</filmPos>')
               WRITE (fileNum, 340) TRIM(ADJUSTL(atoms%label(na))), &
                  TRIM(ADJUSTL(posString(1))), TRIM(ADJUSTL(posString(2))), TRIM(ADJUSTL(posString(3)))
            ELSE
350            FORMAT('         <relPos label="', a20, '">', a, ' ', a, ' ', a, '</relPos>')
               WRITE (fileNum, 350) TRIM(ADJUSTL(atoms%label(na))), &
                  TRIM(ADJUSTL(posString(1))), TRIM(ADJUSTL(posString(2))), TRIM(ADJUSTL(posString(3)))
            END IF
         END DO
360      FORMAT('         <force calculate="', l1, '" relaxXYZ="', 3l1, '"/>')
         WRITE (fileNum, 360) atoms%l_geo(iAtomType), atoms%relax(1, iAtomType), atoms%relax(2, iAtomType), &
            atoms%relax(3, iAtomType)

         IF (l_nocoOpt) THEN
362         FORMAT('         <nocoParams  alpha="', a, '" beta="', a, '"/>')
            WRITE (fileNum, 362) fr(noco%alph_inp(iAtomType)), fr(noco%beta_inp(iAtomType))
         END IF

         WRITE (fileNum, '(a)') '      </atomGroup>'
      END DO
      WRITE (fileNum, '(a)') '   </atomGroups>'

368   FORMAT('   <output dos="', l1, '" band="', l1, '" slice="', l1, '">')
      WRITE (fileNum, 368) banddos%dos, .FALSE., sliceplot%slice

370   FORMAT('      <checks vchk="', l1, '" cdinf="', l1, '"/>')
      WRITE (fileNum, 370) input%vchk, input%cdinf

      WRITE (tempStringA, '(a,a)') fr(banddos%e2_dos), '*Htr'
      WRITE (tempStringB, '(a,a)') fr(banddos%e1_dos), '*Htr'
380   FORMAT('      <bandDOS minEnergy="', a, '" maxEnergy="', a, '" sigma="', a, '" storeEVData="', l1, '"/>')
      WRITE (fileNum, 380) TRIM(ADJUSTL(tempStringA)), TRIM(ADJUSTL(tempStringB)), fr(banddos%sig_dos), banddos%l_storeEVData

390   FORMAT('      <vacuumDOS vacdos="', l1, '" integ="', l1, '" star="', l1, '" nstars="', i0, '" locx1="', a, &
             '" locy1="', a, '" locx2="', a, '" locy2="', a, '" nstm="', i0, '" tworkf="', a, '"/>')
      WRITE (fileNum, 390) banddos%vacdos, input%integ, banddos%starcoeff, banddos%nstars, fr(banddos%locx(1)), &
         fr(banddos%locy(1)), fr(banddos%locx(2)), fr(banddos%locy(2)), 0, fr(0.0)

395   FORMAT('      <unfoldingBand unfoldBand="', l1, '" supercellX="', i0, '" supercellY="', i0, '" supercellZ="', i0, '"/>')
      WRITE (fileNum, 395) banddos%unfoldband, banddos%s_cell_x, banddos%s_cell_y, banddos%s_cell_z

      IF (SIZE(sliceplot%plot) > 0) THEN
400      FORMAT('      <plotting iplot="', i0, '" polar="', l1, '">')
         WRITE (fileNum, 400) sliceplot%iplot, sliceplot%polar
401      FORMAT('         <plot TwoD="', l1, '" vec1="', 3f5.1, '" vec2="', 3f5.1, '" vec3="', 3f5.1, '" zero="', 3f5.1, &
                '" file="', a, '"/>')
         WRITE (fileNum, 401) sliceplot%plot(1)%twodim, sliceplot%plot(1)%vec1(:), sliceplot%plot(1)%vec2(:), &
            sliceplot%plot(1)%vec3(:), sliceplot%plot(1)%zero(:), TRIM(ADJUSTL(sliceplot%plot(1)%filename))
         WRITE (fileNum, '(a)') '      </plotting>'
      ELSE
402      FORMAT('      <plotting iplot="', i0, '" polar="', l1, '"/>')
         WRITE (fileNum, 402) sliceplot%iplot, sliceplot%polar
      END IF

      IF (l_dfptOpt) THEN
440      FORMAT('      <dfpt l_dfpt="', l1, '" l_scf="', l1, '" l_interpolate="', l1, &
                '" l_postprocess="', l1, '" l_rm_qhdf="', l1, '" l_phonon="', l1, &
                '" l_efield="', l1, '" l_borneffcharge="', l1, '" l_bfield="', l1, '">')
         WRITE (fileNum, 440) dfpt%l_dfpt, dfpt%l_scf, dfpt%l_intp, dfpt%l_postprocess, dfpt%l_rm_qhdf, &
            dfpt%l_phonon, dfpt%l_efield, dfpt%l_borneffcharge, dfpt%l_bfield
441      FORMAT('         <phonon l_sumrule="', l1, '" startq="', i0, '" qptsListName="', a, '"/>')
         WRITE (fileNum, 441) dfpt%l_sumrule_scf, dfpt%startq, TRIM(ADJUSTL(kpts%kptsName))
443      FORMAT('         <efield l_efield_scr="', l1, '" qlim="', a, '"/>')
         WRITE (fileNum, 443) dfpt%l_efield_scr, fr(dfpt%qlim)
444      FORMAT('         <interpolation l_band="', l1, '" l_dos="', l1, '" l_sumrule="', l1, &
                '" l_bornhuang="', l1, '" l_polar="', l1, '" qptsListName="', a, '"/>')
         WRITE (fileNum, 444) dfpt%l_band, dfpt%l_dos, dfpt%l_sumrule_intp, dfpt%l_bornhuang, dfpt%l_polar, &
            TRIM(ADJUSTL(kpts%kptsName))
445      FORMAT('         <postprocess l_elph="', l1, '" l_dielten_static="', l1, &
                '" l_write_epw="', l1, '" epw_prefix="', a, '"/>')
         WRITE (fileNum, 445) dfpt%l_elph, dfpt%l_dielten_static, dfpt%l_write_epw, TRIM(dfpt%epw_prefix)
         WRITE (fileNum, '(a)') '      </dfpt>'
      END IF

410   FORMAT('      <chargeDensitySlicing numkpt="', i0, '" minEigenval="', a, '" maxEigenval="', a, '" nnne="', i0, &
             '" pallst="', l1, '"/>')
      WRITE (fileNum, 410) sliceplot%kk, fr(sliceplot%e1s), fr(sliceplot%e2s), sliceplot%nnne, input%pallst

420   FORMAT('      <specialOutput eonly="', l1, '"/>')
      WRITE (fileNum, 420) input%eonly

425   FORMAT('      <moessbauerParams electricFieldGradient="', l1, '" isomerShift="', l1, &
             '" coreHyperfine="', l1, '" valenceHyperfine="', l1, '"/>')
      WRITE (fileNum, 425) input%l_moessbauerEFG, input%l_moessbauerIsomerShift, &
         input%l_moessbauerCoreHyperfine, input%l_moessbauerValenceHyperfine

430   FORMAT('      <magneticCircularDichroism mcd="', l1, '" energyLo="', a, '" energyUp="', a, '"/>')
      WRITE (fileNum, 430) banddos%l_mcd, fr(banddos%e_mcd_lo), fr(banddos%e_mcd_up)

      WRITE (fileNum, '(a)') '   </output>'
      WRITE (fileNum, '(a)') '  <!-- We include the file relax.xml here to enable relaxations (see documentation) -->'
      WRITE (fileNum, '(a)') '  <xi:include xmlns:xi="http://www.w3.org/2001/XInclude" href="relax.xml"> <xi:fallback/> </xi:include>'
      WRITE (fileNum, '(a)') '</fleurInput>'
      CLOSE (fileNum)

   CONTAINS

      FUNCTION fr(r)
         !shortest decimal form of r: trailing zeros removed
         REAL, INTENT(IN) :: r
         CHARACTER(len=:), ALLOCATABLE :: fr

         CHARACTER(len=30) :: temp
         INTEGER :: i

         WRITE (temp, '(f0.13)') r
         DO i = 30, 1, -1
            IF (temp(i:i) /= "0" .AND. temp(i:i) /= " ") EXIT
            temp(i:i) = " "
         END DO
         IF (i > 0 .AND. i < 30) THEN
            IF (temp(i:i) == ".") temp(i + 1:i + 1) = "0"
         END IF
         IF (temp(1:1) == ".") temp = "0"//temp
         fr = TRIM(ADJUSTL(temp))
      END FUNCTION fr

   END SUBROUTINE gfprep_winpxml

END MODULE m_gfprep_winpxml
