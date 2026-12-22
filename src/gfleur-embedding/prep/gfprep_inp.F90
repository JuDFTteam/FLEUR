!--------------------------------------------------------------------------------
! Copyright (c) 2026 Peter Grünberg Institut, Forschungszentrum Jülich, Germany
! This file is part of FLEUR and available as free software under the conditions
! of the MIT license as expressed in the LICENSE file in more detail.
!--------------------------------------------------------------------------------
MODULE m_gfprep_inp
   !Input of gfprep (&GFPREP namelist in gfprep_inp) and the layer geometry:
   !detection of the atomic planes of the bulk supercell or film, choice of
   !the embedding planes and the d, dt, c parameters of each layer.
   USE m_juDFT
   USE m_constants, ONLY: oUnit
   USE m_types_atoms
   USE m_types_cell
   IMPLICIT NONE
   PRIVATE
   PUBLIC :: t_gfprep_inp, t_layergeo, gfprep_read_inp, gfprep_geometry

   INTEGER, PARAMETER :: maxdim = 1000

   TYPE t_gfprep_inp
      !directory of the bulk calculation (with trailing /)
      CHARACTER(LEN=200) :: bulkdir = "./"
      !prefix of the layer input files: <prefix><i>_inp.xml
      CHARACTER(LEN=20)  :: prefix = "layer"
      !atoms closer than plane_tol in z belong to the same atomic plane
      REAL               :: plane_tol = 0.2
      !auto mode: atomic planes per layer and range of planes
      INTEGER            :: planes_per_layer = 1
      INTEGER            :: first_plane = 0, last_plane = 0
      !explicit embedding planes (cartesian z in a.u.)
      REAL, ALLOCATABLE  :: zplanes(:)
      !dt = d + dt_addon
      REAL               :: dt_addon = 1.5
      !constant shift of the potential, 999 means -V_int(G=0)
      REAL               :: vshift = 0.0
      LOGICAL, ALLOCATABLE :: spinflip(:)
      !2D k-point grid
      INTEGER            :: kgrid(2) = 0
      !Gmax of the layers relative to the bulk; the window transform of the
      !interstitial needs more plane waves than the bulk
      REAL               :: gmax_scale = 1.5
      !film: the vacuum embedding planes lie at +-(z1+zvac)
      REAL               :: zvac = 0.0
      !keep the operations that flip z in the layers; a layer of a stack with
      !a lead or a surface (charge mode) is not mirror symmetric: zmirror=f
      LOGICAL            :: zmirror = .TRUE.
      !energy contour of gf_en.charge: starts ewidth (Htr) below E_F, nen points (2**n-1);
      !semicore valence states need a larger ewidth
      REAL               :: ewidth = 1.0
      INTEGER            :: nen = 15
      !full k-mesh without symmetry reduction (substrate of incomm_inp)
      LOGICAL            :: kfull = .FALSE.
      !reduce the k-mesh with time reversal also with SOC (non-magnetic systems)
      LOGICAL            :: soc_timerev = .FALSE.
      !explicit k-list (count, then k1 k2 per line, fractional) instead of kgrid
      CHARACTER(LEN=200) :: kptsfile = ""
      !atomic planes of the lead layers (left: layer 1, right: layer nl), 0: no lead;
      !gfleur computes the embedding potential of a lead from its layer
      INTEGER            :: lead_planes(2) = 0
   END TYPE t_gfprep_inp

   TYPE t_layergeo
      !embedding planes, physical height, center
      REAL :: z1, z2, c, zc
      !width of the region containing the MT spheres and the film period
      REAL :: d, dt
      !layer of a film; side 1 (lower) or 2 (upper) borders the vacuum
      LOGICAL :: film = .FALSE.
      LOGICAL :: vac(2) = .FALSE.
      !lead layer (1: left, 2: right, 0: none) and the in-plane shift (internal
      !coordinates) of the lattice translation from one lead period to the next
      INTEGER :: lead = 0
      REAL    :: shift(2) = 0.0
   END TYPE t_layergeo

CONTAINS

   SUBROUTINE gfprep_read_inp(inp)
      !Reads the optional file gfprep_inp. All entries have defaults.
      TYPE(t_gfprep_inp), INTENT(OUT) :: inp

      CHARACTER(LEN=200) :: bulkdir
      CHARACTER(LEN=20)  :: prefix
      REAL    :: plane_tol, dt_addon, vshift, gmax_scale, zvac, ewidth
      INTEGER :: planes_per_layer, first_plane, last_plane, kgrid(2), nen
      REAL    :: zplanes(maxdim)
      LOGICAL :: spinflip(maxdim), zmirror, kfull, soc_timerev
      CHARACTER(LEN=200) :: kptsfile
      INTEGER :: lead_planes_left, lead_planes_right
      NAMELIST /GFPREP/ bulkdir, prefix, plane_tol, planes_per_layer, first_plane, &
         last_plane, zplanes, dt_addon, vshift, spinflip, kgrid, gmax_scale, zvac, zmirror, ewidth, nen, &
         kfull, kptsfile, soc_timerev, lead_planes_left, lead_planes_right

      LOGICAL :: l_exist
      INTEGER :: n, ios

      bulkdir = inp%bulkdir; prefix = inp%prefix
      plane_tol = inp%plane_tol; dt_addon = inp%dt_addon; vshift = inp%vshift
      planes_per_layer = inp%planes_per_layer
      first_plane = inp%first_plane; last_plane = inp%last_plane
      kgrid = inp%kgrid
      gmax_scale = inp%gmax_scale
      zvac = inp%zvac
      zmirror = inp%zmirror
      ewidth = inp%ewidth; nen = inp%nen
      kfull = inp%kfull; kptsfile = inp%kptsfile; soc_timerev = inp%soc_timerev
      lead_planes_left = inp%lead_planes(1); lead_planes_right = inp%lead_planes(2)
      zplanes = HUGE(1.0)
      spinflip = .FALSE.

      INQUIRE (FILE="gfprep_inp", EXIST=l_exist)
      IF (l_exist) THEN
         OPEN (99, FILE="gfprep_inp", STATUS="old", ACTION="read")
         READ (99, NML=GFPREP, IOSTAT=ios)
         CLOSE (99)
         IF (ios /= 0) CALL juDFT_error("Error reading &GFPREP in gfprep_inp", calledby="gfprep_read_inp")
      ELSE
         WRITE (*, *) "No gfprep_inp found, using defaults"
      END IF

      inp%bulkdir = ADJUSTL(bulkdir)
      n = LEN_TRIM(inp%bulkdir)
      IF (n == 0) THEN
         inp%bulkdir = "./"
      ELSE IF (inp%bulkdir(n:n) /= "/") THEN
         inp%bulkdir = TRIM(inp%bulkdir)//"/"
      END IF
      inp%prefix = prefix
      inp%plane_tol = plane_tol; inp%dt_addon = dt_addon; inp%vshift = vshift
      inp%planes_per_layer = planes_per_layer
      inp%first_plane = first_plane; inp%last_plane = last_plane
      inp%kgrid = kgrid
      inp%gmax_scale = gmax_scale
      inp%zmirror = zmirror
      inp%ewidth = ewidth; inp%nen = nen
      inp%kfull = kfull; inp%kptsfile = ADJUSTL(kptsfile); inp%soc_timerev = soc_timerev
      IF (inp%kfull .AND. LEN_TRIM(inp%kptsfile) > 0) &
         CALL juDFT_error("kfull and kptsfile exclude each other", calledby="gfprep_read_inp")
      inp%zvac = zvac
      IF (inp%gmax_scale < 1.0) CALL juDFT_error("gmax_scale<1", calledby="gfprep_read_inp")
      IF (inp%dt_addon <= 0.0) CALL juDFT_error("dt_addon must be positive", calledby="gfprep_read_inp")
      n = COUNT(zplanes < HUGE(1.0))
      IF (n > 0) THEN
         IF (n < 2) CALL juDFT_error("zplanes needs at least two planes", calledby="gfprep_read_inp")
         inp%zplanes = zplanes(:n)
         IF (ANY(inp%zplanes(2:) <= inp%zplanes(:n - 1))) then
           CALL juDFT_error("zplanes must be given in ascending order", calledby="gfprep_read_inp")
         end if
      END IF
      inp%spinflip = spinflip
      IF (inp%planes_per_layer < 1) CALL juDFT_error("planes_per_layer<1", calledby="gfprep_read_inp")
      inp%lead_planes = [lead_planes_left, lead_planes_right]
      IF (ANY(inp%lead_planes < 0)) CALL juDFT_error("lead_planes_left/right must not be negative", &
                                                     calledby="gfprep_read_inp")
      IF (ANY(inp%lead_planes > 0)) THEN
         IF (ALLOCATED(inp%zplanes)) CALL juDFT_error("lead_planes_left/right cannot be used with zplanes", &
                                                      calledby="gfprep_read_inp")
         !a stack with a lead is not mirror symmetric in z
         IF (inp%zmirror) WRITE (*, "(a)") "gfprep: zmirror=f for the stack with leads"
         inp%zmirror = .FALSE.
      END IF
   END SUBROUTINE gfprep_read_inp

   SUBROUTINE gfprep_geometry(inp, atoms, cell, l_film, geo)
      !Determines the embedding planes and the geometry of all layers and
      !documents the choice in gfprep_planes.txt. For a film, a layer range
      !that includes the outermost atomic plane ends at a vacuum embedding
      !plane at +-(z1+zvac).
      TYPE(t_gfprep_inp), INTENT(INOUT) :: inp
      TYPE(t_atoms), INTENT(IN)         :: atoms
      TYPE(t_cell), INTENT(IN)          :: cell
      LOGICAL, INTENT(IN)               :: l_film
      TYPE(t_layergeo), ALLOCATABLE, INTENT(OUT) :: geo(:)

      REAL, ALLOCATABLE :: zplane(:), zemb(:)
      INTEGER, ALLOCATABLE :: nplane(:), pstart(:)
      INTEGER :: np, nl, i, p0, na, ndev, nlead(2)
      REAL    :: cz, zs, zmin, zmax

      cz = cell%amat(3, 3)
      CALL priv_atomic_planes(atoms, cz, inp%plane_tol, l_film, zplane, nplane)
      np = SIZE(zplane)
      zs = cell%z1 + inp%zvac

      IF (ALLOCATED(inp%zplanes)) THEN
         zemb = inp%zplanes
      ELSE
         !auto mode: embedding planes between the atomic planes
         IF (inp%first_plane == 0) inp%first_plane = 1
         IF (inp%last_plane == 0) inp%last_plane = MERGE(np, inp%first_plane + np - 1, l_film)
         IF (inp%last_plane < inp%first_plane) CALL juDFT_error("last_plane<first_plane", calledby="gfprep_geometry")
         IF (l_film .AND. (inp%first_plane < 1 .OR. inp%last_plane > np)) then
           CALL juDFT_error("first_plane/last_plane outside the atomic planes of the film", calledby="gfprep_geometry")
         end if
         nlead = inp%lead_planes
         IF (ANY(nlead > 0) .AND. l_film) CALL juDFT_error("A film cannot be the source of a lead layer", &
                                                            hint="the lead must be bulk-like", calledby="gfprep_geometry")
         !first plane of every layer: left lead, device layers, right lead
         ndev = inp%last_plane - inp%first_plane + 1 - SUM(nlead)
         IF (ndev < 0) CALL juDFT_error("Fewer planes than the lead layers need", calledby="gfprep_geometry")
         IF (MOD(ndev, inp%planes_per_layer) /= 0) then
           CALL juDFT_error("Number of planes is not a multiple of planes_per_layer", &
                            hint="planes first_plane..last_plane without the lead planes", calledby="gfprep_geometry")
         end if
         nl = ndev/inp%planes_per_layer + COUNT(nlead > 0)
         ALLOCATE (pstart(nl + 1))
         pstart(1) = inp%first_plane
         DO i = 1, nl
            IF (i == 1 .AND. nlead(1) > 0) THEN
               pstart(i + 1) = pstart(i) + nlead(1)
            ELSE IF (i == nl .AND. nlead(2) > 0) THEN
               pstart(i + 1) = pstart(i) + nlead(2)
            ELSE
               pstart(i + 1) = pstart(i) + inp%planes_per_layer
            END IF
         END DO
         ALLOCATE (zemb(nl + 1))
         DO i = 0, nl
            p0 = pstart(i + 1)
            IF (l_film .AND. p0 == 1) THEN
               zemb(i + 1) = -zs
            ELSE IF (l_film .AND. p0 == np + 1) THEN
               zemb(i + 1) = zs
            ELSE
               zemb(i + 1) = 0.5*(priv_zplane(p0 - 1) + priv_zplane(p0))
            END IF
         END DO
      END IF

      nl = SIZE(zemb) - 1
      ALLOCATE (geo(nl))
      DO i = 1, nl
         CALL priv_layer_geometry(atoms, cz, l_film, zemb(i), zemb(i + 1), inp%dt_addon, geo(i))
      END DO
      !lead layers: one period of the crystal, the planes cut no MT sphere
      IF (inp%lead_planes(1) > 0) THEN
         geo(1)%lead = 1
         CALL priv_lead_period(atoms, cz, zplane, inp%first_plane, inp%lead_planes(1), geo(1))
      END IF
      IF (inp%lead_planes(2) > 0) THEN
         geo(nl)%lead = 2
         CALL priv_lead_period(atoms, cz, zplane, inp%last_plane - inp%lead_planes(2) + 1, &
                               inp%lead_planes(2), geo(nl))
      END IF
      IF (l_film) THEN
         !a side borders the vacuum if no atom lies beyond its plane
         zmin = MINVAL(atoms%pos(3, :atoms%nat))
         zmax = MAXVAL(atoms%pos(3, :atoms%nat))
         geo(1)%vac(1) = zemb(1) < zmin
         geo(nl)%vac(2) = zemb(nl + 1) > zmax
         DO na = 1, atoms%nat
            IF ((geo(1)%vac(1) .AND. atoms%pos(3, na) - atoms%rmt(atoms%itype(na)) < zemb(1)) .OR. &
                (geo(nl)%vac(2) .AND. atoms%pos(3, na) + atoms%rmt(atoms%itype(na)) > zemb(nl + 1))) then
              CALL juDFT_error("A vacuum embedding plane cuts a MT sphere", hint="increase zvac", &
                               calledby="gfprep_geometry")
            end if
         END DO
      ELSE IF (ABS(SUM(geo(:)%c)/cz - NINT(SUM(geo(:)%c)/cz)) > 1.0E-6) THEN
         WRITE (*, "(a)") "gfprep: note, the layers do not cover an integer number of bulk periods"
         WRITE (oUnit, "(a)") "gfprep: note, the layers do not cover an integer number of bulk periods"
      END IF

      !document the setup
      OPEN (98, FILE="gfprep_planes.txt", STATUS="replace", ACTION="write")
      IF (l_film) THEN
         WRITE (98, "(a)") "# atomic planes of the film"
      ELSE
         WRITE (98, "(a)") "# atomic planes of the bulk supercell (one period)"
      END IF
      WRITE (98, "(a)") "# plane     z(a.u.)  atoms"
      DO i = 1, np
         WRITE (98, "(i7,f12.6,i7)") i, zplane(i), nplane(i)
      END DO
      WRITE (98, "(a)") "# layers: z1, z2 = embedding planes, c = z2-z1, d, dt"
      WRITE (98, "(a)") "# layer         z1          z2           c           d          dt"
      DO i = 1, nl
         WRITE (98, "(i7,5f12.6)") i, geo(i)%z1, geo(i)%z2, geo(i)%c, geo(i)%d, geo(i)%dt
      END DO
      IF (geo(1)%vac(1)) WRITE (98, "(a,f12.6)") "# vacuum embedding plane below layer 1 at z=", geo(1)%z1
      IF (geo(nl)%vac(2)) WRITE (98, "(a,i0,a,f12.6)") "# vacuum embedding plane above layer ", nl, " at z=", geo(nl)%z2
      DO i = 1, nl
         IF (geo(i)%lead > 0) WRITE (98, "(a,i0,a,a,a,2f10.6)") "# layer ", i, " is the ", &
            TRIM(MERGE("left ", "right", geo(i)%lead == 1)), " lead, in-plane shift per period:", geo(i)%shift
      END DO
      WRITE (98, "(a)") "# to change the embedding planes set zplanes=... in &GFPREP"
      CLOSE (98)
      IF (l_film) THEN
         WRITE (oUnit, "(a,i0,a)") "gfprep: ", np, " atomic planes in the film"
      ELSE
         WRITE (oUnit, "(a,i0,a)") "gfprep: ", np, " atomic planes per bulk period"
      END IF
      DO i = 1, nl
         WRITE (oUnit, "(a,i4,a,2f12.6,a,3f12.6,a,2l2)") "layer", i, " planes:", geo(i)%z1, geo(i)%z2, &
            " c,d,dt:", geo(i)%c, geo(i)%d, geo(i)%dt, " vacuum:", geo(i)%vac
         IF (geo(i)%lead > 0) WRITE (oUnit, "(a,i4,a,2f10.6)") "layer", i, &
            " is a lead layer, in-plane shift per period:", geo(i)%shift
      END DO

   CONTAINS
      REAL FUNCTION priv_zplane(p)
         !z of atomic plane p, continued periodically beyond one period
         INTEGER, INTENT(IN) :: p
         INTEGER :: ip, iper
         iper = FLOOR(REAL(p - 1)/np)
         ip = p - iper*np
         priv_zplane = zplane(ip) + iper*cz
      END FUNCTION priv_zplane
   END SUBROUTINE gfprep_geometry

   SUBROUTINE priv_lead_period(atoms, cz, zplane, p0, n, geo)
      !The n atomic planes p0..p0+n-1 of a lead layer must be a period of the
      !bulk: plane p+n is plane p translated by (shift, dz) for every plane p,
      !with dz = c of the layer. Determines the in-plane shift (internal
      !coordinates) and checks that the planes of the layer cut no MT sphere.
      TYPE(t_atoms), INTENT(IN)       :: atoms
      REAL, INTENT(IN)                :: cz, zplane(:)
      INTEGER, INTENT(IN)             :: p0, n
      TYPE(t_layergeo), INTENT(INOUT) :: geo

      INTEGER :: np, na, nb, ip, iq, ia0, cand, i3
      INTEGER :: iplane(atoms%nat)
      REAL    :: d(2), dz, z
      LOGICAL :: l_ok
      REAL, PARAMETER :: eps = 1.0E-4

      np = SIZE(zplane)
      DO na = 1, atoms%nat
         iplane(na) = MINLOC(ABS(MODULO(atoms%pos(3, na) - zplane + 0.5*cz, cz) - 0.5*cz), 1)
      END DO
      !vertical period: z(p+n)-z(p) must be the same for every plane and equal c
      DO ip = 1, np
         dz = priv_z(ip + n) - priv_z(ip)
         IF (ABS(dz - geo%c) > eps) CALL juDFT_error("The planes of a lead layer are no period of the bulk", &
                                                    hint="choose lead_planes as a multiple of the stacking period", &
                                                    calledby="gfprep_geometry")
      END DO
      !in-plane shift: candidates from the first atom of plane p0
      ip = MODULO(p0 - 1, np) + 1
      iq = MODULO(p0 + n - 1, np) + 1
      ia0 = FINDLOC(iplane, ip, 1)
      l_ok = .FALSE.
      DO cand = 1, atoms%nat
         IF (iplane(cand) /= iq .OR. .NOT. priv_same(ia0, cand)) CYCLE
         d = atoms%taual(1:2, cand) - atoms%taual(1:2, ia0)
         d = d - NINT(d)
         l_ok = priv_maps(d)
         IF (l_ok) EXIT
      END DO
      IF (.NOT. l_ok) CALL juDFT_error("The planes of a lead layer are no period of the bulk", &
                                       hint="choose lead_planes as a multiple of the stacking period", &
                                       calledby="gfprep_geometry")
      !a shift of exactly 1/2 is written as +1/2
      WHERE (ABS(d + 0.5) < eps) d = 0.5
      geo%shift = d
      !no MT sphere may reach through the planes of the lead layer
      DO na = 1, atoms%nat
         DO i3 = FLOOR(geo%z1/cz) - 2, CEILING(geo%z2/cz) + 2
            z = atoms%pos(3, na) + i3*cz
            IF (ABS(z - geo%z1) < atoms%rmt(atoms%itype(na)) .OR. ABS(z - geo%z2) < atoms%rmt(atoms%itype(na))) THEN
               CALL juDFT_error("A plane of a lead layer cuts a MT sphere", hint="reduce the MT radii of the bulk", &
                                calledby="gfprep_geometry")
            END IF
         END DO
      END DO

   CONTAINS
      REAL FUNCTION priv_z(p)
         !z of plane p, continued periodically
         INTEGER, INTENT(IN) :: p
         INTEGER :: iper
         iper = FLOOR(REAL(p - 1)/np)
         priv_z = zplane(p - iper*np) + iper*cz
      END FUNCTION priv_z

      LOGICAL FUNCTION priv_same(a, b)
         INTEGER, INTENT(IN) :: a, b
         priv_same = atoms%nz(atoms%itype(a)) == atoms%nz(atoms%itype(b)) .AND. &
                     ABS(atoms%rmt(atoms%itype(a)) - atoms%rmt(atoms%itype(b))) < eps
      END FUNCTION priv_same

      LOGICAL FUNCTION priv_maps(shift)
         !every atom of plane p has an equal atom at +shift in plane p+n
         REAL, INTENT(IN) :: shift(2)
         REAL    :: t(2)
         INTEGER :: a, b
         LOGICAL :: l_found
         priv_maps = .FALSE.
         DO a = 1, atoms%nat
            l_found = .FALSE.
            DO b = 1, atoms%nat
               IF (iplane(b) /= MODULO(iplane(a) + n - 1, np) + 1 .OR. .NOT. priv_same(a, b)) CYCLE
               t = atoms%taual(1:2, b) - atoms%taual(1:2, a) - shift
               IF (ALL(ABS(t - NINT(t)) < eps)) THEN
                  l_found = .TRUE.
                  EXIT
               END IF
            END DO
            IF (.NOT. l_found) RETURN
         END DO
         priv_maps = .TRUE.
      END FUNCTION priv_maps
   END SUBROUTINE priv_lead_period

   SUBROUTINE priv_atomic_planes(atoms, cz, tol, l_film, zplane, nplane)
      !Groups the atoms of one bulk period (or of the film) into planes along z
      TYPE(t_atoms), INTENT(IN)         :: atoms
      REAL, INTENT(IN)                  :: cz, tol
      LOGICAL, INTENT(IN)               :: l_film
      REAL, ALLOCATABLE, INTENT(OUT)    :: zplane(:)
      INTEGER, ALLOCATABLE, INTENT(OUT) :: nplane(:)

      REAL    :: zs(atoms%nat), zsum(atoms%nat)
      INTEGER :: cnt(atoms%nat)
      INTEGER :: na, i, j, np

      IF (l_film) THEN
         zs = atoms%pos(3, :atoms%nat)
      ELSE
         zs = MODULO(atoms%pos(3, :atoms%nat), cz)
      END IF
      !insertion sort, nat is small
      DO i = 2, atoms%nat
         DO j = i, 2, -1
            IF (zs(j) >= zs(j - 1)) EXIT
            zs(j - 1:j) = [zs(j), zs(j - 1)]
         END DO
      END DO
      np = 1; zsum(1) = zs(1); cnt(1) = 1
      DO na = 2, atoms%nat
         IF (zs(na) - zs(na - 1) < tol) THEN
            zsum(np) = zsum(np) + zs(na); cnt(np) = cnt(np) + 1
         ELSE
            np = np + 1; zsum(np) = zs(na); cnt(np) = 1
         END IF
      END DO
      !merge a plane split by the periodic boundary
      IF (.NOT. l_film .AND. np > 1 .AND. zs(1) + cz - zs(atoms%nat) < tol) THEN
         zsum(1) = zsum(1) + zsum(np) - cnt(np)*cz
         cnt(1) = cnt(1) + cnt(np)
         np = np - 1
      END IF
      !a merged first plane may lie slightly below 0, the order is kept
      ALLOCATE (zplane(np), nplane(np))
      zplane = zsum(:np)/cnt(:np)
      nplane = cnt(:np)
   END SUBROUTINE priv_atomic_planes

   SUBROUTINE priv_layer_geometry(atoms, cz, l_film, z1, z2, dt_addon, geo)
      !Geometry of the layer between the planes z1<z2: d is the smallest
      !symmetric slab around the center containing the MT spheres of all
      !atoms between the planes (at least c)
      TYPE(t_atoms), INTENT(IN)     :: atoms
      REAL, INTENT(IN)              :: cz, z1, z2, dt_addon
      LOGICAL, INTENT(IN)           :: l_film
      TYPE(t_layergeo), INTENT(OUT) :: geo

      INTEGER :: na, i3, i3lo, i3hi
      REAL    :: z, ext
      LOGICAL :: l_found
      REAL, PARAMETER :: eps = 1.0E-6

      geo%z1 = z1; geo%z2 = z2
      geo%c = z2 - z1
      geo%zc = 0.5*(z1 + z2)
      geo%film = l_film
      IF (geo%c <= 0.0) CALL juDFT_error("Embedding planes not ascending", calledby="gfprep_geometry")
      ext = 0.5*geo%c
      l_found = .FALSE.
      i3lo = FLOOR(z1/cz) - 2; i3hi = CEILING(z2/cz) + 2
      IF (l_film) THEN
         i3lo = 0; i3hi = 0
      END IF
      DO na = 1, atoms%nat
         DO i3 = i3lo, i3hi
            z = atoms%pos(3, na) + i3*cz
            IF (ABS(z - z1) < eps .OR. ABS(z - z2) < eps) then
              CALL juDFT_error("An atom lies on an embedding plane", calledby="gfprep_geometry")
            end if
            IF (z > z1 .AND. z < z2) THEN
               l_found = .TRUE.
               ext = MAX(ext, ABS(z - geo%zc) + atoms%rmt(atoms%itype(na)))
            END IF
         END DO
      END DO
      IF (.NOT. l_found) CALL juDFT_error("No atoms between two embedding planes", calledby="gfprep_geometry")
      geo%d = 2.0*ext + 1.0E-4
      geo%dt = geo%d + dt_addon
   END SUBROUTINE priv_layer_geometry

END MODULE m_gfprep_inp
