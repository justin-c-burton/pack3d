!=======================================================================================
!  pack3d.f90
!
!  Copyright (c) 2026 Justin C. Burton. MIT license: see the LICENSE file.
!  Documentation: README.md.
!
!  Makes one packing of soft spheres in a periodic cube: places the particles at
!  random (an infinite-temperature start), then takes them to the nearest potential
!  energy minimum with either FIRE or steepest descent, and writes the result.
!
!  ---------------------------------------------------------------------------------
!  UNITS (as in Burton & Nagel, Phys. Rev. E 93, 032905, 2016)
!
!    length   sigma = radius of the SMALL particles (small radius = 1, large = RATIO)
!    energy   epsilon (the pair energy scale)
!    pressure epsilon/sigma^3
!    force    epsilon/sigma
!
!  MODEL
!    Two spheres i, j with contact distance s = R_i + R_j and center distance r < s
!    interact through
!
!        V(r) = (epsilon/a) (1 - r/s)^a ,    a = EXPONENT (2 harmonic, 2.5 Hertzian)
!
!    and do not interact when r >= s.  With a = 2.5 this is Eq. (1) of the paper.
!    The default system is the paper's: a 50:50 mixture of radii 1 and 1.4.
!
!  ---------------------------------------------------------------------------------
!  USAGE  (arguments are key=value pairs, in any order; all are optional)
!
!    pack3d N=1000 phi=0.70 seed=1 method=sd out=packing.txt
!
!    N=1000          number of particles
!    phi=0.70        volume fraction
!    seed=1          random seed (integer >= 0); the same seed gives the same start
!                    on every computer and compiler
!    method=fire     fire = FIRE (fast, inertial)
!                    sd   = steepest descent, i.e. the gradient flow dx/dt = F
!                           (finds the minimum whose basin of attraction holds the start)
!    exponent=2.5    interaction exponent a
!    ratio=1.4       large radius / small radius  (ratio=1 gives a monodisperse system)
!    fraclarge=0.5   fraction of particles that are large
!    tol=1e-13       stop when the largest force component, in units of epsilon/sigma,
!                    is below tol
!    sdtol=1e-12     steepest descent only: allowed position error of each step, in
!                    units of sigma (see the note on inherent states below)
!    maxsteps=0      give up after this many steps (0 = 10^7 for FIRE, 10^8 for sd)
!    out=packing_<method>_<seed>.txt   output file
!
!  ---------------------------------------------------------------------------------
!  OUTPUT FILE (plain text)
!
!    Header lines start with '#' and hold "name value" pairs:
!      N, phi, box_length (L, in sigma), seed, method, exponent, ratio, fraclarge,
!      energy (total, in epsilon), energy_per_particle, pressure (epsilon/sigma^3),
!      max_force (largest force component at the end, epsilon/sigma), converged (1/0),
!      steps, force_evaluations, list_rebuilds,
!      wall_time_seconds  (wall-clock time of the minimization only),
!      model_time         (total time integrated by the minimizer: FIRE time in units
!                          of sqrt(m sigma^2/epsilon); steepest-descent time in units
!                          of zeta sigma^2/epsilon, zeta = friction coefficient),
!      contacts (number of bonds).
!
!    Then a line "PARTICLES N" followed by N lines:
!        index   x   y   z   radius   number_of_contacts
!      positions lie in the box -L/2 <= x, y, z < L/2.
!
!    Then a line "BONDS M" followed by M lines, one per touching pair (i < j):
!        i   j   overlap
!      where overlap = 1 - r_ij/(R_i + R_j) > 0.  These are all pairs with a nonzero
!      force, i.e. the contact network.  Rattlers are particles with few or no bonds.
!
!  The pressure is the virial pressure  P = (1/3V) sum_bonds r_ij |F_ij|.
!
!  ---------------------------------------------------------------------------------
!  METHODS
!
!    Neighbor (Verlet) list built from cells of side >= 2*RMAX + skin, particles sorted
!    by cell at each rebuild.  Internally the box has length 1; results are converted
!    to sigma units on output.
!
!    FIRE: Bitzek et al., PRL 97, 170201 (2006), with the safeguards of FIRE 2.0,
!          Guenole et al., Comput. Mater. Sci. 175, 109584 (2020).
!
!    Steepest descent: integrates the gradient flow dx/dt = F with the adaptive
!          Dormand-Prince 5(4) Runge-Kutta method.  Each step is shrunk until its
!          estimated position error is below sdtol, so the path follows the true
!          gradient flow and ends in the minimum whose basin holds the start.
!          Smaller sdtol = more faithful path, more steps.  How small is small enough
!          depends on N: see the note on inherent states below.
!
!    Random numbers: L'Ecuyer's MRG32k3a generator, written in exact double precision
!          arithmetic so that a seed gives identical positions everywhere.
!
!  ---------------------------------------------------------------------------------
!  NOTE ON INHERENT STATES (tested at phi = 0.70, Hertzian, 50:50, ratio 1.4)
!
!    The minimum that steepest descent reaches can depend on sdtol, because the
!    gradient flow from a random start passes close to many saddles.  Tests:
!      N = 100:  sdtol = 1e-6, 1e-8 and 1e-10 all gave the same minimum as an
!                independent stiff (implicit) integration of the gradient flow, in
!                5 of 5 starts.  FIRE gave a different minimum in all 5.
!      N = 1000: the minimum kept changing down to sdtol = 1e-10 or 1e-11, then stayed
!                fixed (1e-11, 1e-12, 1e-13 agreed), in 4 of 4 starts checked.
!    Larger systems need smaller sdtol, and the cost rises.  To check a packing,
!    run the same seed again with sdtol ten times smaller and compare the two
!    (compare_packings.py does this).
!
!    Rattlers (particles with fewer than 4 contacts) have no restoring force, so
!    where they end up inside their cages depends on the path.  Compare inherent
!    states using the other particles only, after removing a uniform shift.
!=======================================================================================


!=======================================================================================
!  Module: portable random number generator (MRG32k3a)
!=======================================================================================
module rng
  implicit none
  integer, parameter, private :: dp = kind(1d0)
  real(dp), parameter, private :: m1 = 4294967087d0, m2 = 4294944443d0
  real(dp), parameter, private :: a12 = 1403580d0, a13n = 810728d0
  real(dp), parameter, private :: a21 = 527612d0,  a23n = 1370589d0
  real(dp), parameter, private :: norm = 2.328306549295727688d-10
  real(dp), private :: s1(3), s2(3)        ! generator state

contains

  ! Set the state from a seed. A simple LCG, exact in double precision, spreads the
  ! seed over the six state words; the first draws are then discarded.
  subroutine rng_seed(seed)
    integer, intent(in) :: seed
    real(dp) :: z
    integer :: k
    real(dp) :: dummy
    z = modulo(real(seed, dp), 4294967296d0)
    do k = 1, 3
      z = modulo(69069d0*z + 1d0, 4294967296d0)
      s1(k) = 1d0 + modulo(z, m1 - 1d0)        ! in 1 .. m1-1, never all zero
    end do
    do k = 1, 3
      z = modulo(69069d0*z + 1d0, 4294967296d0)
      s2(k) = 1d0 + modulo(z, m2 - 1d0)
    end do
    do k = 1, 20
      dummy = rng_uniform()
    end do
  end subroutine rng_seed

  ! One uniform number in (0, 1). All products are below 2^53, so exact.
  real(dp) function rng_uniform()
    real(dp) :: p1, p2
    p1 = a12*s1(2) - a13n*s1(1)
    p1 = p1 - m1*floor(p1/m1)
    s1(1) = s1(2); s1(2) = s1(3); s1(3) = p1
    p2 = a21*s2(3) - a23n*s2(1)
    p2 = p2 - m2*floor(p2/m2)
    s2(1) = s2(2); s2(2) = s2(3); s2(3) = p2
    if (p1 <= p2) then
      rng_uniform = (p1 - p2 + m1)*norm
    else
      rng_uniform = (p1 - p2)*norm
    end if
  end function rng_uniform

end module rng


!=======================================================================================
!  Module: particle data, neighbor list, forces, energy and pressure
!=======================================================================================
module packing
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  integer, parameter :: dp = real64

  ! ----- particles (stored in cell order; id maps a storage slot to the original index)
  integer :: npar
  real(dp), allocatable :: x(:,:)          ! positions (3,npar), unit box, [-0.5,0.5)
  real(dp), allocatable :: v(:,:)          ! FIRE velocities
  real(dp), allocatable :: f(:,:)          ! forces
  real(dp), allocatable :: r(:)            ! radii (unit-box units)
  integer,  allocatable :: id(:)           ! id(i) = original index of the particle in slot i

  ! ----- interaction: V = (1/a) ovl^a, force factor ovl^(a-1); powmode picks a fast path
  real(dp) :: expo
  integer  :: powmode                      ! 1: a = 2,  2: a = 2.5,  0: any other a

  ! ----- neighbor list: half list in compressed-row form (neighbors j > i of i are
  !       nbr(nstart(i)) ... nbr(nstart(i+1)-1))
  integer,  allocatable :: nstart(:), nbr(:)
  real(dp), allocatable :: xref(:,:)       ! positions when the list was built
  real(dp) :: skin, rmax
  real(dp) :: rebuild_frac = 0.5d0         ! rebuild once a particle moves rebuild_frac*skin
  integer  :: n_rebuilds = 0, n_forces = 0

  ! ----- cells (lbox = 0: box too small, check all pairs)
  integer :: lbox, ncell
  integer, allocatable :: cstart(:), stencil(:,:)

contains

  !-------------------------------------------------------------------------------------
  !  Choose the cell grid and tabulate each cell's 27 neighbors (periodic wrap).
  !-------------------------------------------------------------------------------------
  subroutine setup_cells()
    integer :: c, d1, d2, d3, l1, l2, l3, n
    lbox = floor(1d0 / (2d0*rmax + skin))  ! cells at least one list cutoff wide
    if (lbox < 3) then
      lbox = 0
      ncell = 0
      return
    end if
    ncell = lbox**3
    allocate(cstart(ncell + 1), stencil(27, ncell))
    do d1 = 0, lbox - 1
      do d2 = 0, lbox - 1
        do d3 = 0, lbox - 1
          c = cell_number(d1, d2, d3)
          n = 0
          do l1 = -1, 1
            do l2 = -1, 1
              do l3 = -1, 1
                n = n + 1
                stencil(n, c) = cell_number(modulo(d1 + l1, lbox), &
                                            modulo(d2 + l2, lbox), &
                                            modulo(d3 + l3, lbox))
              end do
            end do
          end do
        end do
      end do
    end do
  end subroutine setup_cells

  pure integer function cell_number(d1, d2, d3)
    integer, intent(in) :: d1, d2, d3
    cell_number = (d1*lbox + d2)*lbox + d3 + 1
  end function cell_number

  !-------------------------------------------------------------------------------------
  !  Sort particles by cell (counting sort) and reorder every per-particle array.
  !  Particles of cell c then occupy slots cstart(c) .. cstart(c+1)-1.
  !-------------------------------------------------------------------------------------
  subroutine sort_into_cells()
    integer :: i, c, d(3)
    integer, allocatable :: cellof(:), next(:), perm(:)
    allocate(cellof(npar), next(ncell), perm(npar))
    cstart = 0
    do i = 1, npar
      d = min(lbox - 1, max(0, floor(lbox*(x(:,i) + 0.5d0))))
      c = cell_number(d(1), d(2), d(3))
      cellof(i) = c
      cstart(c + 1) = cstart(c + 1) + 1
    end do
    cstart(1) = 1
    do c = 1, ncell
      cstart(c + 1) = cstart(c + 1) + cstart(c)
    end do
    next = cstart(1:ncell)
    do i = 1, npar
      c = cellof(i)
      perm(next(c)) = i
      next(c) = next(c) + 1
    end do
    x = x(:,perm)
    v = v(:,perm)
    r = r(perm)
    id = id(perm)
  end subroutine sort_into_cells

  !-------------------------------------------------------------------------------------
  !  Rebuild the neighbor list: every pair (i < j) closer than R_i + R_j + skin.
  !-------------------------------------------------------------------------------------
  subroutine build_list()
    integer :: i, j, c, m, c2, cnt
    cnt = 0
    if (lbox == 0) then
      do i = 1, npar
        nstart(i) = cnt + 1
        do j = i + 1, npar
          call add_if_close(i, j)
        end do
      end do
    else
      call sort_into_cells()
      do c = 1, ncell
        do i = cstart(c), cstart(c + 1) - 1
          nstart(i) = cnt + 1
          do m = 1, 27
            c2 = stencil(m, c)
            do j = max(i + 1, cstart(c2)), cstart(c2 + 1) - 1
              call add_if_close(i, j)
            end do
          end do
        end do
      end do
    end if
    nstart(npar + 1) = cnt + 1
    xref = x
    n_rebuilds = n_rebuilds + 1

  contains

    subroutine add_if_close(i1, j1)
      integer, intent(in) :: i1, j1
      real(dp) :: dr(3), cut
      integer, allocatable :: bigger(:)
      dr = x(:,i1) - x(:,j1)
      dr = dr - floor(dr + 0.5d0)
      cut = r(i1) + r(j1) + skin
      if (dot3(dr, dr) >= cut*cut) return
      if (cnt == size(nbr)) then           ! list full: double its length
        allocate(bigger(2*size(nbr)))
        bigger(1:cnt) = nbr(1:cnt)
        call move_alloc(bigger, nbr)
      end if
      cnt = cnt + 1
      nbr(cnt) = j1
    end subroutine add_if_close

  end subroutine build_list

  !-------------------------------------------------------------------------------------
  !  Force factor g for a pair: the force on i is g*dr, with dr = x_i - x_j.
  !  |F| = ovl^(a-1)/s, so g = ovl^(a-1)/(s*dist).
  !-------------------------------------------------------------------------------------
  pure real(dp) function pair_factor(ovl, s, dist)
    real(dp), intent(in) :: ovl, s, dist
    select case (powmode)
    case (1)                               ! a = 2   (harmonic)
      pair_factor = ovl
    case (2)                               ! a = 2.5 (Hertzian)
      pair_factor = ovl*sqrt(ovl)
    case default
      pair_factor = ovl**(expo - 1d0)
    end select
    pair_factor = pair_factor/(s*dist)
  end function pair_factor

  !-------------------------------------------------------------------------------------
  !  Forces at positions xx (normally x itself) into ff, using the current list.
  !-------------------------------------------------------------------------------------
  subroutine compute_forces(xx, ff)
    real(dp), intent(in)  :: xx(:,:)
    real(dp), intent(out) :: ff(:,:)
    integer :: i, j, k
    real(dp) :: xi(3), ri, fi(3), dr(3), s, d2, dist, g
    ff = 0d0
    do i = 1, npar
      xi = xx(:,i)
      ri = r(i)
      fi = 0d0
      do k = nstart(i), nstart(i + 1) - 1
        j = nbr(k)
        dr = xi - xx(:,j)                  ! vector from j to i,
        dr = dr - floor(dr + 0.5d0)        ! nearest periodic image (inlined for speed)
        s = ri + r(j)
        d2 = dot3(dr, dr)
        if (d2 >= s*s) cycle               ! not touching
        dist = sqrt(d2)
        g = pair_factor(1d0 - dist/s, s, dist)
        fi = fi + g*dr
        ff(:,j) = ff(:,j) - g*dr
      end do
      ff(:,i) = ff(:,i) + fi
    end do
    n_forces = n_forces + 1
  end subroutine compute_forces

  !-------------------------------------------------------------------------------------
  !  True once any particle has moved rebuild_frac*skin since the last list build.
  !-------------------------------------------------------------------------------------
  logical function list_is_stale()
    integer :: i
    real(dp) :: dr(3), limit2
    limit2 = (rebuild_frac*skin)**2
    list_is_stale = .false.
    do i = 1, npar
      dr = x(:,i) - xref(:,i)
      dr = dr - floor(dr + 0.5d0)
      if (dot3(dr, dr) >= limit2) then
        list_is_stale = .true.
        return
      end if
    end do
  end function list_is_stale

  pure real(dp) function dot3(a, b)
    real(dp), intent(in) :: a(3), b(3)
    dot3 = a(1)*b(1) + a(2)*b(2) + a(3)*b(3)
  end function dot3

  ! Largest |F_i| (vector length) over particles.
  real(dp) function max_force_norm(ff)
    real(dp), intent(in) :: ff(:,:)
    integer :: i
    max_force_norm = 0d0
    do i = 1, npar
      max_force_norm = max(max_force_norm, dot3(ff(:,i), ff(:,i)))
    end do
    max_force_norm = sqrt(max_force_norm)
  end function max_force_norm

end module packing


!=======================================================================================
!  Module: the two minimizers
!=======================================================================================
module minimizers
  use packing
  implicit none

contains

  !-------------------------------------------------------------------------------------
  !  FIRE. On return: steps taken, integrated time (unit-box units), converged flag.
  !  ftol is the force tolerance in unit-box units.
  !-------------------------------------------------------------------------------------
  subroutine run_fire(dt0, ftol, maxsteps, steps, ttot, converged)
    real(dp), intent(in)  :: dt0, ftol
    integer,  intent(in)  :: maxsteps
    integer,  intent(out) :: steps
    real(dp), intent(out) :: ttot
    logical,  intent(out) :: converged

    real(dp), parameter :: FINC = 1.1d0, FDEC = 0.5d0, ALPHA0 = 0.1d0, FALPHA = 0.99d0
    integer,  parameter :: NDELAY = 5, NNEGMAX = 2000
    real(dp) :: dt, dtmax, dtmin, mix, power, vnorm, fnorm
    integer  :: step, n_down, n_up

    rebuild_frac = 0.5d0
    dt = dt0; dtmax = 10d0*dt0; dtmin = 0.02d0*dt0
    mix = ALPHA0; n_down = 0; n_up = 0
    v = 0d0; ttot = 0d0; converged = .false.; steps = 0
    call compute_forces(x, f)
    if (maxval(abs(f)) < ftol) then
      converged = .true.
      return
    end if

    do step = 1, maxsteps
      steps = step
      ! 1. adapt the step from the power P = F.v
      power = sum(f*v)
      if (power > 0d0) then
        n_down = n_down + 1; n_up = 0
        if (n_down > NDELAY) then
          dt = min(dt*FINC, dtmax)
          mix = mix*FALPHA
        end if
      else
        n_down = 0; n_up = n_up + 1
        if (n_up > NNEGMAX) exit
        if (step > NDELAY) then
          if (dt*FDEC >= dtmin) dt = dt*FDEC
          mix = ALPHA0
        end if
        x = x - 0.5d0*dt*v                 ! back up half a step
        v = 0d0
      end if

      ! 2. velocity Verlet with FIRE mixing after the first half kick
      v = v + 0.5d0*dt*f
      vnorm = sqrt(sum(v*v)); fnorm = sqrt(sum(f*f))
      if (fnorm > 0d0) v = (1d0 - mix)*v + (mix*vnorm/fnorm)*f
      x = x + dt*v
      x = x - floor(x + 0.5d0)
      ttot = ttot + dt
      if (list_is_stale()) call build_list()
      call compute_forces(x, f)
      v = v + 0.5d0*dt*f

      ! 3. converged?
      if (maxval(abs(f)) < ftol) then
        converged = .true.
        exit
      end if
    end do
  end subroutine run_fire

  !-------------------------------------------------------------------------------------
  !  Steepest descent: the gradient flow dx/dt = F, integrated with the adaptive
  !  Dormand-Prince 5(4) Runge-Kutta method (the method of MATLAB's ode45).  Each step
  !  uses 6 new force evaluations (the 7th is reused as the first of the next step) and
  !  gives a 5th-order solution plus an error estimate from the embedded 4th-order one.
  !
  !  A step is accepted when the error estimate (largest particle position error) is
  !  below   min( errtol, RTOL * step length ).
  !    errtol keeps the path close to the true gradient flow, which decides which
  !           minimum is reached (the basin of attraction of the start).
  !    RTOL   matters only near the minimum: with an absolute bound alone the step
  !           settles at the stability limit, where the stiffest modes stop decaying.
  !  dt is then scaled toward the largest step meeting that bound.
  !
  !  A stage position must stay within skin/2 of where the neighbor list was built,
  !  otherwise the step is retried with half the dt, so the list is always valid.
  !  errtol and ftol are in unit-box units.
  !-------------------------------------------------------------------------------------
  subroutine run_sd(errtol, ftol, maxsteps, steps, ttot, converged)
    real(dp), intent(in)  :: errtol, ftol
    integer,  intent(in)  :: maxsteps
    integer,  intent(out) :: steps
    real(dp), intent(out) :: ttot
    logical,  intent(out) :: converged

    ! Dormand-Prince coefficients
    real(dp), parameter :: A21 = 1d0/5d0
    real(dp), parameter :: A31 = 3d0/40d0, A32 = 9d0/40d0
    real(dp), parameter :: A41 = 44d0/45d0, A42 = -56d0/15d0, A43 = 32d0/9d0
    real(dp), parameter :: A51 = 19372d0/6561d0, A52 = -25360d0/2187d0, &
                           A53 = 64448d0/6561d0, A54 = -212d0/729d0
    real(dp), parameter :: A61 = 9017d0/3168d0, A62 = -355d0/33d0, A63 = 46732d0/5247d0, &
                           A64 = 49d0/176d0, A65 = -5103d0/18656d0
    real(dp), parameter :: B1 = 35d0/384d0, B3 = 500d0/1113d0, B4 = 125d0/192d0, &
                           B5 = -2187d0/6784d0, B6 = 11d0/84d0
    ! error weights: 5th-order minus 4th-order solution
    real(dp), parameter :: E1 = 71d0/57600d0, E3 = -71d0/16695d0, E4 = 71d0/1920d0, &
                           E5 = -17253d0/339200d0, E6 = 22d0/525d0, E7 = -1d0/40d0
    real(dp), parameter :: RTOL = 0.1d0      ! relative part of the error bound
    real(dp), parameter :: SAFETY = 0.9d0, GROW = 5d0, SHRINK = 0.2d0

    real(dp), allocatable :: xs(:,:), k2(:,:), k3(:,:), k4(:,:), k5(:,:), k6(:,:), k7(:,:)
    real(dp) :: dt, fmax, err, allowed, fac
    logical  :: ok
    integer  :: i

    allocate(xs(3,npar), k2(3,npar), k3(3,npar), k4(3,npar), k5(3,npar), k6(3,npar), &
             k7(3,npar))
    rebuild_frac = 0.25d0
    ttot = 0d0; converged = .false.; steps = 0
    call compute_forces(x, f)                ! f plays the role of k1
    fmax = max_force_norm(f)
    if (maxval(abs(f)) < ftol) then
      converged = .true.
      return
    end if
    dt = 0.01d0*minval(r)/fmax               ! first try: move at most 1% of a radius

    do while (steps < maxsteps)
      ! the 6 stages; any stage outside the list's range means: halve dt and retry
      ok = .false.
      stages: block
        xs = x + dt*A21*f
        if (.not. in_range(xs)) exit stages
        call compute_forces(xs, k2)
        xs = x + dt*(A31*f + A32*k2)
        if (.not. in_range(xs)) exit stages
        call compute_forces(xs, k3)
        xs = x + dt*(A41*f + A42*k2 + A43*k3)
        if (.not. in_range(xs)) exit stages
        call compute_forces(xs, k4)
        xs = x + dt*(A51*f + A52*k2 + A53*k3 + A54*k4)
        if (.not. in_range(xs)) exit stages
        call compute_forces(xs, k5)
        xs = x + dt*(A61*f + A62*k2 + A63*k3 + A64*k4 + A65*k5)
        if (.not. in_range(xs)) exit stages
        call compute_forces(xs, k6)
        xs = x + dt*(B1*f + B3*k3 + B4*k4 + B5*k5 + B6*k6)      ! 5th-order solution
        if (.not. in_range(xs)) exit stages
        call compute_forces(xs, k7)
        ok = .true.
      end block stages

      if (.not. ok) then
        dt = 0.5d0*dt
        cycle
      end if

      ! error estimate: largest particle displacement error
      err = 0d0
      do i = 1, npar
        k2(:,i) = E1*f(:,i) + E3*k3(:,i) + E4*k4(:,i) + E5*k5(:,i) + E6*k6(:,i) + E7*k7(:,i)
        err = max(err, dot3(k2(:,i), k2(:,i)))
      end do
      err = dt*sqrt(err)
      allowed = min(errtol, RTOL*dt*fmax)

      if (err <= allowed) then
        ! accept
        x = xs - floor(xs + 0.5d0)
        f = k7                               ! first stage of the next step
        ttot = ttot + dt
        steps = steps + 1
        if (list_is_stale()) then            ! rebuilding reorders the particles,
          call build_list()                  ! so recompute f in the new order
          call compute_forces(x, f)
        end if
        fmax = max_force_norm(f)
        if (maxval(abs(f)) < ftol) then
          converged = .true.
          exit
        end if
        if (err > 0d0) then
          fac = min(GROW, max(SHRINK, SAFETY*(allowed/err)**0.2d0))
        else
          fac = GROW
        end if
        dt = dt*fac
      else
        dt = dt*max(SHRINK, SAFETY*(allowed/err)**0.2d0)
      end if
    end do

  contains

    ! True if every particle of xx is within skin/2 of its position at the last build.
    logical function in_range(xx)
      real(dp), intent(in) :: xx(:,:)
      integer :: j
      real(dp) :: dr(3), lim2
      lim2 = (0.5d0*skin)**2
      in_range = .true.
      do j = 1, npar
        dr = xx(:,j) - xref(:,j)
        dr = dr - floor(dr + 0.5d0)
        if (dot3(dr, dr) >= lim2) then
          in_range = .false.
          return
        end if
      end do
    end function in_range

  end subroutine run_sd

end module minimizers


!=======================================================================================
!  Main program
!=======================================================================================
program pack3d
  use, intrinsic :: iso_fortran_env, only: int64
  use rng
  use packing
  use minimizers
  implicit none

  ! ----- parameters, with defaults (see the header for their meaning)
  integer  :: n_in = 1000, seed = 1, maxsteps = 0
  real(dp) :: phi = 0.70d0, ratio = 1.4d0, fraclarge = 0.5d0
  real(dp) :: tol = 1d-13, sdtol = 1d-12
  character(len=16)  :: method = 'fire'
  character(len=512) :: outfile = ''

  ! ----- work variables
  real(dp) :: boxlen, sigma, vol_sigma, ttot, energy, pressure, fres
  integer  :: i, nlarge, steps
  logical  :: converged
  integer(int64) :: t_start, t_end, t_rate
  real(dp) :: wall

  expo = 2.5d0
  call read_arguments()

  ! ===== build the random start ========================================================
  npar = n_in
  allocate(x(3,npar), v(3,npar), f(3,npar), xref(3,npar), r(npar), id(npar))
  allocate(nstart(npar + 1), nbr(8*npar))

  ! radii in sigma units: the first N - nlarge particles small (1), the rest large
  nlarge = nint(fraclarge*npar)
  r(1:npar - nlarge) = 1d0
  r(npar - nlarge + 1:npar) = ratio

  ! box length (sigma units) that gives volume fraction phi; then shrink to a unit box
  vol_sigma = sum(4d0/3d0*acos(-1d0)*r**3)
  boxlen = (vol_sigma/phi)**(1d0/3d0)
  sigma = 1d0/boxlen                       ! sigma in unit-box units
  r = r*sigma

  ! uniformly random positions (x, y, z of particle 1, then particle 2, ...)
  call rng_seed(seed)
  do i = 1, npar
    x(1,i) = rng_uniform() - 0.5d0
    x(2,i) = rng_uniform() - 0.5d0
    x(3,i) = rng_uniform() - 0.5d0
  end do
  id = [(i, i = 1, npar)]
  v = 0d0

  ! interaction fast paths
  if (abs(expo - 2d0) < 1d-12) then
    powmode = 1
  else if (abs(expo - 2.5d0) < 1d-12) then
    powmode = 2
  else
    powmode = 0
  end if

  rmax = maxval(r)
  skin = 0.5d0*minval(r)
  call setup_cells()
  call build_list()

  ! ===== minimize (timed) ==============================================================
  ! Force tolerances: a force in epsilon/sigma equals the unit-box force times sigma.
  call system_clock(t_start, t_rate)
  select case (trim(method))
  case ('fire')
    if (maxsteps == 0) maxsteps = 10000000
    call run_fire(0.1d0*sum(r)/npar, tol/sigma, maxsteps, steps, ttot, converged)
    ttot = ttot/sigma                      ! time unit sqrt(m sigma^2/eps)
  case ('sd')
    if (maxsteps == 0) maxsteps = 100000000
    call run_sd(sdtol*sigma, tol/sigma, maxsteps, steps, ttot, converged)
    ttot = ttot/sigma**2                   ! time unit zeta sigma^2/eps
  end select
  call system_clock(t_end)
  wall = real(t_end - t_start, dp)/real(t_rate, dp)

  ! ===== measure and write =============================================================
  call build_list()                        ! fresh list for the final measurements
  call compute_forces(x, f)
  fres = maxval(abs(f))*sigma
  call write_output()

  write(*,'(A,A,A,I0,A,I0,A,L1)') 'method ', trim(method), '  steps ', steps, &
       '  force evaluations ', n_forces, '  converged ', converged
  write(*,'(A,ES12.5,A,ES12.5,A,ES9.2,A,F10.3,A)') 'energy/particle ', energy/npar, &
       '  pressure ', pressure, '  max force ', fres, '  time ', wall, ' s'
  write(*,'(A,A)') 'wrote ', trim(outfile)
  if (.not. converged) write(*,'(A)') 'warning: did not converge'

contains

  !-------------------------------------------------------------------------------------
  !  Parse key=value arguments.
  !-------------------------------------------------------------------------------------
  subroutine read_arguments()
    character(len=512) :: arg, key, val
    integer :: k, eq, ios
    do k = 1, command_argument_count()
      call get_command_argument(k, arg)
      eq = index(arg, '=')
      if (eq == 0) call usage('unrecognized argument: '//trim(arg))
      key = lower(arg(:eq - 1))
      val = arg(eq + 1:)
      ios = 0
      select case (trim(key))
      case ('n');         read(val, *, iostat=ios) n_in
      case ('phi');       read(val, *, iostat=ios) phi
      case ('seed');      read(val, *, iostat=ios) seed
      case ('method');    method = lower(val)
      case ('exponent');  read(val, *, iostat=ios) expo
      case ('ratio');     read(val, *, iostat=ios) ratio
      case ('fraclarge'); read(val, *, iostat=ios) fraclarge
      case ('tol');       read(val, *, iostat=ios) tol
      case ('sdtol');     read(val, *, iostat=ios) sdtol
      case ('maxsteps');  read(val, *, iostat=ios) maxsteps
      case ('out');       outfile = val
      case default;       call usage('unknown parameter: '//trim(key))
      end select
      if (ios /= 0) call usage('bad value for '//trim(key))
    end do
    if (trim(method) /= 'fire' .and. trim(method) /= 'sd') call usage('method must be fire or sd')
    if (n_in < 2 .or. phi <= 0d0 .or. expo <= 1d0 .or. ratio < 1d0 .or. seed < 0 .or. &
        fraclarge < 0d0 .or. fraclarge > 1d0 .or. tol <= 0d0 .or. sdtol <= 0d0 .or. &
        maxsteps < 0) call usage('a parameter is out of range')
    if (len_trim(outfile) == 0) then
      write(outfile, '(A,A,A,I0,A)') 'packing_', trim(method), '_', seed, '.txt'
    end if
  end subroutine read_arguments

  subroutine usage(msg)
    character(len=*), intent(in) :: msg
    write(*,'(A)') 'pack3d: '//msg
    write(*,'(A)') 'usage: pack3d [N=1000] [phi=0.70] [seed=1] [method=fire|sd] ' // &
                   '[exponent=2.5] [ratio=1.4] [fraclarge=0.5]'
    write(*,'(A)') '              [tol=1e-13] [sdtol=1e-12] [maxsteps=0] [out=file.txt]'
    stop 1
  end subroutine usage

  pure function lower(s) result(t)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: t
    integer :: k
    t = s
    do k = 1, len(s)
      if (s(k:k) >= 'A' .and. s(k:k) <= 'Z') t(k:k) = achar(iachar(s(k:k)) + 32)
    end do
  end function lower

  !-------------------------------------------------------------------------------------
  !  Energy, pressure, bonds and contact numbers; write everything in sigma units,
  !  particles in their original order (index 1..N as generated).
  !-------------------------------------------------------------------------------------
  subroutine write_output()
    integer, allocatable :: bi(:), bj(:), ncon(:)
    real(dp), allocatable :: bovl(:), xout(:,:), rout(:)
    integer :: ii, jj, k, nb, u
    real(dp) :: dr(3), s, d2, dist, ovl, virial

    allocate(bi(nstart(npar + 1)), bj(nstart(npar + 1)), bovl(nstart(npar + 1)))
    allocate(ncon(npar), xout(3,npar), rout(npar))

    ! bonds from the fresh neighbor list (every touching pair is in it)
    nb = 0; energy = 0d0; virial = 0d0; ncon = 0
    do ii = 1, npar
      do k = nstart(ii), nstart(ii + 1) - 1
        jj = nbr(k)
        dr = x(:,ii) - x(:,jj)
        dr = dr - floor(dr + 0.5d0)
        s = r(ii) + r(jj)
        d2 = dot3(dr, dr)
        if (d2 >= s*s) cycle
        dist = sqrt(d2)
        ovl = 1d0 - dist/s
        energy = energy + ovl**expo/expo                 ! V = (1/a) ovl^a
        virial = virial + pair_factor(ovl, s, dist)*d2   ! r_ij . F_ij
        nb = nb + 1
        bi(nb) = min(id(ii), id(jj)); bj(nb) = max(id(ii), id(jj))
        bovl(nb) = ovl
        ncon(id(ii)) = ncon(id(ii)) + 1
        ncon(id(jj)) = ncon(id(jj)) + 1
      end do
    end do
    ! virial pressure; box volume 1 in unit-box units, convert to eps/sigma^3
    pressure = virial/3d0*sigma**3

    ! original order, sigma units
    xout(:, id) = x/sigma
    rout(id) = r/sigma
    call sort_bonds(nb, bi, bj, bovl)

    open(newunit=u, file=trim(outfile), status='replace', action='write')
    write(u,'(A)') '# pack3d output. Units: length sigma (small radius), energy epsilon, ' // &
                   'pressure epsilon/sigma^3'
    write(u,'(A,I0)')          '# N ', npar
    write(u,'(A,ES24.16E3)')   '# phi ', phi
    write(u,'(A,ES24.16E3)')   '# box_length ', boxlen
    write(u,'(A,I0)')          '# seed ', seed
    write(u,'(A,A)')           '# method ', trim(method)
    write(u,'(A,ES24.16E3)')   '# exponent ', expo
    write(u,'(A,ES24.16E3)')   '# ratio ', ratio
    write(u,'(A,ES24.16E3)')   '# fraclarge ', fraclarge
    write(u,'(A,ES24.16E3)')   '# energy ', energy
    write(u,'(A,ES24.16E3)')   '# energy_per_particle ', energy/npar
    write(u,'(A,ES24.16E3)')   '# pressure ', pressure
    write(u,'(A,ES24.16E3)')   '# max_force ', fres
    write(u,'(A,I0)')          '# converged ', merge(1, 0, converged)
    write(u,'(A,I0)')          '# steps ', steps
    write(u,'(A,I0)')          '# force_evaluations ', n_forces
    write(u,'(A,I0)')          '# list_rebuilds ', n_rebuilds
    write(u,'(A,ES24.16E3)')   '# wall_time_seconds ', wall
    write(u,'(A,ES24.16E3)')   '# model_time ', ttot
    if (trim(method) == 'sd') write(u,'(A,ES24.16E3)') '# sdtol ', sdtol
    write(u,'(A,ES24.16E3)')   '# tol ', tol
    write(u,'(A,I0)')          '# contacts ', nb
    write(u,'(A,I0)') 'PARTICLES ', npar
    do ii = 1, npar
      write(u,'(I0,4(1X,ES24.16E3),1X,I0)') ii, xout(:,ii), rout(ii), ncon(ii)
    end do
    write(u,'(A,I0)') 'BONDS ', nb
    do k = 1, nb
      write(u,'(I0,1X,I0,1X,ES24.16E3)') bi(k), bj(k), bovl(k)
    end do
    close(u)
  end subroutine write_output

  ! Sort bonds by (i, j) so the list is in a predictable order (counting sort on i,
  ! then insertion sort on j; done once).
  subroutine sort_bonds(nb, bi, bj, bovl)
    integer,  intent(in)    :: nb
    integer,  intent(inout) :: bi(:), bj(:)
    real(dp), intent(inout) :: bovl(:)
    integer, allocatable :: order(:), cnt(:)
    integer :: k, m
    ! counting sort on i, then j within each i (j values are few per i)
    allocate(order(nb), cnt(npar + 1))
    cnt = 0
    do k = 1, nb
      cnt(bi(k) + 1) = cnt(bi(k) + 1) + 1
    end do
    cnt(1) = 1
    do m = 1, npar
      cnt(m + 1) = cnt(m + 1) + cnt(m)
    end do
    do k = 1, nb
      order(cnt(bi(k))) = k
      cnt(bi(k)) = cnt(bi(k)) + 1
    end do
    bi(1:nb) = bi(order); bj(1:nb) = bj(order); bovl(1:nb) = bovl(order)
    ! within a block of equal i, order by j (short blocks: insertion sort)
    k = 1
    do while (k <= nb)
      m = k
      do while (m < nb)
        if (bi(m + 1) /= bi(k)) exit
        m = m + 1
      end do
      call insertion(bj(k:m), bovl(k:m))
      k = m + 1
    end do
  end subroutine sort_bonds

  subroutine insertion(a, b)
    integer,  intent(inout) :: a(:)
    real(dp), intent(inout) :: b(:)
    integer :: p, q, ta
    real(dp) :: tb
    do p = 2, size(a)
      ta = a(p); tb = b(p); q = p - 1
      do while (q >= 1)
        if (a(q) <= ta) exit
        a(q + 1) = a(q); b(q + 1) = b(q); q = q - 1
      end do
      a(q + 1) = ta; b(q + 1) = tb
    end do
  end subroutine insertion

end program pack3d
