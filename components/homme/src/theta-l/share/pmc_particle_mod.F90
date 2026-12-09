#ifdef HAVE_CONFIG_H
#include "config.h"
#endif

module pmc_particle_mod
  !
  ! Passive Lagrangian particles carried by the sub-element air-mass fluxes of
  ! subcell_mass_flux_mod: the transport test for the PartMC coupling.
  !
  ! A particle sits in one cell of the pmc_nc x pmc_nc subdivision of an element and in
  ! one model layer. Its state is
  !   ie, i, j   element (local index) and cell
  !   x, y       position in the cell, both in [0,1] (uniform in the reference element)
  !   k, s       layer, and the fraction of the layer's air mass that lies above it
  !
  ! Horizontal motion (once per dynamics step): in each cell the velocity is linear
  ! between opposite faces and matches the face fluxes (Pollock's method), and the cell
  ! mass varies linearly in time over the step. The paths are then exponentials in a
  ! stretched time, and a population whose number is proportional to the air mass in
  ! every cell stays so in expectation.
  !
  ! Vertical motion: none between vertical remaps, because the layers are material
  ! surfaces. When the cell masses at the start of a step differ from those at the end of
  ! the previous step (a vertical remap, or forcing), the particle keeps its place in the
  ! cumulative air mass of its cell column and takes the layer that holds that place.
  !
  ! Particles are created on the first call: a Poisson number in each cell and layer with
  ! mean pmc_npart times the cell mass over the global mean cell mass (a uniform mixing
  ! ratio). Statistics of the counts against the air mass are printed every pmc_stat_freq
  ! steps.
  !
  ! No horizontal OpenMP threading. Particles that leave the elements of this MPI task
  ! are sent to the task that owns the element they enter.
  !
  ! pmc_transport = 2 is a control: the horizontal motion uses the wind interpolated to
  ! the particle instead of the mass fluxes (move_one_interp); all else is the same.
  !
  ! pmc_transport = 3 compares the two kinds of path: instead of the random particles,
  ! pairs start from the same fixed points of every element and layer, one particle of
  ! each pair is moved in each way, and the distance between the two is printed.
  !
  use bndry_mod,          only: bndry_exchangev
  use control_mod,        only: pmc_nc, pmc_npart, pmc_stat_freq, pmc_transport
  use derivative_mod,     only: subcell_integration
  use dimensions_mod,     only: np, nlev, nelemd, nelem, ne
  use edge_mod,           only: edge_g, edgevpack_nlyr
  use element_mod,        only: element_t
  use hybrid_mod,         only: hybrid_t
  use kinds,              only: iulog, real_kind
  use parallel_mod,       only: abortmp, MPIreal_t, MPIinteger_t, MPI_SUM, MPI_MAX, &
       MPI_STATUS_SIZE
  use physical_constants, only: scale_factor_inv, rearth, dd_pi
  use quadrature_mod,     only: gausslobatto, quadrature_t
  use subcell_mass_flux_mod, only: smf_flux, smf_mass0, smf_dg_halo

  implicit none
  private
  save

  public :: pmc_step

  ! particles of this task
  integer :: npart = 0
  integer, allocatable :: p_ie(:), p_i(:), p_j(:), p_k(:)
  real (kind=real_kind), allocatable :: p_x(:), p_y(:), p_s(:)
  real (kind=real_kind), allocatable :: p_tau(:)  ! fraction of the step already done
  real (kind=real_kind), allocatable :: p_id(:)   ! unique label

  ! across each element edge (1 south, 2 east, 3 north, 4 west): the task that owns the
  ! neighbour, its element index there, which of its edges is shared, and whether the
  ! two elements run along the edge in opposite directions
  integer, allocatable :: nbr_rank(:,:), nbr_ie(:,:), nbr_edge(:,:)
  logical, allocatable :: nbr_rev(:,:)

  ! neighbouring tasks, and outgoing particles for each
  integer, parameter :: nrec = 9
  type sendbuf_t
     real (kind=real_kind), allocatable :: d(:,:)   ! (nrec, capacity)
     integer :: n = 0
  end type sendbuf_t
  integer :: nnbr = 0, myrank = 0
  integer, allocatable :: nbr_list(:), rank_slot(:)
  type (sendbuf_t), allocatable :: sbuf(:)

  real (kind=real_kind), allocatable :: mass_end(:,:,:,:)  ! cell masses, end of last step
  ! for pmc_transport = 2: the GLL points, and the displacement over the step in the
  ! reference coordinates of the element at the GLL nodes, (np,np,2,nlev,nelemd)
  real (kind=real_kind) :: gp(np)
  real (kind=real_kind), allocatable :: disp(:,:,:,:,:)
  real (kind=real_kind) :: cnum = 0     ! particles per unit air mass
  logical :: started = .false.
  integer :: nstep = 0
  ! counters of the current step (this task)
  integer :: ncross_max = 0, nmigrated = 0, nstuck = 0

  integer, parameter :: max_cross = 10000   ! cell crossings of one particle in one step
  ! pmc_transport = 3: starting points of the pairs in the reference element; the label
  ! of a particle is plus (moved by the fluxes) or minus (by the interpolated wind) the
  ! number of its pair
  integer, parameter :: npts = 4
  real (kind=real_kind), parameter :: pair_xi(npts)  = (/ -0.55d0, 0.35d0, 0.55d0, -0.35d0 /)
  real (kind=real_kind), parameter :: pair_eta(npts) = (/ -0.35d0, -0.55d0, 0.35d0, 0.55d0 /)
  integer, parameter :: tag = 7301

contains

  subroutine pmc_step(elem, hybrid, n0, nt, dt, nets, nete)
    ! call at the end of a dynamics step of length dt, after smf_step_end; n0 and nt are
    ! the time levels at its start and end

    type (element_t), intent(in) :: elem(:)
    type (hybrid_t),  intent(in) :: hybrid
    integer,          intent(in) :: n0, nt, nets, nete
    real (kind=real_kind), intent(in) :: dt

    type (quadrature_t) :: gll
    real (kind=real_kind) :: vm(np,np,2)
    integer :: ie, k

    if (pmc_npart <= 0 .and. pmc_transport /= 3) return
    if (pmc_nc <= 0) call abortmp('pmc particles need pmc_nc > 0')
    if (nets /= 1 .or. nete /= nelemd) &
         call abortmp('pmc particles: horizontal threading is not supported')

    if (.not. started) then
       allocate(mass_end(pmc_nc,pmc_nc,nlev,nelemd))
       if (pmc_transport >= 2) then
          allocate(disp(np,np,2,nlev,nelemd))
          gll = gausslobatto(np)
          gp = gll%points
          deallocate(gll%points, gll%weights)
       end if
       call topology_init(elem, hybrid)
       if (pmc_transport == 3) then
          call create_pairs(elem)
       else
          call create_particles(hybrid)
          call statistics(hybrid, smf_mass0)
       end if
       started = .true.
    else
       call rebin()
    end if

    if (pmc_transport >= 2) then
       ! mean of the winds at the two ends of the step, as contravariant components
       do ie = 1, nelemd
          do k = 1, nlev
             vm = (elem(ie)%state%v(:,:,:,k,n0) + elem(ie)%state%v(:,:,:,k,nt))/2
             disp(:,:,1,k,ie) = (elem(ie)%Dinv(:,:,1,1)*vm(:,:,1) &
                  + elem(ie)%Dinv(:,:,1,2)*vm(:,:,2))*(scale_factor_inv*dt)
             disp(:,:,2,k,ie) = (elem(ie)%Dinv(:,:,2,1)*vm(:,:,1) &
                  + elem(ie)%Dinv(:,:,2,2)*vm(:,:,2))*(scale_factor_inv*dt)
          end do
       end do
    end if
    call move_all(hybrid)

    do ie = 1, nelemd
       do k = 1, nlev
          mass_end(:,:,k,ie) = subcell_integration(elem(ie)%state%dp3d(:,:,k,nt), np, &
               pmc_nc, elem(ie)%metdet)
       end do
    end do
    nstep = nstep + 1
    if (pmc_stat_freq > 0) then
       if (mod(nstep, pmc_stat_freq) == 0) then
          if (pmc_transport == 3) then
             call pair_statistics(elem, hybrid)
          else
             call statistics(hybrid, mass_end)
          end if
       end if
    end if
  end subroutine pmc_step


  subroutine topology_init(elem, hybrid)
    ! find out what lies across each element edge, by a halo exchange of labels at the
    ! edge nodes 2 and np-1 (the corner nodes belong to two edges)

    type (element_t), intent(in) :: elem(:)
    type (hybrid_t),  intent(in) :: hybrid

    real (kind=real_kind) :: v(np,np,4), halo(0:np+1,0:np+1,4), h(4)
    integer :: ie, e, q
    logical, allocatable :: isnbr(:)

    myrank = hybrid%par%rank
    allocate(nbr_rank(4,nelemd), nbr_ie(4,nelemd), nbr_edge(4,nelemd), nbr_rev(4,nelemd))
    do ie = 1, nelemd
       v = 0
       v(:,:,1) = myrank
       v(:,:,2) = ie
       ! which edge, at both nodes: the neighbour may run along the edge the other way
       v(2:np-1,1,3) = 1
       v(np,2:np-1,3) = 2
       v(2:np-1,np,3) = 3
       v(1,2:np-1,3) = 4
       ! 0 at node 2 and 1 at node np-1 along each edge
       v(np-1,1,4) = 1
       v(np,np-1,4) = 1
       v(np-1,np,4) = 1
       v(1,np-1,4) = 1
       call edgeVpack_nlyr(edge_g, elem(ie)%desc, v, 4, 0, 4)
    end do
    call bndry_exchangeV(hybrid, edge_g)
    do ie = 1, nelemd
       call smf_dg_halo(edge_g, elem(ie)%desc, halo, 4, 0, 4)
       do e = 1, 4
          select case (e)
          case (1)
             h = halo(2,0,:)
          case (2)
             h = halo(np+1,2,:)
          case (3)
             h = halo(2,np+1,:)
          case (4)
             h = halo(0,2,:)
          end select
          nbr_rank(e,ie) = nint(h(1))
          nbr_ie(e,ie) = nint(h(2))
          nbr_edge(e,ie) = nint(h(3))
          nbr_rev(e,ie) = (nint(h(4)) == 1)
          if (nbr_edge(e,ie) < 1 .or. nbr_edge(e,ie) > 4) &
               call abortmp('pmc particles: bad element neighbour')
       end do
    end do

    allocate(isnbr(0:hybrid%par%nprocs-1), rank_slot(0:hybrid%par%nprocs-1))
    isnbr = .false.
    do ie = 1, nelemd
       do e = 1, 4
          if (nbr_rank(e,ie) /= myrank) isnbr(nbr_rank(e,ie)) = .true.
       end do
    end do
    nnbr = count(isnbr)
    allocate(nbr_list(nnbr), sbuf(nnbr))
    rank_slot = 0
    q = 0
    do e = 0, hybrid%par%nprocs-1
       if (isnbr(e)) then
          q = q + 1
          nbr_list(q) = e
          rank_slot(e) = q
          allocate(sbuf(q)%d(nrec,64))
       end if
    end do
    deallocate(isnbr)
  end subroutine topology_init


  subroutine create_particles(hybrid)
    ! uniform mixing ratio: a Poisson number in each cell and layer, with mean
    ! proportional to the cell's air mass

    type (hybrid_t), intent(in) :: hybrid

    real (kind=real_kind) :: mloc, mglob, lam, u(3)
    integer :: ie, i, j, k, n, m, ierr, nseed
    integer, allocatable :: seed(:)

    mloc = sum(smf_mass0)
    call MPI_Allreduce(mloc, mglob, 1, MPIreal_t, MPI_SUM, hybrid%par%comm, ierr)
    cnum = pmc_npart*(real(nelem, real_kind)*pmc_nc*pmc_nc*nlev)/mglob

    call random_seed(size=nseed)
    allocate(seed(nseed))
    do i = 1, nseed
       seed(i) = 20261208 + 104729*myrank + 7919*i
    end do
    call random_seed(put=seed)
    deallocate(seed)

    call reserve(int(1.2*cnum*mloc) + 1000)
    do ie = 1, nelemd
       do k = 1, nlev
          do j = 1, pmc_nc
             do i = 1, pmc_nc
                lam = cnum*smf_mass0(i,j,k,ie)
                n = poisson(lam)
                call reserve(npart + n)
                do m = 1, n
                   call random_number(u)
                   npart = npart + 1
                   p_ie(npart) = ie
                   p_i(npart) = i
                   p_j(npart) = j
                   p_k(npart) = k
                   p_x(npart) = u(1)
                   p_y(npart) = u(2)
                   p_s(npart) = u(3)
                   p_tau(npart) = 0
                   p_id(npart) = myrank*1.0e9_real_kind + npart
                end do
             end do
          end do
       end do
    end do
  end subroutine create_particles


  subroutine create_pairs(elem)
    ! pmc_transport = 3: two particles at each of npts points of every element and layer

    type (element_t), intent(in) :: elem(:)

    real (kind=real_kind) :: a
    integer :: ie, k, q, m, g

    call reserve(2*npts*nlev*nelemd)
    do ie = 1, nelemd
       do k = 1, nlev
          do q = 1, npts
             g = ((elem(ie)%GlobalId - 1)*nlev + (k - 1))*npts + q
             do m = 1, 2
                npart = npart + 1
                p_ie(npart) = ie
                a = (pair_xi(q) + 1)/2*pmc_nc
                p_i(npart) = min(pmc_nc, int(a) + 1)
                p_x(npart) = a - (p_i(npart) - 1)
                a = (pair_eta(q) + 1)/2*pmc_nc
                p_j(npart) = min(pmc_nc, int(a) + 1)
                p_y(npart) = a - (p_j(npart) - 1)
                p_k(npart) = k
                p_s(npart) = 0.5_real_kind
                p_tau(npart) = 0
                p_id(npart) = (3 - 2*m)*real(g, real_kind)
             end do
          end do
       end do
    end do
  end subroutine create_pairs


  function poisson(lam) result(n)
    ! a Poisson variate, as a sum of variates of mean at most 10 (Knuth's method)

    real (kind=real_kind), intent(in) :: lam
    integer :: n

    real (kind=real_kind) :: l, p, u
    integer :: m, c

    n = 0
    if (lam <= 0) return
    m = ceiling(lam/10)
    l = exp(-lam/m)
    do c = 1, m
       p = 1
       do
          call random_number(u)
          p = p*u
          if (p <= l) exit
          n = n + 1
       end do
    end do
  end function poisson


  subroutine reserve(n)
    ! make room for at least n particles

    integer, intent(in) :: n

    integer :: cap, newcap

    cap = 0
    if (allocated(p_ie)) cap = size(p_ie)
    if (n <= cap) return
    newcap = max(n, int(1.5*cap) + 1000)
    call grow_int(p_ie)
    call grow_int(p_i)
    call grow_int(p_j)
    call grow_int(p_k)
    call grow_real(p_x)
    call grow_real(p_y)
    call grow_real(p_s)
    call grow_real(p_tau)
    call grow_real(p_id)

  contains

    subroutine grow_int(a)
      integer, allocatable, intent(inout) :: a(:)
      integer, allocatable :: t(:)
      allocate(t(newcap))
      if (npart > 0) t(1:npart) = a(1:npart)
      call move_alloc(t, a)
    end subroutine grow_int

    subroutine grow_real(a)
      real (kind=real_kind), allocatable, intent(inout) :: a(:)
      real (kind=real_kind), allocatable :: t(:)
      allocate(t(newcap))
      if (npart > 0) t(1:npart) = a(1:npart)
      call move_alloc(t, a)
    end subroutine grow_real

  end subroutine reserve


  subroutine rebin()
    ! new layers for the particles of the cell columns whose layer masses changed since
    ! the end of the previous step: keep the place in the cumulative mass of the column

    real (kind=real_kind), allocatable :: co(:,:,:,:), cn(:,:,:,:)
    logical :: changed(nelemd)
    real (kind=real_kind) :: c
    integer :: ie, i, j, k, p

    do ie = 1, nelemd
       changed(ie) = any(mass_end(:,:,:,ie) /= smf_mass0(:,:,:,ie))
    end do
    if (.not. any(changed)) return

    allocate(co(0:nlev,pmc_nc,pmc_nc,nelemd), cn(0:nlev,pmc_nc,pmc_nc,nelemd))
    co(0,:,:,:) = 0
    cn(0,:,:,:) = 0
    do ie = 1, nelemd
       do k = 1, nlev
          co(k,:,:,ie) = co(k-1,:,:,ie) + mass_end(:,:,k,ie)
          cn(k,:,:,ie) = cn(k-1,:,:,ie) + smf_mass0(:,:,k,ie)
       end do
    end do

    do p = 1, npart
       ie = p_ie(p)
       if (.not. changed(ie)) cycle
       i = p_i(p)
       j = p_j(p)
       k = p_k(p)
       ! the column mass can change too (forcing): scale to the new column
       c = (co(k-1,i,j,ie) + p_s(p)*mass_end(i,j,k,ie))*(cn(nlev,i,j,ie)/co(nlev,i,j,ie))
       do while (k > 1)
          if (c >= cn(k-1,i,j,ie)) exit
          k = k - 1
       end do
       do while (k < nlev)
          if (c < cn(k,i,j,ie)) exit
          k = k + 1
       end do
       p_k(p) = k
       p_s(p) = min(1.0_real_kind, max(0.0_real_kind, &
            (c - cn(k-1,i,j,ie))/smf_mass0(i,j,k,ie)))
    end do
    deallocate(co, cn)
  end subroutine rebin


  subroutine move_all(hybrid)
    ! move every particle through the step, passing those that leave to other tasks

    type (hybrid_t), intent(in) :: hybrid

    integer :: p, first, dest, q, nsent, round

    ncross_max = 0
    nmigrated = 0
    nstuck = 0
    p_tau(1:npart) = 0
    first = 1
    round = 0
    do
       round = round + 1
       p = first
       do while (p <= npart)
          if (pmc_transport == 2 .or. (pmc_transport == 3 .and. p_id(p) < 0)) then
             call move_one_interp(p, dest)
          else
             call move_one(p, dest)
          end if
          if (dest >= 0) then
             q = rank_slot(dest)
             call pack_particle(sbuf(q), p)
             ! fill the hole with the last particle, which is still to be moved
             call copy_particle(npart, p)
             npart = npart - 1
             nmigrated = nmigrated + 1
          else
             p = p + 1
          end if
       end do
       first = npart + 1
       call exchange(hybrid, nsent)
       if (nsent == 0) exit
       if (round > 1000) call abortmp('pmc particles: particle exchange does not end')
    end do
  end subroutine move_all


  subroutine move_one(p, dest)
    ! Move particle p to the end of the step, or until it enters an element of another
    ! task: then dest is that task and the particle holds its place in the new element.
    !
    ! In a cell with inward face fluxes f (mass over the step) and mass m0 at the start,
    ! the mass at fraction tau of the step is m = m0 + tau*sum(f), and
    !   dx/dtau = (f_w - (f_w + f_e) x)/m,   dy/dtau = (f_s - (f_s + f_n) y)/m.
    ! With the stretched time sigma, d sigma = d tau/m, these are linear with constant
    ! coefficients.

    integer, intent(in)  :: p
    integer, intent(out) :: dest

    real (kind=real_kind) :: f(4), m0, dm, mt, x, y, tau, sig, sig_end, sig_x, sig_y
    real (kind=real_kind) :: ax, bx, ay, by, vx, vy, t
    integer :: ie, i, j, k, it, e, idx, tx, ty

    dest = -1
    ie = p_ie(p)
    i = p_i(p)
    j = p_j(p)
    k = p_k(p)
    x = p_x(p)
    y = p_y(p)
    tau = p_tau(p)

    do it = 1, max_cross
       f = smf_flux(i,j,:,k,ie)
       m0 = smf_mass0(i,j,k,ie)
       dm = f(1) + f(2) + f(3) + f(4)
       mt = m0 + tau*dm
       sig_end = (1 - tau)/mt*log1p_over(dm*(1 - tau)/mt)

       ax = f(4)
       bx = f(4) + f(2)
       vx = ax - bx*x
       call exit_time(x, vx, bx, f(4), -f(2), sig_x, tx)
       ay = f(1)
       by = f(1) + f(3)
       vy = ay - by*y
       call exit_time(y, vy, by, f(1), -f(3), sig_y, ty)

       sig = min(sig_end, sig_x, sig_y)
       x = min(1.0_real_kind, max(0.0_real_kind, x + vx*sig*expm_over(bx*sig)))
       y = min(1.0_real_kind, max(0.0_real_kind, y + vy*sig*expm_over(by*sig)))
       if (sig >= sig_end) then
          tau = 1
          exit
       end if
       tau = min(1.0_real_kind, tau + mt*sig*expp_over(dm*sig))

       ! cross a face: e is the element edge if it is one
       e = 0
       if (sig_x <= sig_y) then
          x = tx
          if (tx == 1) then
             if (i < pmc_nc) then
                i = i + 1
                x = 0
             else
                e = 2
             end if
          else
             if (i > 1) then
                i = i - 1
                x = 1
             else
                e = 4
             end if
          end if
          idx = j
          t = y
       else
          y = ty
          if (ty == 1) then
             if (j < pmc_nc) then
                j = j + 1
                y = 0
             else
                e = 3
             end if
          else
             if (j > 1) then
                j = j - 1
                y = 1
             else
                e = 1
             end if
          end if
          idx = i
          t = x
       end if

       if (e > 0) then
          ! into the neighbouring element: idx and t are the cell and the position along
          ! the shared edge
          if (nbr_rev(e,ie)) then
             idx = pmc_nc + 1 - idx
             t = 1 - t
          end if
          select case (nbr_edge(e,ie))
          case (1)
             i = idx
             x = t
             j = 1
             y = 0
          case (2)
             i = pmc_nc
             x = 1
             j = idx
             y = t
          case (3)
             i = idx
             x = t
             j = pmc_nc
             y = 1
          case (4)
             i = 1
             x = 0
             j = idx
             y = t
          end select
          if (nbr_rank(e,ie) /= myrank) dest = nbr_rank(e,ie)
          ie = nbr_ie(e,ie)
          if (dest >= 0) exit
       end if
    end do
    if (it > max_cross) then
       nstuck = nstuck + 1
       tau = 1
    end if
    ncross_max = max(ncross_max, it - 1)

    p_ie(p) = ie
    p_i(p) = i
    p_j(p) = j
    p_x(p) = x
    p_y(p) = y
    p_tau(p) = tau
  end subroutine move_one


  subroutine move_one_interp(p, dest)
    ! As move_one, for pmc_transport = 2: midpoint steps in the reference coordinates
    ! (xi, eta) of the element with the displacement field disp, cut at the element edge.

    integer, intent(in)  :: p
    integer, intent(out) :: dest

    real (kind=real_kind) :: xi, eta, rem, u(2), x1, y1, th, a
    integer :: ie, k, it, e

    dest = -1
    ie = p_ie(p)
    k = p_k(p)
    xi = -1 + 2*((p_i(p) - 1) + p_x(p))/pmc_nc
    eta = -1 + 2*((p_j(p) - 1) + p_y(p))/pmc_nc
    rem = 1 - p_tau(p)     ! fraction of the step still to do

    do it = 1, max_cross
       u = interp_disp(xi, eta, k, ie)
       u = interp_disp(xi + rem*u(1)/2, eta + rem*u(2)/2, k, ie)
       x1 = xi + rem*u(1)
       y1 = eta + rem*u(2)
       if (abs(x1) <= 1 .and. abs(y1) <= 1) then
          xi = x1
          eta = y1
          rem = 0
          exit
       end if
       ! the first edge that the straight path meets, at fraction th
       th = 2
       e = 0
       if (x1 > 1) then
          th = (1 - xi)/(x1 - xi)
          e = 2
       else if (x1 < -1) then
          th = (-1 - xi)/(x1 - xi)
          e = 4
       end if
       if (y1 > 1) then
          if ((1 - eta)/(y1 - eta) < th) then
             th = (1 - eta)/(y1 - eta)
             e = 3
          end if
       else if (y1 < -1) then
          if ((-1 - eta)/(y1 - eta) < th) then
             th = (-1 - eta)/(y1 - eta)
             e = 1
          end if
       end if
       th = min(1.0_real_kind, max(0.0_real_kind, th))
       xi = min(1.0_real_kind, max(-1.0_real_kind, xi + th*(x1 - xi)))
       eta = min(1.0_real_kind, max(-1.0_real_kind, eta + th*(y1 - eta)))
       rem = rem*(1 - th)

       ! into the neighbouring element: a is the position along the shared edge
       if (e == 1 .or. e == 3) then
          a = (xi + 1)/2
       else
          a = (eta + 1)/2
       end if
       if (nbr_rev(e,ie)) a = 1 - a
       select case (nbr_edge(e,ie))
       case (1)
          xi = 2*a - 1
          eta = -1
       case (2)
          xi = 1
          eta = 2*a - 1
       case (3)
          xi = 2*a - 1
          eta = 1
       case (4)
          xi = -1
          eta = 2*a - 1
       end select
       if (nbr_rank(e,ie) /= myrank) dest = nbr_rank(e,ie)
       ie = nbr_ie(e,ie)
       if (dest >= 0) exit
    end do
    if (it > max_cross) then
       nstuck = nstuck + 1
       rem = 0
    end if
    ncross_max = max(ncross_max, it - 1)

    p_ie(p) = ie
    a = (xi + 1)/2*pmc_nc
    p_i(p) = min(pmc_nc, int(a) + 1)
    p_x(p) = min(1.0_real_kind, max(0.0_real_kind, a - (p_i(p) - 1)))
    a = (eta + 1)/2*pmc_nc
    p_j(p) = min(pmc_nc, int(a) + 1)
    p_y(p) = min(1.0_real_kind, max(0.0_real_kind, a - (p_j(p) - 1)))
    p_tau(p) = 1 - rem
  end subroutine move_one_interp


  function interp_disp(xi, eta, k, ie) result(u)
    ! disp at a point of the element, by Lagrange interpolation from the GLL nodes

    real (kind=real_kind), intent(in) :: xi, eta
    integer,               intent(in) :: k, ie
    real (kind=real_kind) :: u(2)

    real (kind=real_kind) :: lx(np), ly(np)
    integer :: a, b

    call lagrange(xi, lx)
    call lagrange(eta, ly)
    u = 0
    do b = 1, np
       do a = 1, np
          u(1) = u(1) + lx(a)*ly(b)*disp(a,b,1,k,ie)
          u(2) = u(2) + lx(a)*ly(b)*disp(a,b,2,k,ie)
       end do
    end do
  end function interp_disp


  subroutine lagrange(x, l)
    ! the np Lagrange polynomials of the GLL points, at x

    real (kind=real_kind), intent(in)  :: x
    real (kind=real_kind), intent(out) :: l(np)

    integer :: a, b

    do a = 1, np
       l(a) = 1
       do b = 1, np
          if (b /= a) l(a) = l(a)*(x - gp(b))/(gp(a) - gp(b))
       end do
    end do
  end subroutine lagrange


  subroutine exit_time(x, v, b, vlow, vhigh, sig, xend)
    ! stretched time sig at which a coordinate that is now at x with velocity v, and whose
    ! velocity falls by b per unit of the coordinate, reaches 0 or 1; vlow and vhigh are
    ! the velocities at 0 and 1

    real (kind=real_kind), intent(in)  :: x, v, b, vlow, vhigh
    real (kind=real_kind), intent(out) :: sig
    integer,               intent(out) :: xend   ! 0 or 1, or -1 if it reaches neither

    real (kind=real_kind) :: d, vexit

    sig = huge(sig)
    xend = -1
    if (v > 0) then
       if (vhigh <= 0) return
       xend = 1
       vexit = vhigh
       d = 1 - x
    else if (v < 0) then
       if (vlow >= 0) return
       xend = 0
       vexit = vlow
       d = -x
    else
       return
    end if
    ! v/vexit = 1 + b d/vexit, and sigma = log(v/vexit)/b
    sig = d/vexit*log1p_over(b*d/vexit)
  end subroutine exit_time


  function log1p_over(z) result(r)
    ! log(1+z)/z
    real (kind=real_kind), intent(in) :: z
    real (kind=real_kind) :: r
    if (abs(z) < 1e-5_real_kind) then
       r = 1 - z/2 + z*z/3
    else
       r = log(1 + z)/z
    end if
  end function log1p_over


  function expm_over(z) result(r)
    ! (1 - exp(-z))/z
    real (kind=real_kind), intent(in) :: z
    real (kind=real_kind) :: r
    if (abs(z) < 1e-5_real_kind) then
       r = 1 - z/2 + z*z/6
    else
       r = (1 - exp(-z))/z
    end if
  end function expm_over


  function expp_over(z) result(r)
    ! (exp(z) - 1)/z
    real (kind=real_kind), intent(in) :: z
    real (kind=real_kind) :: r
    if (abs(z) < 1e-5_real_kind) then
       r = 1 + z/2 + z*z/6
    else
       r = (exp(z) - 1)/z
    end if
  end function expp_over


  subroutine copy_particle(from, to)
    integer, intent(in) :: from, to
    if (from == to) return
    p_ie(to) = p_ie(from)
    p_i(to) = p_i(from)
    p_j(to) = p_j(from)
    p_k(to) = p_k(from)
    p_x(to) = p_x(from)
    p_y(to) = p_y(from)
    p_s(to) = p_s(from)
    p_tau(to) = p_tau(from)
    p_id(to) = p_id(from)
  end subroutine copy_particle


  subroutine pack_particle(b, p)
    type (sendbuf_t), intent(inout) :: b
    integer,          intent(in)    :: p

    real (kind=real_kind), allocatable :: t(:,:)

    if (b%n == size(b%d,2)) then
       allocate(t(nrec, 2*b%n))
       t(:,1:b%n) = b%d(:,1:b%n)
       call move_alloc(t, b%d)
    end if
    b%n = b%n + 1
    b%d(:,b%n) = (/ real(p_ie(p), real_kind), real(p_i(p), real_kind), &
         real(p_j(p), real_kind), real(p_k(p), real_kind), p_x(p), p_y(p), p_s(p), &
         p_tau(p), p_id(p) /)
  end subroutine pack_particle


  subroutine exchange(hybrid, nsent)
    ! send the outgoing particles, append the incoming ones; nsent is the number sent by
    ! all tasks

    type (hybrid_t), intent(in)  :: hybrid
    integer,         intent(out) :: nsent

    real (kind=real_kind), allocatable :: rbuf(:,:)
    integer :: q, m, n, cnt, ierr, nloc
    integer :: sreq(nnbr), stats(MPI_STATUS_SIZE,nnbr), stat(MPI_STATUS_SIZE)

    do q = 1, nnbr
       call MPI_Isend(sbuf(q)%d, nrec*sbuf(q)%n, MPIreal_t, nbr_list(q), tag, &
            hybrid%par%comm, sreq(q), ierr)
    end do
    do q = 1, nnbr
       call MPI_Probe(nbr_list(q), tag, hybrid%par%comm, stat, ierr)
       call MPI_Get_count(stat, MPIreal_t, cnt, ierr)
       n = cnt/nrec
       allocate(rbuf(nrec, max(n,1)))
       call MPI_Recv(rbuf, cnt, MPIreal_t, nbr_list(q), tag, hybrid%par%comm, stat, ierr)
       call reserve(npart + n)
       do m = 1, n
          npart = npart + 1
          p_ie(npart) = nint(rbuf(1,m))
          p_i(npart) = nint(rbuf(2,m))
          p_j(npart) = nint(rbuf(3,m))
          p_k(npart) = nint(rbuf(4,m))
          p_x(npart) = rbuf(5,m)
          p_y(npart) = rbuf(6,m)
          p_s(npart) = rbuf(7,m)
          p_tau(npart) = rbuf(8,m)
          p_id(npart) = rbuf(9,m)
       end do
       deallocate(rbuf)
    end do
    call MPI_Waitall(nnbr, sreq, stats, ierr)
    nloc = 0
    do q = 1, nnbr
       nloc = nloc + sbuf(q)%n
       sbuf(q)%n = 0
    end do
    call MPI_Allreduce(nloc, nsent, 1, MPIinteger_t, MPI_SUM, hybrid%par%comm, ierr)
  end subroutine exchange


  subroutine pair_statistics(elem, hybrid)
    ! pmc_transport = 3: how far apart the two particles of each pair are, on the sphere
    ! and in the vertical (in layers)

    type (element_t), intent(in) :: elem(:)
    type (hybrid_t),  intent(in) :: hybrid

    real (kind=real_kind), allocatable :: loc(:,:,:), glob(:,:,:)
    real (kind=real_kind) :: r(3), c(3,np,np), lx(np), ly(np), d, dk, s1, s2, dmax, sk
    integer :: npair, p, ie, g, m, a, b, last, ierr, nsame

    npair = nelem*nlev*npts
    ! (x, y, z on the unit sphere and layer plus fraction; flux or wind; pair)
    allocate(loc(4,2,npair), glob(4,2,npair))
    loc = 0
    last = 0
    do p = 1, npart
       ie = p_ie(p)
       if (ie /= last) then
          do b = 1, np
             do a = 1, np
                c(1,a,b) = cos(elem(ie)%spherep(a,b)%lat)*cos(elem(ie)%spherep(a,b)%lon)
                c(2,a,b) = cos(elem(ie)%spherep(a,b)%lat)*sin(elem(ie)%spherep(a,b)%lon)
                c(3,a,b) = sin(elem(ie)%spherep(a,b)%lat)
             end do
          end do
          last = ie
       end if
       call lagrange(-1 + 2*((p_i(p) - 1) + p_x(p))/pmc_nc, lx)
       call lagrange(-1 + 2*((p_j(p) - 1) + p_y(p))/pmc_nc, ly)
       r = 0
       do b = 1, np
          do a = 1, np
             r = r + lx(a)*ly(b)*c(:,a,b)
          end do
       end do
       g = nint(abs(p_id(p)))
       m = merge(1, 2, p_id(p) > 0)
       loc(1:3,m,g) = r/sqrt(sum(r*r))
       loc(4,m,g) = p_k(p) - 1 + p_s(p)
    end do
    call MPI_Allreduce(loc, glob, size(loc), MPIreal_t, MPI_SUM, hybrid%par%comm, ierr)

    if (hybrid%masterthread) then
       s1 = 0
       s2 = 0
       dmax = 0
       sk = 0
       nsame = 0
       do g = 1, npair
          d = 2*asin(min(1.0_real_kind, sqrt(sum((glob(1:3,1,g) - glob(1:3,2,g))**2))/2))
          s1 = s1 + d
          s2 = s2 + d*d
          dmax = max(dmax, d)
          dk = glob(4,1,g) - glob(4,2,g)
          sk = sk + dk*dk
          if (int(glob(4,1,g)) == int(glob(4,2,g))) nsame = nsame + 1
       end do
       ! distances in km; the cell width is a quarter of a great circle over ne*pmc_nc
       write(iulog,'(a,i7,i9,5f11.3,f8.4)') 'pmc pair: step, pairs, mean, rms and max'// &
            ' distance (km), cell width (km), rms difference in layers, fraction in the'// &
            ' same layer:', nstep, npair, s1/npair*rearth/1000, sqrt(s2/npair)*rearth/1000, &
            dmax*rearth/1000, dd_pi/2*rearth/1000/(ne*pmc_nc), sqrt(sk/npair), &
            real(nsame, real_kind)/npair
    end if
    deallocate(loc, glob)
  end subroutine pair_statistics


  subroutine statistics(hybrid, mass)
    ! Compare the particle counts n with their expectation lam = cnum*mass. For counts
    ! that are Poisson with these means, chi2 = mean of (n - lam)^2/lam is 1 whatever
    ! the size of the groups of cells that are counted together. Groups:
    !   1 cell and layer             2 element and layer (pmc_nc^2 cells)
    !   3 cell column (all layers)   4 element column
    !   5 layer (all cells of the globe)
    ! Transport errors that are systematic show up in the larger groups first. Group 1 is
    ! also given for the cells of the lowest layer alone, and for the layer where it is
    ! largest.

    type (hybrid_t),       intent(in) :: hybrid
    real (kind=real_kind), intent(in) :: mass(:,:,:,:)

    integer, allocatable :: cnt(:,:,:,:)
    real (kind=real_kind) :: loc(9+3*nlev), glob(9+3*nlev), lam, n, chi2(7), bias
    integer :: p, ie, k, ierr, imax(3), gmax(3), kmax

    allocate(cnt(pmc_nc,pmc_nc,nlev,nelemd))
    cnt = 0
    do p = 1, npart
       cnt(p_i(p),p_j(p),p_k(p),p_ie(p)) = cnt(p_i(p),p_j(p),p_k(p),p_ie(p)) + 1
    end do

    ! loc: 1-4 sums of (n-lam)^2/lam for groups 1-4, 5-8 the numbers of groups, 9 the
    ! number of particles, then for each layer the totals of n and of lam and the sum of
    ! (n-lam)^2/lam over its cells
    loc = 0
    do ie = 1, nelemd
       loc(1) = loc(1) + sum((cnt(:,:,:,ie) - cnum*mass(:,:,:,ie))**2/(cnum*mass(:,:,:,ie)))
       loc(5) = loc(5) + pmc_nc*pmc_nc*nlev
       do k = 1, nlev
          n = sum(cnt(:,:,k,ie))
          lam = cnum*sum(mass(:,:,k,ie))
          loc(2) = loc(2) + (n - lam)**2/lam
          loc(6) = loc(6) + 1
          loc(9+k) = loc(9+k) + n
          loc(9+nlev+k) = loc(9+nlev+k) + lam
          loc(9+2*nlev+k) = loc(9+2*nlev+k) &
               + sum((cnt(:,:,k,ie) - cnum*mass(:,:,k,ie))**2/(cnum*mass(:,:,k,ie)))
       end do
       loc(3) = loc(3) + sum((sum(cnt(:,:,:,ie), 3) - cnum*sum(mass(:,:,:,ie), 3))**2 &
            /(cnum*sum(mass(:,:,:,ie), 3)))
       loc(7) = loc(7) + pmc_nc*pmc_nc
       n = sum(cnt(:,:,:,ie))
       lam = cnum*sum(mass(:,:,:,ie))
       loc(4) = loc(4) + (n - lam)**2/lam
       loc(8) = loc(8) + 1
    end do
    loc(9) = npart
    deallocate(cnt)

    call MPI_Allreduce(loc, glob, size(loc), MPIreal_t, MPI_SUM, hybrid%par%comm, ierr)
    imax = (/ ncross_max, nmigrated, nstuck /)
    call MPI_Allreduce(imax(1), gmax(1), 1, MPIinteger_t, MPI_MAX, hybrid%par%comm, ierr)
    call MPI_Allreduce(imax(2:3), gmax(2:3), 2, MPIinteger_t, MPI_SUM, hybrid%par%comm, ierr)

    chi2(1:4) = glob(1:4)/glob(5:8)
    chi2(5) = sum((glob(10:9+nlev) - glob(10+nlev:9+2*nlev))**2/glob(10+nlev:9+2*nlev))/nlev
    bias = maxval(abs(glob(10:9+nlev)/glob(10+nlev:9+2*nlev) - 1))
    ! cells of one layer: glob(5)/nlev of them
    kmax = maxloc(glob(10+2*nlev:9+3*nlev), 1)
    chi2(6) = glob(9+3*nlev)/(glob(5)/nlev)
    chi2(7) = glob(9+2*nlev+kmax)/(glob(5)/nlev)
    if (hybrid%masterthread) then
       write(iulog,'(a,i7,f14.0,5f9.4,es10.2,3i9,2f9.4,i4)') 'pmc stat: step, particles,'// &
            ' chi2 by cell, elem layer, cell column, elem column, layer, max layer bias,'// &
            ' max crossings, migrated, stuck, chi2 by cell in the lowest layer and in'// &
            ' the worst layer, that layer:', nstep, glob(9), chi2(1:5), bias, gmax, &
            chi2(6:7), kmax
    end if
  end subroutine statistics

end module pmc_particle_mod
