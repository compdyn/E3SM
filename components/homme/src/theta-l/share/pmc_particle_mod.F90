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
  ! Vertical motion: the layers are material surfaces between vertical remaps, so a
  ! particle stays in its layer. With pmc_vorder = 1 it also keeps its place s in the
  ! layer, and all particles of a cell and layer move with the mass flux of the layer.
  ! With pmc_vorder = 2 the mass flux varies linearly across the layer: at
  ! the place s it is the flux of the layer plus (s - 1/2) times the difference between
  ! the bottom and the top of the layer (layer_shear), which comes from the fluxes of the
  ! layers below and above. Where this difference converges, s changes at the rate that
  ! keeps the air of the layer uniformly distributed over s (cell_path_rho). With
  ! pmc_vorder = 3 the difference is limited, so that the velocity at the top and at the
  ! bottom of the layer stays between the means of the layer and of its neighbour.
  ! With pmc_vorder = 4 (the default) the mass flux is a parabola in s whose mean is the flux of the
  ! layer (face_parabola).
  ! At a vertical remap (pmc_remap, called by the driver) the particle keeps its
  ! place in the cumulative air mass of its cell column and takes the layer that holds
  ! that place. When the physics changes the water vapour and the model puts the layers
  ! back on their reference levels, the particle is remapped in the same way, from the
  ! layers with their own vapour changes to the layers of the model, so that it follows
  ! the dry air (pmc_dp_adjust = 4, the default, or 2). With pmc_dp_adjust = 0 it keeps
  ! its layer and its place in it, as the tracer masses of the host model do.
  !
  ! Particles are created on the first call: a Poisson number in each cell and layer with
  ! mean pmc_npart times the cell's reference air mass over its global mean (a uniform
  ! mixing ratio). The reference air mass is the dry air mass (pmc_ref = 1, the default;
  ! all of the air where the model has no water vapour) or the total mass of the dynamics
  ! (pmc_ref = 0). Statistics of the counts against the reference
  ! mass are printed every pmc_stat_freq steps, for the state at the start of a step. With
  ! pmc_ref = 1, pmc_stat_freq must be a multiple of dt_tracer_factor, so that the water
  ! vapour belongs to the same time as the layer masses.
  !
  ! Every particle remembers where it started. The distance from there, on the sphere and
  ! in pressure, is printed with the statistics: in a prescribed flow that returns all air
  ! to its starting point this is the error of the path. In the prescribed flow of the
  ! transport test dcmip2012_test1_3a_conv of the standalone model the path of the air is
  ! known at all times: there the distance of the particles from it is printed too, and
  ! the error of the four tracers of the test when every particle carries the initial
  ! values of its starting point (exact_statistics).
  !
  ! No horizontal OpenMP threading. Particles that leave the elements of this MPI task
  ! are sent to the task that owns the element they enter.
  !
  ! The parameterized transport of the physics moves the particles between the layers of
  ! their column after the physics: turbulent mixing as jumps between neighbouring layers
  ! (pmc_mix), deep convection along the drafts and with the subsidence between them
  ! (pmc_conv).
  !
  ! pmc_transport = 2 is a control: the horizontal motion uses the wind interpolated to
  ! the particle instead of the mass fluxes (move_one_interp); all else is the same. With
  ! pmc_vorder >= 2 the wind is also linear across the layer, and s changes as it does for
  ! the particles that follow the fluxes.
  !
  ! pmc_transport = 3 compares the two kinds of path: instead of the random particles,
  ! pairs start from the same fixed points of every element and layer, one particle of
  ! each pair is moved in each way, and the distance between the two is printed.
  !
  use bndry_mod,          only: bndry_exchangev
  use control_mod,        only: pmc_nc, pmc_npart, pmc_stat_freq, pmc_transport, pmc_ref, &
       pmc_out_freq, pmc_ret_cmax, pmc_order, pmc_vorder, pmc_flux_check, use_moisture, &
       test_case, prescribed_wind, pmc_mix_tau, pmc_mix, pmc_conv, pmc_tag, pmc_low_tracers, &
       pmc_field_out
  use derivative_mod,     only: subcell_integration
  use dimensions_mod,     only: np, nlev, nelemd, nelem, ne, qsize
  use edge_mod,           only: edge_g, edgevpack_nlyr
  use element_mod,        only: element_t
  use hybrid_mod,         only: hybrid_t
  use kinds,              only: iulog, real_kind
  use perf_mod,           only: t_startf, t_stopf
  use parallel_mod,       only: abortmp, MPIreal_t, MPIinteger_t, MPI_SUM, MPI_MAX, &
       MPI_STATUS_SIZE
  use physical_constants, only: scale_factor_inv, rearth, dd_pi
  use pmc_convection_mod, only: pmc_conv_fluxes, pmc_conv_path
  use quadrature_mod,     only: gausslobatto, quadrature_t
  use subcell_mass_flux_mod, only: smf_flux, smf_mom, smf_mass0, smf_dg_halo, &
       smf_grad0, smf_grad1, smf_gradient, smf_face_mass
#if !defined(CAM) && !defined(SCREAM)
  use dcmip2012_test1_conv_mod, only: test1_conv_period, test1_conv_exact_path, &
       test1_conv_exact_tracers
#endif

  implicit none
  private
  save

  public :: pmc_step, pmc_remap, pmc_vapor_layers, pmc_mix_physics, pmc_mix_tracers
  public :: pmc_tag_value, pmc_conv_physics, pmc_column_mass, pmc_started

  ! particles of this task
  integer :: npart = 0
  integer, allocatable :: p_ie(:), p_i(:), p_j(:), p_k(:)
  real (kind=real_kind), allocatable :: p_x(:), p_y(:), p_s(:)
  real (kind=real_kind), allocatable :: p_tau(:)  ! fraction of the step already done
  real (kind=real_kind), allocatable :: p_id(:)   ! unique label
  ! where the particle started: position on the unit sphere, and the air mass above it
  ! per unit area in its cell column (Pa)
  real (kind=real_kind), allocatable :: p_r0(:,:), p_c0(:)
  ! pressure below that of the model top at the GLL nodes and layer interfaces
  real (kind=real_kind), allocatable :: pnode(:,:,:,:)
  ! turbulent mixing: the air mass per unit area (Pa) that layers k and k+1 of a cell
  ! exchange in a step, and the number of jumps of the particles of this task
  real (kind=real_kind), allocatable, public :: exch(:,:,:,:)
  real (kind=real_kind) :: nmixjump = 0
  ! communicator and master flag, kept from pmc_step for pmc_mix_physics
  integer :: mix_comm = 0
  ! test with tagged particles: the indices of the three tracers of the model
  integer, parameter :: ntag = 3
  integer, public :: pmc_tag_index(ntag) = 0
  logical :: mix_master = .false.

  ! across each element edge (1 south, 2 east, 3 north, 4 west): the task that owns the
  ! neighbour, its element index there, which of its edges is shared, and whether the
  ! two elements run along the edge in opposite directions
  integer, allocatable :: nbr_rank(:,:), nbr_ie(:,:), nbr_edge(:,:)
  logical, allocatable :: nbr_rev(:,:)

  ! neighbouring tasks, and outgoing particles for each
  integer, parameter :: nrec = 13
  type sendbuf_t
     real (kind=real_kind), allocatable :: d(:,:)   ! (nrec, capacity)
     integer :: n = 0
  end type sendbuf_t
  integer :: nnbr = 0, myrank = 0
  integer, allocatable :: nbr_list(:), rank_slot(:)
  type (sendbuf_t), allocatable :: sbuf(:)

  real (kind=real_kind), allocatable :: mass_end(:,:,:,:)  ! cell masses, end of last step
  ! pmc_order = 3: gradients of the air mass over the cells, end of last step
  real (kind=real_kind), allocatable :: grad_end(:,:,:,:,:)
  real (kind=real_kind), allocatable :: refmass(:,:,:,:)   ! reference air mass of the cells
  real (kind=real_kind), allocatable :: area(:,:,:)        ! cell areas on the unit sphere
  real (kind=real_kind), allocatable :: xyz(:,:,:,:)       ! GLL nodes on the unit sphere
  ! for pmc_transport = 2: the GLL points, and the displacement over the step in the
  ! reference coordinates of the element at the GLL nodes, (np,np,2,nlev,nelemd)
  real (kind=real_kind) :: gp(np)
  real (kind=real_kind), allocatable :: disp(:,:,:,:,:)
  ! pmc_vorder = 2: the same displacement at the bottom of each layer minus that at its top
  real (kind=real_kind), allocatable :: dslp(:,:,:,:,:)
  ! pmc_vorder = 4: the factors of (s - 1/2)^2 - 1/12 in the displacement and in the mass that
  ! enters a cell through each face per unit of s, with the shapes of dslp and shear
  real (kind=real_kind), allocatable :: dcur(:,:,:,:,:), curv(:,:,:,:,:)
  ! pmc_vorder = 2: the mass that enters a cell through each face per unit of s, at the
  ! bottom of the layer minus at its top (layer_shear), (pmc_nc,pmc_nc,4,nlev,nelemd)
  real (kind=real_kind), allocatable :: shear(:,:,:,:,:)
  real (kind=real_kind) :: cnum = 0     ! particles per unit air mass
  real (kind=real_kind) :: ptop = 0     ! pressure at the top of the model (Pa)
  logical :: started = .false.
  ! pmc_dp_adjust = 2 or 4: the layers of an element after the physics has changed the water
  ! vapour of each layer, before the model puts them back on the reference levels
  real (kind=real_kind), allocatable :: dp_vapor(:,:,:,:)
  logical, allocatable :: has_vapor(:)
  integer :: nstep = 0
  ! counters of the current step (this task)
  integer :: ncross_max = 0, nmigrated = 0, nstuck = 0
  ! set when the exchange of particles between tasks has gone on for too many rounds:
  ! every particle that is still under way then ends its step where it is
  logical :: force_stop = .false.

  ! coefficients of the particle velocity in every cell, together in memory (pack_coef),
  ! (ncoef,pmc_nc,pmc_nc,nlev,nelemd)
  integer, parameter :: ncoef = 27
  real (kind=real_kind), allocatable :: coef(:,:,:,:,:)

  integer, parameter :: max_cross = 10000   ! cell crossings of one particle in one step
  ! pmc_transport = 3: starting points of the pairs in the reference element; the label
  ! of a particle is plus (moved by the fluxes) or minus (by the interpolated wind) the
  ! number of its pair
  integer, parameter :: npts = 4
  real (kind=real_kind), parameter :: pair_xi(npts)  = (/ -0.55d0, 0.35d0, 0.55d0, -0.35d0 /)
  real (kind=real_kind), parameter :: pair_eta(npts) = (/ -0.35d0, -0.55d0, 0.35d0, 0.55d0 /)
  integer, parameter :: tag = 7301

contains

  subroutine pmc_step(elem, hybrid, n0, nt, dt, nets, nete, ptop_in)
    ! call at the end of a dynamics step of length dt, after smf_step_end; n0 and nt are
    ! the time levels at its start and end, ptop_in the pressure at the top of the model

    type (element_t), intent(in) :: elem(:)
    type (hybrid_t),  intent(in) :: hybrid
    integer,          intent(in) :: n0, nt, nets, nete
    real (kind=real_kind), intent(in) :: dt, ptop_in

    type (quadrature_t) :: gll
    real (kind=real_kind) :: vm(np,np,2), one(np,np), dpk(np,np), dist(np,np)
    real (kind=real_kind) :: hcol(nlev), gcol(nlev), qcol(nlev)
    integer :: ie, k, a, b, c, ka, kb
    logical :: due

    if (pmc_npart <= 0 .and. pmc_transport /= 3) return
    if (pmc_nc <= 0) call abortmp('pmc particles need pmc_nc > 0')
    if (nets /= 1 .or. nete /= nelemd) &
         call abortmp('pmc particles: horizontal threading is not supported')

    if (started) call vapor_rebin(elem, n0)
    due = .false.
    if (pmc_stat_freq > 0) due = (mod(nstep, pmc_stat_freq) == 0)
    if (.not. started) then
       ptop = ptop_in
       mix_comm = hybrid%par%comm
       mix_master = hybrid%masterthread
       ! the control with interpolated winds is defined with the uniform air mass of the
       ! first-order velocity
       if (pmc_transport == 2) pmc_order = 1
       ! without water vapour all of the air is dry
       if (.not. (use_moisture .and. qsize >= 1)) pmc_ref = 0
       allocate(mass_end(pmc_nc,pmc_nc,nlev,nelemd), refmass(pmc_nc,pmc_nc,nlev,nelemd), &
            area(pmc_nc,pmc_nc,nelemd), xyz(3,np,np,nelemd), &
            grad_end(pmc_nc,pmc_nc,2,nlev,nelemd))
       grad_end = 0
       gll = gausslobatto(np)
       gp = gll%points
       deallocate(gll%points, gll%weights)
       if (pmc_transport >= 2) allocate(disp(np,np,2,nlev,nelemd))
       if (pmc_transport >= 2 .and. pmc_vorder >= 2) allocate(dslp(np,np,2,nlev,nelemd))
       if (pmc_vorder >= 2) then
          allocate(shear(pmc_nc,pmc_nc,4,nlev,nelemd))
          shear = 0
          if (pmc_vorder == 4) then
             allocate(curv(pmc_nc,pmc_nc,4,nlev,nelemd))
             curv = 0
             if (pmc_transport >= 2) allocate(dcur(np,np,2,nlev,nelemd))
          end if
       end if
       one = 1
       do ie = 1, nelemd
          area(:,:,ie) = subcell_integration(one, np, pmc_nc, elem(ie)%metdet)
          do b = 1, np
             do a = 1, np
                xyz(1,a,b,ie) = cos(elem(ie)%spherep(a,b)%lat)*cos(elem(ie)%spherep(a,b)%lon)
                xyz(2,a,b,ie) = cos(elem(ie)%spherep(a,b)%lat)*sin(elem(ie)%spherep(a,b)%lon)
                xyz(3,a,b,ie) = sin(elem(ie)%spherep(a,b)%lat)
             end do
          end do
       end do
       call topology_init(elem, hybrid)
       call reference_mass(elem, n0)
       if (pmc_transport == 3) then
          call create_pairs(elem)
       else
          call create_particles(hybrid)
          call statistics(hybrid, refmass)
       end if
       call node_pressure(elem, n0)
       call set_start()
       started = .true.
    else if (due .and. pmc_transport /= 3) then
       ! the counts against the reference mass at the start of this step
       call reference_mass(elem, n0)
       call statistics(hybrid, refmass)
       if (pmc_tag == 1) call tag_statistics(elem, hybrid, n0)
    end if
    if (pmc_out_freq > 0 .and. pmc_transport /= 3) then
       if (mod(nstep, pmc_out_freq) == 0) then
          if (.not. due) call reference_mass(elem, n0)
          call write_cells(elem)
       end if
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
          if (pmc_vorder == 2 .or. pmc_vorder == 3) then
             ! difference across each layer, from the layers above and below (the layer
             ! itself where one of them is missing), as in face_shear
             do k = 1, nlev
                ka = max(k - 1, 1)
                kb = min(k + 1, nlev)
                dpk = (elem(ie)%state%dp3d(:,:,k,n0) + elem(ie)%state%dp3d(:,:,k,nt))/2
                dist = (elem(ie)%state%dp3d(:,:,ka,n0) + elem(ie)%state%dp3d(:,:,ka,nt) &
                     + elem(ie)%state%dp3d(:,:,kb,n0) + elem(ie)%state%dp3d(:,:,kb,nt))/4
                if (ka < k .and. kb > k) dist = dist + dpk
                do a = 1, 2
                   dslp(:,:,a,k,ie) = dpk*(disp(:,:,a,kb,ie) - disp(:,:,a,ka,ie))/dist
                   if (pmc_vorder == 3 .and. ka < k .and. kb > k) &
                        dslp(:,:,a,k,ie) = limited(dslp(:,:,a,k,ie), &
                        disp(:,:,a,k,ie) - disp(:,:,a,ka,ie), &
                        disp(:,:,a,kb,ie) - disp(:,:,a,k,ie))
                end do
             end do
          else if (pmc_vorder == 4) then
             do b = 1, np
                do c = 1, np
                   hcol = (elem(ie)%state%dp3d(c,b,:,n0) + elem(ie)%state%dp3d(c,b,:,nt))/2
                   do a = 1, 2
                      call face_parabola(nlev, disp(c,b,a,:,ie)*hcol, hcol, gcol, qcol)
                      dslp(c,b,a,:,ie) = gcol/hcol
                      dcur(c,b,a,:,ie) = qcol/hcol
                   end do
                end do
             end do
          end if
       end do
    end if
    if (pmc_vorder >= 2) then
       call layer_shear(elem, n0, nt)
       if (due .and. pmc_flux_check > 0) call edge_check(elem, hybrid, n0, nt)
    end if
    if (pmc_order == 3 .or. pmc_vorder >= 2) call cell_coef()
    call t_startf('pmc_move_all')
    call move_all(hybrid)
    call t_stopf('pmc_move_all')

    do ie = 1, nelemd
       do k = 1, nlev
          mass_end(:,:,k,ie) = subcell_integration(elem(ie)%state%dp3d(:,:,k,nt), np, &
               pmc_nc, elem(ie)%metdet)
       end do
       if (pmc_order == 3) grad_end(:,:,:,:,ie) = smf_grad1(:,:,:,:,ie)
    end do
    nstep = nstep + 1
    if (pmc_mix_tau > 0 .and. pmc_transport /= 3) then
       call t_startf('pmc_mix')
       call mix_test_exchange(dt)
       ! the air mass that the particle numbers refer to: it is the stationary state
       call reference_mass(elem, nt)
       call pmc_mix_jumps(refmass)
       call t_stopf('pmc_mix')
    end if
    if (pmc_stat_freq > 0) then
       if (mod(nstep, pmc_stat_freq) == 0) then
          if (pmc_transport == 3) call pair_statistics(hybrid)
          call node_pressure(elem, nt)
          call return_statistics(hybrid)
          if (pmc_mix_tau > 0 .and. pmc_transport /= 3) &
               call mix_statistics(hybrid, nstep*dt)
#if !defined(CAM) && !defined(SCREAM)
          if (prescribed_wind == 1 .and. test_case(1:17) == 'dcmip2012_test1_3') &
               call exact_statistics(elem, hybrid, nstep*dt)
#endif
       end if
    end if
  end subroutine pmc_step


  subroutine cell_coef()
    ! the coefficients of the particle velocity in every cell for this step

    real (kind=real_kind) :: c(4), g0(2), dg(2), sh(4,2)
    integer :: ie, i, j, k

    if (.not. allocated(coef)) allocate(coef(ncoef,pmc_nc,pmc_nc,nlev,nelemd))
    g0 = 0
    dg = 0
    c = 0
    sh = 0
    do ie = 1, nelemd
       do k = 1, nlev
          do j = 1, pmc_nc
             do i = 1, pmc_nc
                if (pmc_order /= 1) then
                   c(1) = -6*smf_mom(i,j,1,k,ie)
                   c(2) = -6*smf_mom(i,j,2,k,ie)
                   c(3) = 6*smf_mom(i,j,3,k,ie)
                   c(4) = 6*smf_mom(i,j,4,k,ie)
                end if
                if (pmc_order == 3) then
                   g0 = smf_grad0(i,j,:,k,ie)
                   dg = smf_grad1(i,j,:,k,ie) - smf_grad0(i,j,:,k,ie)
                end if
                if (pmc_vorder >= 2) sh(:,1) = shear(i,j,:,k,ie)
                if (pmc_vorder == 4) sh(:,2) = curv(i,j,:,k,ie)
                call pack_coef(smf_flux(i,j,:,k,ie), c, smf_mass0(i,j,k,ie), &
                     sum(smf_flux(i,j,:,k,ie)), g0, dg, sh, coef(:,i,j,k,ie))
             end do
          end do
       end do
    end do
  end subroutine cell_coef


  subroutine layer_shear(elem, n0, nt)
    ! pmc_vorder = 2. shear(i,j,f,k,ie) is the mass that enters cell (i,j) of layer k
    ! through face f per unit of s at the bottom of the layer, minus that at the top: at
    ! the place s in the layer the mass that enters per unit of s is
    ! smf_flux + (s - 1/2) shear. It comes from the fluxes of the layers above and below
    ! and from the thickness of the layers on the face (face_shear), which is the mean of
    ! the two ends of the step. The two cells that share a face hold opposite values, as
    ! for smf_flux, also on an element edge. With pmc_vorder = 4 the mass that enters per
    ! unit of s has the further part ((s - 1/2)^2 - 1/12) curv (face_parabola).

    type (element_t), intent(in) :: elem(:)
    integer,          intent(in) :: n0, nt

    real (kind=real_kind) :: hx(0:pmc_nc,pmc_nc,nlev), hy(pmc_nc,0:pmc_nc,nlev)
    real (kind=real_kind) :: g(nlev), q(nlev)
    integer :: ie, i, j, k
    logical :: lim

    lim = pmc_vorder == 3
    do ie = 1, nelemd
       do k = 1, nlev
          call smf_face_mass((elem(ie)%state%dp3d(:,:,k,n0) &
               + elem(ie)%state%dp3d(:,:,k,nt))/2, hx(:,:,k), hy(:,:,k))
       end do
       do j = 1, pmc_nc
          do i = 1, pmc_nc
             if (pmc_vorder == 4) then
                call face_parabola(nlev, smf_flux(i,j,1,:,ie), hy(i,j-1,:), g, q)
                shear(i,j,1,:,ie) = g
                curv(i,j,1,:,ie) = q
                call face_parabola(nlev, smf_flux(i,j,2,:,ie), hx(i,j,:), g, q)
                shear(i,j,2,:,ie) = g
                curv(i,j,2,:,ie) = q
                call face_parabola(nlev, smf_flux(i,j,3,:,ie), hy(i,j,:), g, q)
                shear(i,j,3,:,ie) = g
                curv(i,j,3,:,ie) = q
                call face_parabola(nlev, smf_flux(i,j,4,:,ie), hx(i-1,j,:), g, q)
                shear(i,j,4,:,ie) = g
                curv(i,j,4,:,ie) = q
                cycle
             end if
             call face_shear(nlev, smf_flux(i,j,1,:,ie), hy(i,j-1,:), lim, shear(i,j,1,:,ie))
             call face_shear(nlev, smf_flux(i,j,2,:,ie), hx(i,j,:), lim, shear(i,j,2,:,ie))
             call face_shear(nlev, smf_flux(i,j,3,:,ie), hy(i,j,:), lim, shear(i,j,3,:,ie))
             call face_shear(nlev, smf_flux(i,j,4,:,ie), hx(i-1,j,:), lim, shear(i,j,4,:,ie))
          end do
       end do
    end do
  end subroutine layer_shear


  subroutine edge_check(elem, hybrid, n0, nt)
    ! pmc_flux_check > 0: the thickness of the layers at the nodes on the element edges
    ! has to be the same in the two elements that share the edge, because both compute
    ! the shear of their common faces from it. Prints the largest relative difference.

    type (element_t), intent(in) :: elem(:)
    type (hybrid_t),  intent(in) :: hybrid
    integer,          intent(in) :: n0, nt

    real (kind=real_kind) :: v(np,np,2*nlev), halo(0:np+1,0:np+1,2*nlev), loc, glob
    integer :: ie, k, ierr

    do ie = 1, nelemd
       v(:,:,1:nlev) = elem(ie)%state%dp3d(:,:,:,n0)
       v(:,:,nlev+1:2*nlev) = elem(ie)%state%dp3d(:,:,:,nt)
       call edgeVpack_nlyr(edge_g, elem(ie)%desc, v, 2*nlev, 0, 2*nlev)
    end do
    call bndry_exchangeV(hybrid, edge_g)
    loc = 0
    do ie = 1, nelemd
       v(:,:,1:nlev) = elem(ie)%state%dp3d(:,:,:,n0)
       v(:,:,nlev+1:2*nlev) = elem(ie)%state%dp3d(:,:,:,nt)
       call smf_dg_halo(edge_g, elem(ie)%desc, halo, 2*nlev, 0, 2*nlev)
       do k = 1, 2*nlev
          loc = max(loc, maxval(abs(halo(2:np-1,0,k)/v(2:np-1,1,k) - 1)), &
               maxval(abs(halo(np+1,2:np-1,k)/v(np,2:np-1,k) - 1)), &
               maxval(abs(halo(2:np-1,np+1,k)/v(2:np-1,np,k) - 1)), &
               maxval(abs(halo(0,2:np-1,k)/v(1,2:np-1,k) - 1)))
       end do
    end do
    call MPI_Allreduce(loc, glob, 1, MPIreal_t, MPI_MAX, hybrid%par%comm, ierr)
    if (hybrid%masterthread) write(iulog,'(a,i7,es10.2)') 'pmc edge: step, largest'// &
         ' relative difference of the layer thickness across an element edge:', nstep, glob
  end subroutine edge_check


  subroutine pmc_remap(elem, nt)
    ! call after a vertical remap has put the layers of time level nt back on the
    ! reference levels: the particles take the layers that now hold them

    type (element_t), intent(in) :: elem(:)
    integer,          intent(in) :: nt

    real (kind=real_kind), allocatable :: mnew(:,:,:,:), gnew(:,:,:,:,:)
    integer :: ie, k

    if (.not. started) return
    call t_startf('pmc_remap')
    allocate(mnew(pmc_nc,pmc_nc,nlev,nelemd), gnew(pmc_nc,pmc_nc,2,nlev,nelemd))
    gnew = 0
    do ie = 1, nelemd
       do k = 1, nlev
          mnew(:,:,k,ie) = subcell_integration(elem(ie)%state%dp3d(:,:,k,nt), np, &
               pmc_nc, elem(ie)%metdet)
          if (pmc_order == 3) call smf_gradient(elem(ie)%state%dp3d(:,:,k,nt), &
               elem(ie)%metdet, gnew(:,:,:,k,ie))
       end do
    end do
    call rebin(mnew, gnew)
    mass_end = mnew
    grad_end = gnew
    deallocate(mnew, gnew)
    call t_stopf('pmc_remap')
  end subroutine pmc_remap


  subroutine pmc_vapor_layers(elem, dp)
    ! pmc_dp_adjust = 2 or 4. Call when the physics has changed the water vapour and the model
    ! is about to change the surface pressure by the change of the column and to put the
    ! layers on the reference levels for it. dp are the layers of this element with each
    ! one's own change, which is where the air and the particles of each layer are.

    type (element_t),      intent(in) :: elem
    real (kind=real_kind), intent(in) :: dp(np,np,nlev)

    if (.not. started) return
    if (.not. allocated(dp_vapor)) then
       allocate(dp_vapor(np,np,nlev,nelemd), has_vapor(nelemd))
       has_vapor = .false.
    end if
    dp_vapor(:,:,:,elem%LocalId) = dp
    has_vapor(elem%LocalId) = .true.
  end subroutine pmc_vapor_layers


  subroutine vapor_rebin(elem, n0)
    ! pmc_dp_adjust = 2 or 4, at the start of the step after pmc_vapor_layers: the model has
    ! put the layers on the reference levels without moving the air. For the particles
    ! this is a remap, from the layers dp_vapor to the layers of time level n0.

    type (element_t), intent(in) :: elem(:)
    integer,          intent(in) :: n0

    real (kind=real_kind), allocatable :: mnew(:,:,:,:), gnew(:,:,:,:,:)
    integer :: ie, k

    if (.not. allocated(has_vapor)) return
    if (.not. any(has_vapor)) return
    allocate(mnew(pmc_nc,pmc_nc,nlev,nelemd), gnew(pmc_nc,pmc_nc,2,nlev,nelemd))
    mnew = mass_end
    gnew = grad_end
    do ie = 1, nelemd
       if (.not. has_vapor(ie)) cycle
       do k = 1, nlev
          mass_end(:,:,k,ie) = subcell_integration(dp_vapor(:,:,k,ie), np, pmc_nc, &
               elem(ie)%metdet)
          mnew(:,:,k,ie) = subcell_integration(elem(ie)%state%dp3d(:,:,k,n0), np, &
               pmc_nc, elem(ie)%metdet)
          if (pmc_order == 3) then
             call smf_gradient(dp_vapor(:,:,k,ie), elem(ie)%metdet, grad_end(:,:,:,k,ie))
             call smf_gradient(elem(ie)%state%dp3d(:,:,k,n0), elem(ie)%metdet, &
                  gnew(:,:,:,k,ie))
          end if
       end do
    end do
    call rebin(mnew, gnew)
    mass_end = mnew
    grad_end = gnew
    has_vapor = .false.
    deallocate(mnew, gnew)
  end subroutine vapor_rebin


  subroutine reference_mass(elem, nt)
    ! refmass: the air mass of each cell and layer at time level nt that the particle
    ! numbers are compared with: all of it, or the dry air

    type (element_t), intent(in) :: elem(:)
    integer,          intent(in) :: nt

    integer :: ie, k

    do ie = 1, nelemd
       do k = 1, nlev
          if (pmc_ref == 1) then
             refmass(:,:,k,ie) = subcell_integration(elem(ie)%state%dp3d(:,:,k,nt) &
                  *(1 - elem(ie)%state%Q(:,:,k,1)), np, pmc_nc, elem(ie)%metdet)
          else
             refmass(:,:,k,ie) = subcell_integration(elem(ie)%state%dp3d(:,:,k,nt), np, &
                  pmc_nc, elem(ie)%metdet)
          end if
       end do
    end do
  end subroutine reference_mass


  subroutine position(p, r)
    ! where particle p is on the unit sphere, by interpolation from the GLL nodes

    integer,               intent(in)  :: p
    real (kind=real_kind), intent(out) :: r(3)

    real (kind=real_kind) :: lx(np), ly(np)
    integer :: a, b

    call lagrange(-1 + 2*((p_i(p) - 1) + p_x(p))/pmc_nc, lx)
    call lagrange(-1 + 2*((p_j(p) - 1) + p_y(p))/pmc_nc, ly)
    r = 0
    do b = 1, np
       do a = 1, np
          r = r + lx(a)*ly(b)*xyz(:,a,b,p_ie(p))
       end do
    end do
    r = r/sqrt(sum(r*r))
  end subroutine position


  subroutine set_start()
    ! record where every particle starts (after node_pressure for the starting time)

    integer :: p

    do p = 1, npart
       call position(p, p_r0(:,p))
       p_c0(p) = depth(p)
    end do
  end subroutine set_start


  subroutine pmc_mix_physics(elem, n0, ex)
    ! EAM, after the physics: ex(c,k,ie) is the air mass per unit area (Pa) that the
    ! turbulent mixing of the physics exchanged between layers k and k+1 of the physics
    ! column c = i + (j - 1) pmc_nc of element ie, which is cell (i,j) of the particles.
    ! The particles jump between the layers accordingly (pmc_mix), with the air mass
    ! that their numbers refer to. The layers are those of time level n0.

    type (element_t),      intent(in) :: elem(:)
    integer,               intent(in) :: n0
    real (kind=real_kind), intent(in) :: ex(:,:,:)

    real (kind=real_kind) :: loc(2), glob(2)
    integer :: ie, i, j, k, ierr

    if (pmc_mix == 0 .or. .not. started .or. pmc_transport == 3) return
    call t_startf('pmc_mix')
    if (.not. allocated(exch)) allocate(exch(pmc_nc,pmc_nc,nlev,nelemd))
    do ie = 1, nelemd
       do k = 1, nlev
          do j = 1, pmc_nc
             do i = 1, pmc_nc
                exch(i,j,k,ie) = ex(i + (j - 1)*pmc_nc, k, ie)
             end do
          end do
       end do
    end do
    call reference_mass(elem, n0)
    call pmc_mix_jumps(refmass)
    call t_stopf('pmc_mix')
    if (pmc_stat_freq > 0) then
       if (mod(nstep, pmc_stat_freq) == 0) then
          loc(1) = npart
          loc(2) = nmixjump
          call MPI_Allreduce(loc, glob, 2, MPIreal_t, MPI_SUM, mix_comm, ierr)
          if (mix_master) write(iulog,'(a,i8,f10.4)') 'pmc mixing: step, jumps between '// &
               'the layers per particle in this physics step:', nstep, &
               glob(2)/max(glob(1), 1.0_real_kind)
       end if
    end if
  end subroutine pmc_mix_physics


  subroutine pmc_conv_physics(elem, n0, cv)
    ! EAM, after the physics: cv(c,k,1:4,ie) is the dry air mass per unit area (Pa) that the
    ! deep convection entrained into the updraft, detrained from the updraft, entrained
    ! into the downdraft and detrained from the downdraft in layer k of the physics column
    ! c = i + (j - 1) pmc_nc of element ie, which is cell (i,j) of the particles. The
    ! particles move between the layers accordingly (pmc_conv), with the air mass that
    ! their numbers refer to. The layers are those of time level n0.

    type (element_t),      intent(in) :: elem(:)
    integer,               intent(in) :: n0
    real (kind=real_kind), intent(in) :: cv(:,:,:,:)

    real (kind=real_kind), allocatable :: m(:,:,:), bud(:,:,:,:), mu(:,:,:), md(:,:,:)
    logical,               allocatable :: active(:,:)
    real (kind=real_kind) :: loc(4), glob(4)
    integer :: ie, i, j, c, p, nride, ncol2, ierr

    if (pmc_conv == 0 .or. .not. started .or. pmc_transport == 3) return
    call t_startf('pmc_conv')
    call reference_mass(elem, n0)
    ncol2 = pmc_nc*pmc_nc
    allocate(m(nlev,ncol2,nelemd), bud(nlev,4,ncol2,nelemd), mu(0:nlev,ncol2,nelemd), &
         md(0:nlev,ncol2,nelemd), active(ncol2,nelemd))
    do ie = 1, nelemd
       do j = 1, pmc_nc
          do i = 1, pmc_nc
             c = i + (j - 1)*pmc_nc
             m(:,c,ie) = refmass(i,j,:,ie)/area(i,j,ie)
             bud(:,:,c,ie) = cv(c,1:nlev,1:4,ie)
             call pmc_conv_fluxes(nlev, bud(:,1,c,ie), bud(:,2,c,ie), bud(:,3,c,ie), &
                  bud(:,4,c,ie), mu(:,c,ie), md(:,c,ie), active(c,ie))
          end do
       end do
    end do
    nride = 0
    do p = 1, npart
       ie = p_ie(p)
       c = p_i(p) + (p_j(p) - 1)*pmc_nc
       if (.not. active(c,ie)) cycle
       call pmc_conv_path(nlev, m(:,c,ie), bud(:,1,c,ie), bud(:,2,c,ie), bud(:,3,c,ie), &
            bud(:,4,c,ie), mu(:,c,ie), md(:,c,ie), p_k(p), p_s(p), nride)
    end do
    call t_stopf('pmc_conv')
    if (pmc_stat_freq > 0) then
       if (mod(nstep, pmc_stat_freq) == 0) then
          loc(1) = npart
          loc(2) = nride
          loc(3) = count(active)
          loc(4) = size(active)
          call MPI_Allreduce(loc, glob, 4, MPIreal_t, MPI_SUM, mix_comm, ierr)
          if (mix_master) write(iulog,'(a,i8,es12.4,f10.4)') 'pmc convection: step, rides '// &
               'in drafts per particle in this physics step, fraction of the columns with '// &
               'deep convection:', nstep, glob(2)/max(glob(1), 1.0_real_kind), glob(3)/glob(4)
       end if
    end if
    deallocate(m, bud, mu, md, active)
  end subroutine pmc_conv_physics


  function pmc_started() result(r)
    ! true when the particles exist (from the first dynamics step)
    logical :: r
    r = started
  end function pmc_started


  subroutine pmc_column_mass(elem, n0, ie, mref, mtot)
    ! EAM: the reference mass of the particles and the total air mass of the layers per unit
    ! area (Pa) in the physics columns of element ie, at time level n0

    type (element_t),      intent(in)  :: elem(:)
    integer,               intent(in)  :: n0, ie
    real (kind=real_kind), intent(out) :: mref(:,:), mtot(:,:)

    real (kind=real_kind) :: r(pmc_nc,pmc_nc), t(pmc_nc,pmc_nc)
    integer :: i, j, k

    do k = 1, nlev
       t = subcell_integration(elem(ie)%state%dp3d(:,:,k,n0), np, pmc_nc, elem(ie)%metdet)
       r = t
       if (pmc_ref == 1) r = subcell_integration(elem(ie)%state%dp3d(:,:,k,n0) &
            *(1 - elem(ie)%state%Q(:,:,k,1)), np, pmc_nc, elem(ie)%metdet)
       do j = 1, pmc_nc
          do i = 1, pmc_nc
             mref(i+(j-1)*pmc_nc,k) = r(i,j)/area(i,j,ie)
             mtot(i+(j-1)*pmc_nc,k) = t(i,j)/area(i,j,ie)
          end do
       end do
    end do
  end subroutine pmc_column_mass


  subroutine pmc_tag_value(p, r, v)
    ! Test with tagged particles: values of the three tracers, per unit dry air, at the
    ! pressure p (Pa) and the point r of the unit sphere at the start of the run.
    ! 1: air near the surface, falling from 1 at 1000 hPa to 0 at 700 hPa
    ! 2: the same times a smooth function of the horizontal position between 0 and 1
    ! 3: linear in pressure

    real (kind=real_kind), intent(in)  :: p, r(3)
    real (kind=real_kind), intent(out) :: v(ntag)

    real (kind=real_kind), parameter :: p1 = 7.0e4_real_kind, p2 = 1.0e5_real_kind
    real (kind=real_kind), parameter :: pi = 3.141592653589793238_real_kind
    real (kind=real_kind) :: a

    a = min(max((p - p1)/(p2 - p1), 0.0_real_kind), 1.0_real_kind)
    v(1) = (1 - cos(pi*a))/2
    v(2) = v(1)*(1 + r(1))/2
    v(3) = p/p2
  end subroutine pmc_tag_value


  subroutine pmc_mix_tracers(elem, n0, ex, q)
    ! EAM, test with tagged particles: mix the test tracers q (per unit moist air, on the
    ! physics columns) between the layers with the exchange ex of pmc_mix_physics, in
    ! explicit sub-steps as the physics mixes the aerosol. The mixing ratio per unit dry
    ! air is mixed, with the dry air masses that the particles see.

    type (element_t),      intent(in)    :: elem(:)
    integer,               intent(in)    :: n0
    real (kind=real_kind), intent(in)    :: ex(:,:,:)
    real (kind=real_kind), intent(inout) :: q(:,:,:,:)

    real (kind=real_kind) :: tot(pmc_nc,pmc_nc,nlev), m(nlev), dp(nlev), r(nlev), f(0:nlev), &
         rate
    integer :: ie, i, j, k, c, it, n, nsub

    if (pmc_tag == 0 .or. pmc_mix == 0 .or. .not. started) return
    if (any(pmc_tag_index == 0)) return
    call reference_mass(elem, n0)
    do ie = 1, nelemd
       do k = 1, nlev
          tot(:,:,k) = subcell_integration(elem(ie)%state%dp3d(:,:,k,n0), np, pmc_nc, &
               elem(ie)%metdet)
       end do
       do j = 1, pmc_nc
          do i = 1, pmc_nc
             c = i + (j - 1)*pmc_nc
             m = refmass(i,j,:,ie)/area(i,j,ie)
             dp = tot(i,j,:)/area(i,j,ie)
             rate = 0
             do k = 1, nlev
                f(0) = ex(c,k,ie)
                if (k == nlev) f(0) = 0
                if (k > 1) f(0) = f(0) + ex(c,k-1,ie)
                rate = max(rate, f(0)/m(k))
             end do
             nsub = int(rate/0.9_real_kind) + 1
             do it = 1, ntag
                r = q(c,:,pmc_tag_index(it),ie)*dp/m
                f = 0
                do n = 1, nsub
                   do k = 1, nlev - 1
                      f(k) = ex(c,k,ie)/nsub*(r(k+1) - r(k))
                   end do
                   r = r + (f(1:nlev) - f(0:nlev-1))/m
                end do
                q(c,:,pmc_tag_index(it),ie) = r*m/dp
             end do
          end do
       end do
    end do
  end subroutine pmc_mix_tracers


  subroutine tag_statistics(elem, hybrid, n0)
    ! Test with tagged particles: the values of the particles (pmc_tag_value at their
    ! starting points) against the test tracers of the model, per unit dry air.
    ! By layer: the mean of the particles, its standard error, and the mean of the tracer.
    ! By cell: with vbar and s2 the mean and the variance of the values of the n particles
    ! of a cell and layer and r the mixing ratio of the tracer there, the sums over the cells
    ! with n >= 2, weighted with the dry air mass, of (vbar - r)^2, of s2/n, which is the
    ! expectation of the part of it that is sampling noise, and of r^2.

    type (element_t), intent(in) :: elem(:)
    type (hybrid_t),  intent(in) :: hybrid
    integer,          intent(in) :: n0

    real (kind=real_kind), allocatable :: s0(:,:,:,:), s1(:,:,:,:,:), s2(:,:,:,:,:)
    real (kind=real_kind) :: v(ntag), r(pmc_nc,pmc_nc), m(pmc_nc,pmc_nc), vb, var, w
    real (kind=real_kind) :: loc(nlev,2+3*ntag), glob(nlev,2+3*ntag), cl(4,ntag), cg(4,ntag)
    integer :: p, ie, i, j, k, it, ierr

    if (any(pmc_tag_index == 0)) return
    allocate(s0(pmc_nc,pmc_nc,nlev,nelemd), s1(pmc_nc,pmc_nc,nlev,nelemd,ntag), &
         s2(pmc_nc,pmc_nc,nlev,nelemd,ntag))
    s0 = 0
    s1 = 0
    s2 = 0
    do p = 1, npart
       call pmc_tag_value(ptop + p_c0(p), p_r0(:,p), v)
       i = p_i(p)
       j = p_j(p)
       k = p_k(p)
       ie = p_ie(p)
       s0(i,j,k,ie) = s0(i,j,k,ie) + 1
       s1(i,j,k,ie,:) = s1(i,j,k,ie,:) + v
       s2(i,j,k,ie,:) = s2(i,j,k,ie,:) + v*v
    end do
    loc = 0
    cl = 0
    do ie = 1, nelemd
       do k = 1, nlev
          m = refmass(:,:,k,ie)
          loc(k,1) = loc(k,1) + sum(s0(:,:,k,ie))
          loc(k,2) = loc(k,2) + sum(m)
          do it = 1, ntag
             r = subcell_integration(elem(ie)%state%dp3d(:,:,k,n0) &
                  *elem(ie)%state%Q(:,:,k,pmc_tag_index(it)), np, pmc_nc, elem(ie)%metdet)
             loc(k,3*it) = loc(k,3*it) + sum(s1(:,:,k,ie,it))
             loc(k,3*it+1) = loc(k,3*it+1) + sum(s2(:,:,k,ie,it))
             loc(k,3*it+2) = loc(k,3*it+2) + sum(r)
             r = r/m
             do j = 1, pmc_nc
                do i = 1, pmc_nc
                   w = s0(i,j,k,ie)
                   if (w < 1.5_real_kind) cycle
                   vb = s1(i,j,k,ie,it)/w
                   var = max(s2(i,j,k,ie,it)/w - vb*vb, 0.0_real_kind)*w/(w - 1)
                   cl(1,it) = cl(1,it) + m(i,j)*(vb - r(i,j))**2
                   cl(2,it) = cl(2,it) + m(i,j)*var/w
                   cl(3,it) = cl(3,it) + m(i,j)*r(i,j)**2
                   cl(4,it) = cl(4,it) + m(i,j)*vb**2
                end do
             end do
          end do
       end do
    end do
    deallocate(s0, s1, s2)
    call MPI_Allreduce(loc, glob, size(loc), MPIreal_t, MPI_SUM, hybrid%par%comm, ierr)
    call MPI_Allreduce(cl, cg, size(cl), MPIreal_t, MPI_SUM, hybrid%par%comm, ierr)
    if (hybrid%masterthread) then
       do it = 1, ntag
          write(iulog,'(a,i2,i8,4es12.4)') 'pmc tag cells: tracer, step, l2 norm of the'// &
               ' tracer, of particles minus tracer by cell, of the sampling noise, of the'// &
               ' particles:', it, nstep, sqrt(cg(3,it)), sqrt(cg(1,it)), sqrt(cg(2,it)), &
               sqrt(cg(4,it))
          write(iulog,'(a,i2,i8,500es12.5)') 'pmc tag particles:', it, nstep, &
               glob(:,3*it)/max(glob(:,1), 1.0_real_kind)
          write(iulog,'(a,i2,i8,500es12.5)') 'pmc tag error:    ', it, nstep, &
               sqrt(max(glob(:,3*it+1)/max(glob(:,1), 1.0_real_kind) &
               - (glob(:,3*it)/max(glob(:,1), 1.0_real_kind))**2, 0.0_real_kind) &
               /max(glob(:,1), 1.0_real_kind))
          write(iulog,'(a,i2,i8,500es12.5)') 'pmc tag tracer:   ', it, nstep, &
               glob(:,3*it+2)/glob(:,2)
       end do
       write(iulog,'(a,i8,500es12.5)') 'pmc tag mass:     ', nstep, glob(:,2)/sum(glob(:,2))
    end if
  end subroutine tag_statistics


  subroutine pmc_mix_jumps(mass)
    ! Turbulent mixing between the layers of a column of cells. The host model mixes two
    ! neighboring layers by exchanging air between them. exch(i,j,k,ie) is the air mass
    ! that layers k and k+1 of cell (i,j) exchange per unit area in this step, as a
    ! pressure (Pa), and mass(i,j,k,ie) the air mass of the cell and layer (as mass_end).
    ! A particle in layer k jumps to layer k+1 at the rate exch(k)/m_k per step and to
    ! layer k-1 at the rate exch(k-1)/m_k, m_k being the mass of its layer per unit
    ! area, and it takes a uniformly distributed place in its new layer. The exchange
    ! moves as much air up as down, so a uniform mixing ratio stays uniform in
    ! expectation, and the expected particle number per unit air mass follows the
    ! equation of the host model for the mixing ratio, exactly in time for constant
    ! exchange rates. (pmc_mix is the name of the option.)

    real (kind=real_kind), intent(in) :: mass(:,:,:,:)

    real (kind=real_kind) :: left, up, down, r, u, mk
    integer :: p, ie, i, j, k
    logical :: moved

    nmixjump = 0
    do p = 1, npart
       ie = p_ie(p)
       i = p_i(p)
       j = p_j(p)
       k = p_k(p)
       left = 1
       moved = .false.
       do
          mk = mass(i,j,k,ie)/area(i,j,ie)
          up = 0
          down = 0
          if (k > 1) up = exch(i,j,k-1,ie)/mk
          if (k < nlev) down = exch(i,j,k,ie)/mk
          r = up + down
          if (r <= 0) exit
          ! the time to the next jump is exponentially distributed
          call random_number(u)
          left = left + log(1 - u)/r
          if (left <= 0) exit
          call random_number(u)
          if (u*r < down) then
             k = k + 1
          else
             k = k - 1
          end if
          moved = .true.
          nmixjump = nmixjump + 1
       end do
       if (moved) then
          p_k(p) = k
          call random_number(u)
          p_s(p) = u
       end if
    end do
  end subroutine pmc_mix_jumps


  subroutine mix_test_exchange(dt)
    ! exch for the test with pmc_mix_tau: the diffusivity in pressure is
    ! D = C^2 (1 - zeta^2)/(4 pmc_mix_tau), with C the pressure thickness of the column
    ! and zeta = 2 c/C - 1 at the depth c (pressure below the model top). The air mass
    ! exchanged through an interface in the time dt is D dt/(distance of the middles of
    ! the two layers).

    real (kind=real_kind), intent(in) :: dt

    real (kind=real_kind) :: c(0:nlev), zeta
    integer :: ie, i, j, k

    if (.not. allocated(exch)) allocate(exch(pmc_nc,pmc_nc,nlev,nelemd))
    do ie = 1, nelemd
       do j = 1, pmc_nc
          do i = 1, pmc_nc
             c(0) = 0
             do k = 1, nlev
                c(k) = c(k-1) + mass_end(i,j,k,ie)/area(i,j,ie)
             end do
             do k = 1, nlev - 1
                zeta = 2*c(k)/c(nlev) - 1
                exch(i,j,k,ie) = c(nlev)**2*(1 - zeta**2)/(4*pmc_mix_tau)*dt &
                     /((c(k+1) - c(k-1))/2)
             end do
             exch(i,j,nlev,ie) = 0
          end do
       end do
    end do
  end subroutine mix_test_exchange


  subroutine mix_statistics(hybrid, time)
    ! Test with pmc_mix_tau over a flat surface and without vertical motion (test 3g):
    ! with zeta0 and zeta the normalized depth of a particle at the start and now, the
    ! mean over the particles of P_l(zeta0) P_l(zeta) divided by that of P_l(zeta0)^2 is
    ! exp(-l (l + 1) time/pmc_mix_tau) for the exact solution. Printed for l = 1 to 4,
    ! with the exact values and the number of jumps per particle in the last step.

    type (hybrid_t),       intent(in) :: hybrid
    real (kind=real_kind), intent(in) :: time

    integer, parameter :: nl = 4
    real (kind=real_kind) :: loc(2*nl+2), glob(2*nl+2), z0, z1, p0(nl), p1(nl), ctot
    integer :: p, l, ierr

    ! the pressure thickness of the column of the test (1000 hPa at the surface)
    ctot = 1.0e5_real_kind - ptop
    loc = 0
    do p = 1, npart
       z0 = 2*p_c0(p)/ctot - 1
       z1 = 2*depth(p)/ctot - 1
       call legendre_p(z0, p0)
       call legendre_p(z1, p1)
       loc(1:nl) = loc(1:nl) + p0*p1
       loc(nl+1:2*nl) = loc(nl+1:2*nl) + p0*p0
    end do
    loc(2*nl+1) = npart
    loc(2*nl+2) = nmixjump
    call MPI_Allreduce(loc, glob, 2*nl+2, MPIreal_t, MPI_SUM, hybrid%par%comm, ierr)
    if (hybrid%masterthread) then
       write(iulog,'(a,f9.4,4(f10.6,f10.6),f9.4)') 'pmc mix: days, for l = 1 to 4 the '// &
            'correlation of P_l of the depth at the start and now and its exact value, '// &
            'jumps per particle in the last step:', time/86400, &
            (glob(l)/glob(nl+l), exp(-l*(l + 1)*time/pmc_mix_tau), l = 1, nl), &
            glob(2*nl+2)/max(glob(2*nl+1), 1.0_real_kind)
    end if

  contains

    subroutine legendre_p(x, pl)
      real (kind=real_kind), intent(in)  :: x
      real (kind=real_kind), intent(out) :: pl(nl)
      pl(1) = x
      pl(2) = (3*x*x - 1)/2
      pl(3) = (5*x**3 - 3*x)/2
      pl(4) = (35*x**4 - 30*x*x + 3)/8
    end subroutine legendre_p
  end subroutine mix_statistics


  subroutine node_pressure(elem, tl)
    ! the pressure below that of the model top at the GLL nodes, on the interfaces of the
    ! layers at time level tl, for depth

    type (element_t), intent(in) :: elem(:)
    integer,          intent(in) :: tl

    integer :: ie, k

    if (.not. allocated(pnode)) allocate(pnode(np,np,0:nlev,nelemd))
    do ie = 1, nelemd
       pnode(:,:,0,ie) = 0
       do k = 1, nlev
          pnode(:,:,k,ie) = pnode(:,:,k-1,ie) + elem(ie)%state%dp3d(:,:,k,tl)
       end do
    end do
  end subroutine node_pressure


  function depth(p) result(c)
    ! The air mass above particle p per unit area, as a pressure (Pa): the pressure at the
    ! place of the particle less that at the model top. The layer interfaces above and
    ! below the particle are interpolated from the GLL nodes to its horizontal position,
    ! so that this holds over sloping layers too.

    integer, intent(in) :: p
    real (kind=real_kind) :: c

    real (kind=real_kind) :: lx(np), ly(np)
    integer :: a, b, k, ie

    call lagrange(-1 + 2*((p_i(p) - 1) + p_x(p))/pmc_nc, lx)
    call lagrange(-1 + 2*((p_j(p) - 1) + p_y(p))/pmc_nc, ly)
    k = p_k(p)
    ie = p_ie(p)
    c = 0
    do b = 1, np
       do a = 1, np
          c = c + lx(a)*ly(b)*((1 - p_s(p))*pnode(a,b,k-1,ie) + p_s(p)*pnode(a,b,k,ie))
       end do
    end do
  end function depth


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

    real (kind=real_kind) :: mloc, mglob, lam, u(3), v, rho, rmax
    integer :: ie, i, j, k, n, m, ierr, nseed
    integer, allocatable :: seed(:)

    mloc = sum(refmass)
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
                lam = cnum*refmass(i,j,k,ie)
                n = poisson(lam)
                call reserve(npart + n)
                do m = 1, n
                   call random_number(u)
                   if (pmc_order == 3) then
                      ! distributed as the linear air mass of the cell (smf_gradient)
                      rmax = smf_mass0(i,j,k,ie) + (abs(smf_grad0(i,j,1,k,ie)) &
                           + abs(smf_grad0(i,j,2,k,ie)))/2
                      do
                         rho = smf_mass0(i,j,k,ie) &
                              + smf_grad0(i,j,1,k,ie)*(u(1) - 0.5_real_kind) &
                              + smf_grad0(i,j,2,k,ie)*(u(2) - 0.5_real_kind)
                         call random_number(v)
                         if (v*rmax <= rho) exit
                         call random_number(u)
                      end do
                   end if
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
    call grow_real(p_c0)
    call grow_real2(p_r0)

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

    subroutine grow_real2(a)
      real (kind=real_kind), allocatable, intent(inout) :: a(:,:)
      real (kind=real_kind), allocatable :: t(:,:)
      allocate(t(3,newcap))
      if (npart > 0) t(:,1:npart) = a(:,1:npart)
      call move_alloc(t, a)
    end subroutine grow_real2

  end subroutine reserve


  subroutine rebin(mnew, gnew)
    ! new layers for the particles of the cell columns whose layer masses mnew differ from
    ! those at the end of the last step: keep the place in the cumulative mass of the column

    real (kind=real_kind), intent(in) :: mnew(:,:,:,:), gnew(:,:,:,:,:)

    real (kind=real_kind), allocatable :: co(:,:,:,:), cn(:,:,:,:)
    logical :: changed(nelemd)
    real (kind=real_kind) :: c
    integer :: ie, i, j, k, p

    do ie = 1, nelemd
       changed(ie) = any(mass_end(:,:,:,ie) /= mnew(:,:,:,ie))
    end do
    if (.not. any(changed)) return
    if (pmc_order == 3) then
       call rebin_rho(mnew, gnew, changed)
       return
    end if

    allocate(co(0:nlev,pmc_nc,pmc_nc,nelemd), cn(0:nlev,pmc_nc,pmc_nc,nelemd))
    co(0,:,:,:) = 0
    cn(0,:,:,:) = 0
    do ie = 1, nelemd
       do k = 1, nlev
          co(k,:,:,ie) = co(k-1,:,:,ie) + mass_end(:,:,k,ie)
          cn(k,:,:,ie) = cn(k-1,:,:,ie) + mnew(:,:,k,ie)
       end do
    end do

    do p = 1, npart
       ie = p_ie(p)
       if (.not. changed(ie)) cycle
       i = p_i(p)
       j = p_j(p)
       k = p_k(p)
       ! a remap keeps the column mass, to rounding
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
            (c - cn(k-1,i,j,ie))/mnew(i,j,k,ie)))
    end do
    deallocate(co, cn)
  end subroutine rebin


  subroutine rebin_rho(mnew, gnew, changed)
    ! rebin for pmc_order = 3: the air mass above the particle is that at its own place
    ! (x,y) in the cell, with the linear fits of the layers before and after the remap

    real (kind=real_kind), intent(in) :: mnew(:,:,:,:), gnew(:,:,:,:,:)
    logical,               intent(in) :: changed(:)

    ! cumulative sums over the layers of the three coefficients of the fits
    real (kind=real_kind), allocatable :: co(:,:,:,:,:), cn(:,:,:,:,:)
    real (kind=real_kind) :: w(3), c, ro, rn
    integer :: ie, i, j, k, p

    allocate(co(3,0:nlev,pmc_nc,pmc_nc,nelemd), cn(3,0:nlev,pmc_nc,pmc_nc,nelemd))
    co(:,0,:,:,:) = 0
    cn(:,0,:,:,:) = 0
    do ie = 1, nelemd
       if (.not. changed(ie)) cycle
       do k = 1, nlev
          co(1,k,:,:,ie) = co(1,k-1,:,:,ie) + mass_end(:,:,k,ie)
          co(2,k,:,:,ie) = co(2,k-1,:,:,ie) + grad_end(:,:,1,k,ie)
          co(3,k,:,:,ie) = co(3,k-1,:,:,ie) + grad_end(:,:,2,k,ie)
          cn(1,k,:,:,ie) = cn(1,k-1,:,:,ie) + mnew(:,:,k,ie)
          cn(2,k,:,:,ie) = cn(2,k-1,:,:,ie) + gnew(:,:,1,k,ie)
          cn(3,k,:,:,ie) = cn(3,k-1,:,:,ie) + gnew(:,:,2,k,ie)
       end do
    end do

    do p = 1, npart
       ie = p_ie(p)
       if (.not. changed(ie)) cycle
       i = p_i(p)
       j = p_j(p)
       k = p_k(p)
       w(1) = 1
       w(2) = p_x(p) - 0.5_real_kind
       w(3) = p_y(p) - 0.5_real_kind
       ro = sum(w*(co(:,k,i,j,ie) - co(:,k-1,i,j,ie)))
       ! a remap keeps the column mass, to rounding
       c = (sum(w*co(:,k-1,i,j,ie)) + p_s(p)*ro) &
            *(sum(w*cn(:,nlev,i,j,ie))/sum(w*co(:,nlev,i,j,ie)))
       do while (k > 1)
          if (c >= sum(w*cn(:,k-1,i,j,ie))) exit
          k = k - 1
       end do
       do while (k < nlev)
          if (c < sum(w*cn(:,k,i,j,ie))) exit
          k = k + 1
       end do
       rn = sum(w*(cn(:,k,i,j,ie) - cn(:,k-1,i,j,ie)))
       p_k(p) = k
       p_s(p) = min(1.0_real_kind, max(0.0_real_kind, (c - sum(w*cn(:,k-1,i,j,ie)))/rn))
    end do
    deallocate(co, cn)
  end subroutine rebin_rho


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
       force_stop = round > 200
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
       call t_startf('pmc_exchange')
       call exchange(hybrid, nsent)
       call t_stopf('pmc_exchange')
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
    if (force_stop) then
       p_tau(p) = 1
       nstuck = nstuck + 1
       return
    end if
    if (pmc_order >= 2 .or. pmc_vorder >= 2) then
       call move_one_o2(p, dest)
       return
    end if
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


  subroutine move_one_o2(p, dest)
    ! As move_one, with a mass flux that varies linearly along each face (pmc_order = 2).
    !
    ! With f the inward face fluxes of the cell and g their first moments along the faces
    ! (smf_mom), the mass flux in the cell is that of move_one plus the curl of
    !   psi = ((1-x) cw + x ce)(y^2-y) + ((1-y) cs + y cn)(x^2-x),
    !   cs = -6 g_s, ce = -6 g_e, cn = 6 g_n, cw = 6 g_w.
    ! psi is zero at the four corners, so the face fluxes are unchanged. On each face the
    ! normal flux has the profile f + 12 g (t - 1/2), the same from both sides, and the
    ! divergence is the same uniform one as before. The consistency with the cell masses
    ! is therefore unchanged. In the stretched time sigma, d sigma = d tau/m,
    !   dx/dsigma = f_w (1-x) - f_e x + ((1-x) cw + x ce)(2y-1) + (cn - cs)(x^2-x)
    !   dy/dsigma = f_s (1-y) - f_n y - (ce - cw)(y^2-y) - ((1-y) cs + y cn)(2x-1).
    ! cell_path_o2 integrates this path in one cell. With pmc_order = 3 the air mass is
    ! not uniform over the cell, and with pmc_vorder = 2 the mass flux varies across the
    ! layer: see cell_path_rho, which then takes the place of cell_path_o2.

    integer, intent(in)  :: p
    integer, intent(out) :: dest

    real (kind=real_kind), parameter :: tol = 1e-12_real_kind
    real (kind=real_kind) :: f(4), c(4), dm, mt, x, y, s, tau, sig, sig_end, tau0
    integer :: ie, i, j, k, it, e, nzero
    logical :: fail

    dest = -1
    ie = p_ie(p)
    i = p_i(p)
    j = p_j(p)
    k = p_k(p)
    x = p_x(p)
    y = p_y(p)
    s = p_s(p)
    tau = p_tau(p)
    nzero = 0

    do it = 1, max_cross
       if (pmc_order == 3 .or. pmc_vorder >= 2) then
          tau0 = tau
          call path_packed(coef(:,i,j,k,ie), x, y, s, tau, e, fail)
          sig = tau - tau0
       else
          f = smf_flux(i,j,:,k,ie)
          c(1) = -6*smf_mom(i,j,1,k,ie)
          c(2) = -6*smf_mom(i,j,2,k,ie)
          c(3) = 6*smf_mom(i,j,3,k,ie)
          c(4) = 6*smf_mom(i,j,4,k,ie)
          if (pmc_order == 1) c = 0
          dm = f(1) + f(2) + f(3) + f(4)
          mt = smf_mass0(i,j,k,ie) + tau*dm
          sig_end = (1 - tau)/mt*log1p_over(dm*(1 - tau)/mt)
          call cell_path_o2(f, c, sig_end, x, y, sig, e, fail)
          if (e /= 0) tau = min(1.0_real_kind, tau + mt*sig*expp_over(dm*sig))
       end if
       if (fail) nstuck = nstuck + 1
       if (e == 0) then
          tau = 1
          exit
       end if
       if (sig > 0) then
          nzero = 0
       else
          nzero = nzero + 1
          if (nzero > 2) then
             ! pushed to this face from both sides: stay just inside it
             if (e == 2) x = 1 - tol
             if (e == 4) x = tol
             if (e == 3) y = 1 - tol
             if (e == 1) y = tol
             nstuck = nstuck + 1
             tau = 1
             exit
          end if
       end if

       select case (e)
       case (1)
          y = 0
       case (2)
          x = 1
       case (3)
          y = 1
       case (4)
          x = 0
       end select
       call cross_face(e, ie, i, j, x, y, dest)
       if (dest >= 0) exit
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
    p_s(p) = s
    p_tau(p) = tau
  end subroutine move_one_o2


  ! >>> cell path: these routines use nothing but real_kind and are tested on their own
  subroutine cell_path_o2(f, c, sig_end, x, y, sig, e, fail)
    ! Follow the mass flux flux_vel(f, c) in the unit cell from (x,y) for the stretched
    ! time sig_end, or until the path leaves the cell. On return (x,y) is the new place,
    ! sig the stretched time used and e the face through which the path leaves (1 south,
    ! 2 east, 3 north, 4 west, 0: it stays in the cell). fail: the search did not converge.
    !
    ! The path is integrated with fourth-order Runge-Kutta steps of at most hmax of a
    ! cell. When a step ends outside the cell, the length of the step is sought for which
    ! it ends within tol outside the cell, by the secant rule safeguarded with bisection.
    ! A path that starts on a face where the flux points out of the cell leaves at once.

    real (kind=real_kind), intent(in)    :: f(4), c(4), sig_end
    real (kind=real_kind), intent(inout) :: x, y
    real (kind=real_kind), intent(out)   :: sig
    integer,               intent(out)   :: e
    logical,               intent(out)   :: fail

    real (kind=real_kind), parameter :: tol = 1e-12_real_kind, hmax = 0.125_real_kind
    integer, parameter :: max_sub = 1000, max_try = 200
    real (kind=real_kind) :: vmax, h, x1, y1, hlo, xlo, ylo, hhi, xhi, yhi, hm, xm, ym
    real (kind=real_kind) :: glo, ghi, u, v
    integer :: sub, try, side, same

    sig = 0
    e = 0
    fail = .false.
    vmax = max(max(abs(f(4)), abs(f(2))) + max(abs(c(4)), abs(c(2))) + abs(c(3) - c(1))/4, &
         max(abs(f(1)), abs(f(3))) + max(abs(c(1)), abs(c(3))) + abs(c(2) - c(4))/4)

    do sub = 1, max_sub
       if (sig >= sig_end*(1 - 1e-14_real_kind)) return
       if (x <= 0 .or. x >= 1 .or. y <= 0 .or. y >= 1) then
          call flux_vel(f, c, x, y, u, v)
          if (y <= 0 .and. v < 0) e = 1
          if (x >= 1 .and. u > 0) e = 2
          if (y >= 1 .and. v > 0) e = 3
          if (x <= 0 .and. u < 0) e = 4
          if (e /= 0) return
       end if
       h = sig_end - sig
       if (vmax*h > hmax) h = hmax/vmax
       call rk4_flux(f, c, x, y, h, x1, y1)
       if (in_cell(x1, y1)) then
          x = x1
          y = y1
          sig = sig + h
          cycle
       end if

       ! the step leaves the cell: hlo is a step that ends in the cell, hhi one that
       ! ends outside
       hlo = 0
       xlo = x
       ylo = y
       hhi = h
       xhi = x1
       yhi = y1
       side = 0
       same = 0
       do try = 1, max_try
          call overshoot(xhi, yhi, e, ghi)
          if (ghi <= tol) exit
          glo = face_side(e, xlo, ylo)
          if (glo >= -tol) then
             ! the inner end is on the face already: the path leaves there if the flux
             ! points out, otherwise it first moves into the cell and returns to the face
             call flux_vel(f, c, xlo, ylo, u, v)
             if ((e == 1 .and. v < 0) .or. (e == 2 .and. u > 0) &
                  .or. (e == 3 .and. v > 0) .or. (e == 4 .and. u < 0)) then
                hhi = hlo
                xhi = xlo
                yhi = ylo
                exit
             end if
          end if
          hm = hlo + (hhi - hlo)*glo/(glo - ghi)
          if (same >= 2 .or. hm <= hlo .or. hm >= hhi) then
             hm = (hlo + hhi)/2
             same = 0
          end if
          if (hm <= hlo .or. hm >= hhi) exit ! no number between the two: take hhi
          call rk4_flux(f, c, x, y, hm, xm, ym)
          if (in_cell(xm, ym)) then
             hlo = hm
             xlo = xm
             ylo = ym
             if (side /= 1) same = 0
             side = 1
          else
             hhi = hm
             xhi = xm
             yhi = ym
             if (side /= 2) same = 0
             side = 2
          end if
          same = same + 1
       end do
       if (try > max_try) fail = .true.
       x = min(1.0_real_kind, max(0.0_real_kind, xhi))
       y = min(1.0_real_kind, max(0.0_real_kind, yhi))
       sig = sig + hhi
       return
    end do
    fail = .true.
  end subroutine cell_path_o2


  function in_cell(x, y) result(r)
    real (kind=real_kind), intent(in) :: x, y
    logical :: r
    r = x >= 0 .and. x <= 1 .and. y >= 0 .and. y <= 1
  end function in_cell


  subroutine overshoot(x, y, e, g)
    ! the face of the unit cell that (x,y) lies furthest beyond, and how far

    real (kind=real_kind), intent(in)  :: x, y
    integer,               intent(out) :: e
    real (kind=real_kind), intent(out) :: g

    e = 1
    g = -y
    if (x - 1 > g) then
       e = 2
       g = x - 1
    end if
    if (y - 1 > g) then
       e = 3
       g = y - 1
    end if
    if (-x > g) then
       e = 4
       g = -x
    end if
  end subroutine overshoot


  function face_side(e, x, y) result(g)
    ! how far (x,y) lies beyond face e of the unit cell (negative: on the inner side)

    integer,               intent(in) :: e
    real (kind=real_kind), intent(in) :: x, y
    real (kind=real_kind) :: g

    select case (e)
    case (1)
       g = -y
    case (2)
       g = x - 1
    case (3)
       g = y - 1
    case default
       g = -x
    end select
  end function face_side


  subroutine cell_path_rho(f, c, m0, dm, g0, dg, sh, x, y, s, tau, e, fail)
    ! As cell_path_o2, for air that is not uniformly distributed over the cell and for a
    ! mass flux that varies across the layer. The air mass per unit area of the unit cell
    ! is linear in place and in time,
    !   rho = m0 + tau dm + (g0(1) + tau dg(1)) (x - 1/2) + (g0(2) + tau dg(2)) (y - 1/2),
    ! with tau the fraction of the step, and it is uniformly distributed over the place s
    ! in the layer (0 at the top, 1 at the bottom). The mass flux at s has three parts:
    !   1. that of flux_vel;
    !   2. (-dg(1) (x^2-x)/2, -dg(2) (y^2-y)/2), which has no normal component on the
    !      faces. With it the divergence of 1 and 2 is minus the change of rho during the
    !      step at every point of the cell;
    !   3. with q = s - 1/2, the flux that is linear between opposite faces and has the
    !      values q sh(:,1) + (q^2 - 1/12) sh(:,2) on them (inward, in the order of f:
    !      face_shear, face_parabola). It adds nothing to the flux of the whole layer. Its
    !      divergence is balanced by the motion across the layer,
    !        rho ds/dtau = -s (1 - s) (sum(sh(:,1))/2 + q sum(sh(:,2))/3),
    !      which is zero at the top and at the bottom of the layer.
    ! Particles that are distributed as rho over the cell and uniformly over s at the
    ! start of the step are so at every tau. The particle moves with the mass flux divided
    ! by rho, from (x,y,s) at tau until tau = 1 or until it leaves the cell through face e.

    ! pack_coef puts the data of the cell together for path_packed, which follows the path.

    real (kind=real_kind), intent(in)    :: f(4), c(4), m0, dm, g0(2), dg(2), sh(4,2)
    real (kind=real_kind), intent(inout) :: x, y, s, tau
    integer,               intent(out)   :: e
    logical,               intent(out)   :: fail

    real (kind=real_kind) :: co(ncoef)

    call pack_coef(f, c, m0, dm, g0, dg, sh, co)
    call path_packed(co, x, y, s, tau, e, fail)
  end subroutine cell_path_rho


  subroutine pack_coef(f, c, m0, dm, g0, dg, sh, co)
    ! The coefficients of the mass flux and the density of cell_path_rho as polynomials in x, y
    ! and q = s - 1/2, in the order in which rho_vel uses them. The last one is the largest part of
    ! the step in which a particle moves by at most hmax in x, y or s. It is zero where the density
    ! is not positive everywhere in the cell during the step.

    real (kind=real_kind), intent(in)  :: f(4), c(4), m0, dm, g0(2), dg(2), sh(4,2)
    real (kind=real_kind), intent(out) :: co(ncoef)

    real (kind=real_kind), parameter :: hmax = 0.125_real_kind
    real (kind=real_kind) :: vmax, rmin

    ! density: 1, x, y, and their changes during the step
    co(1) = m0 - (g0(1) + g0(2))/2
    co(2) = g0(1)
    co(3) = g0(2)
    co(4) = dm - (dg(1) + dg(2))/2
    co(5) = dg(1)
    co(6) = dg(2)
    ! flux in x at x = 0 and at x = 1: 1, 2y - 1, q, q^2 - 1/12; then the part x^2 - x. The
    ! values on a face are those of the neighbor with the opposite sign, to the last bit
    co(7) = f(4)
    co(8) = c(4)
    co(9) = sh(4,1)
    co(10) = sh(4,2)
    co(11) = -f(2)
    co(12) = c(2)
    co(13) = -sh(2,1)
    co(14) = -sh(2,2)
    co(15) = c(3) - c(1) - dg(1)/2
    ! flux in y at y = 0 and at y = 1, in the same way
    co(16) = f(1)
    co(17) = -c(1)
    co(18) = sh(1,1)
    co(19) = sh(1,2)
    co(20) = -f(3)
    co(21) = -c(3)
    co(22) = -sh(3,1)
    co(23) = -sh(3,2)
    co(24) = c(4) - c(2) - dg(2)/2
    ! flux in s: -s (1 - s) times (1, q)
    co(25) = (sh(1,1) + sh(2,1) + sh(3,1) + sh(4,1))/2
    co(26) = (sh(1,2) + sh(2,2) + sh(3,2) + sh(4,2))/3

    vmax = max(max(abs(f(4)), abs(f(2))) + max(abs(c(4)), abs(c(2))) + abs(c(3) - c(1))/4 &
         + abs(dg(1))/8 + max(abs(sh(4,1)), abs(sh(2,1)))/2 &
         + max(abs(sh(4,2)), abs(sh(2,2)))/6, &
         max(abs(f(1)), abs(f(3))) + max(abs(c(1)), abs(c(3))) + abs(c(2) - c(4))/4 &
         + abs(dg(2))/8 + max(abs(sh(1,1)), abs(sh(3,1)))/2 &
         + max(abs(sh(1,2)), abs(sh(3,2)))/6, &
         abs(sum(sh(:,1)))/8 + abs(sum(sh(:,2)))/60)
    ! smallest density in the cell during the step
    rmin = min(m0 - (abs(g0(1)) + abs(g0(2)))/2, &
         m0 + dm - (abs(g0(1) + dg(1)) + abs(g0(2) + dg(2)))/2)
    if (rmin <= 0) then
       co(ncoef) = 0
    else if (vmax > hmax*rmin) then
       co(ncoef) = hmax*rmin/vmax
    else
       co(ncoef) = 1
    end if
  end subroutine pack_coef


  subroutine path_packed(co, x, y, s, tau, e, fail)
    ! the path of cell_path_rho with the coefficients of pack_coef

    real (kind=real_kind), intent(in)    :: co(ncoef)
    real (kind=real_kind), intent(inout) :: x, y, s, tau
    integer,               intent(out)   :: e
    logical,               intent(out)   :: fail

    real (kind=real_kind), parameter :: tol = 1e-12_real_kind
    integer, parameter :: max_sub = 1000, max_try = 200
    real (kind=real_kind) :: h, x1, y1, s1, hlo, xlo, ylo, slo, hhi, xhi, yhi, shi
    real (kind=real_kind) :: hm, xm, ym, sm, glo, ghi, u, v, w
    integer :: sub, try, side, same

    e = 0
    fail = .false.
    if (co(ncoef) <= 0) then
       fail = .true.
       tau = 1
       return
    end if

    do sub = 1, max_sub
       if (tau >= 1 - 1e-14_real_kind) then
          tau = 1
          return
       end if
       if (x <= 0 .or. x >= 1 .or. y <= 0 .or. y >= 1) then
          call rho_vel(co, x, y, s, tau, u, v, w)
          if (y <= 0 .and. v < 0) e = 1
          if (x >= 1 .and. u > 0) e = 2
          if (y >= 1 .and. v > 0) e = 3
          if (x <= 0 .and. u < 0) e = 4
          if (e /= 0) return
       end if
       h = 1 - tau
       if (h > co(ncoef)) h = co(ncoef)
       call rk4_rho(co, x, y, s, tau, h, x1, y1, s1)
       if (in_cell(x1, y1)) then
          x = x1
          y = y1
          s = min(1.0_real_kind, max(0.0_real_kind, s1))
          tau = tau + h
          cycle
       end if

       hlo = 0
       xlo = x
       ylo = y
       slo = s
       hhi = h
       xhi = x1
       yhi = y1
       shi = s1
       side = 0
       same = 0
       do try = 1, max_try
          call overshoot(xhi, yhi, e, ghi)
          if (ghi <= tol) exit
          glo = face_side(e, xlo, ylo)
          if (glo >= -tol) then
             call rho_vel(co, xlo, ylo, slo, tau + hlo, u, v, w)
             if ((e == 1 .and. v < 0) .or. (e == 2 .and. u > 0) &
                  .or. (e == 3 .and. v > 0) .or. (e == 4 .and. u < 0)) then
                hhi = hlo
                xhi = xlo
                yhi = ylo
                shi = slo
                exit
             end if
          end if
          hm = hlo + (hhi - hlo)*glo/(glo - ghi)
          if (same >= 2 .or. hm <= hlo .or. hm >= hhi) then
             hm = (hlo + hhi)/2
             same = 0
          end if
          if (hm <= hlo .or. hm >= hhi) exit
          call rk4_rho(co, x, y, s, tau, hm, xm, ym, sm)
          if (in_cell(xm, ym)) then
             hlo = hm
             xlo = xm
             ylo = ym
             slo = sm
             if (side /= 1) same = 0
             side = 1
          else
             hhi = hm
             xhi = xm
             yhi = ym
             shi = sm
             if (side /= 2) same = 0
             side = 2
          end if
          same = same + 1
       end do
       if (try > max_try) fail = .true.
       x = min(1.0_real_kind, max(0.0_real_kind, xhi))
       y = min(1.0_real_kind, max(0.0_real_kind, yhi))
       s = min(1.0_real_kind, max(0.0_real_kind, shi))
       tau = min(1.0_real_kind, tau + hhi)
       return
    end do
    fail = .true.
    tau = 1
  end subroutine path_packed


  subroutine rk4_rho(co, x, y, s, tau, h, x1, y1, s1)
    ! one Runge-Kutta step of length h (fraction of the dynamics step) with rho_vel

    real (kind=real_kind), intent(in)  :: co(ncoef), x, y, s, tau, h
    real (kind=real_kind), intent(out) :: x1, y1, s1

    real (kind=real_kind) :: u(4), v(4), w(4)

    call rho_vel(co, x, y, s, tau, u(1), v(1), w(1))
    call rho_vel(co, x + h/2*u(1), y + h/2*v(1), s + h/2*w(1), tau + h/2, u(2), v(2), w(2))
    call rho_vel(co, x + h/2*u(2), y + h/2*v(2), s + h/2*w(2), tau + h/2, u(3), v(3), w(3))
    call rho_vel(co, x + h*u(3), y + h*v(3), s + h*w(3), tau + h, u(4), v(4), w(4))
    x1 = x + h/6*(u(1) + 2*u(2) + 2*u(3) + u(4))
    y1 = y + h/6*(v(1) + 2*v(2) + 2*v(3) + v(4))
    s1 = s + h/6*(w(1) + 2*w(2) + 2*w(3) + w(4))
  end subroutine rk4_rho


  pure subroutine rho_vel(co, x, y, s, tau, u, v, w)
    ! velocity of cell_path_rho at (x,y,s) and tau: mass flux over density

    real (kind=real_kind), intent(in)  :: co(ncoef), x, y, s, tau
    real (kind=real_kind), intent(out) :: u, v, w

    real (kind=real_kind), parameter :: twelfth = 1.0_real_kind/12
    real (kind=real_kind) :: r, q, q2, a, b

    r = 1/(co(1) + co(2)*x + co(3)*y + tau*(co(4) + co(5)*x + co(6)*y))
    q = s - 0.5_real_kind
    q2 = q*q - twelfth
    a = 2*y - 1
    b = 2*x - 1
    u = ((1 - x)*(co(7) + a*co(8) + q*co(9) + q2*co(10)) &
         + x*(co(11) + a*co(12) + q*co(13) + q2*co(14) + (x - 1)*co(15)))*r
    v = ((1 - y)*(co(16) + b*co(17) + q*co(18) + q2*co(19)) &
         + y*(co(20) + b*co(21) + q*co(22) + q2*co(23) + (y - 1)*co(24)))*r
    w = -s*(1 - s)*(co(25) + q*co(26))*r
  end subroutine rho_vel


  subroutine face_shear(n, f, h, limit, g)
    ! For one cell face and the n layers of the column: f is the mass that crosses the
    ! face in each layer and h the thickness of the layer on the face (any unit). f/h is
    ! then the displacement of the air through the face. It is taken to vary linearly
    ! across layer k with the slope between the middles of the layers k-1 and k+1 (of
    ! the layer itself and its one neighbour at the top and at the bottom), and g is the
    ! mass that crosses per unit of s at the bottom of the layer minus that at its top.
    ! With limit the difference of f/h across the layer is at most twice its difference
    ! to the layer above and to the layer below, and zero where these two have opposite
    ! signs (the monotonized central limiter): the displacement at the top and at the
    ! bottom of the layer then lies between those of the layer and of its neighbour.

    integer,               intent(in)  :: n
    real (kind=real_kind), intent(in)  :: f(n), h(n)
    logical,               intent(in)  :: limit
    real (kind=real_kind), intent(out) :: g(n)

    real (kind=real_kind) :: d, dc
    integer :: k, ka, kb

    do k = 1, n
       ka = max(k - 1, 1)
       kb = min(k + 1, n)
       ! thickness between the middles of the layers ka and kb
       d = (h(ka) + h(kb))/2
       if (ka < k .and. kb > k) d = d + h(k)
       dc = h(k)*(f(kb)/h(kb) - f(ka)/h(ka))/d
       if (limit .and. ka < k .and. kb > k) &
            dc = limited(dc, f(k)/h(k) - f(ka)/h(ka), f(kb)/h(kb) - f(k)/h(k))
       g(k) = h(k)*dc
    end do
  end subroutine face_shear


  subroutine face_parabola(n, f, h, g, q)
    ! As face_shear, with a parabola across each layer: the mass that crosses the face per
    ! unit of s at the place s is f + (s - 1/2) g + ((s - 1/2)^2 - 1/12) q, and its mean over
    ! the layer is f. The parabola is that of the displacement f/h with the values at the top
    ! and the bottom of the layer. At an interface between layers this value is the derivative
    ! of the polynomial of degree four through the cumulative f at five interfaces (the two
    ! above and below, and at the ends of the column the nearest ones), limited to the range
    ! between the two layers. It is the same for both layers, so the velocity is continuous.
    ! At the top and the bottom of the column the value is limited so that the difference to
    ! the layer is of the sign of the difference across the other half of the layer and at
    ! most twice as large.

    integer,               intent(in)  :: n
    real (kind=real_kind), intent(in)  :: f(n), h(n)
    real (kind=real_kind), intent(out) :: g(n), q(n)

    real (kind=real_kind) :: z(0:n), d(n), e(0:n), dx(5), cf(5), a, b, t
    integer :: i, j, k, m, first

    if (n < 4) then
       call face_shear(n, f, h, .false., g)
       q = 0
       return
    end if
    z(0) = 0
    do k = 1, n
       z(k) = z(k-1) + h(k)
       d(k) = f(k)/h(k)
    end do
    do i = 0, n
       first = min(max(i - 2, 0), n - 4)
       ! distance of the five interfaces from i, and the mass that crosses between
       do j = 1, 5
          k = first + j - 1
          dx(j) = z(k) - z(i)
          cf(j) = 0
          if (k > i) cf(j) = sum(f(i+1:k))
          if (k < i) cf(j) = -sum(f(k+1:i))
       end do
       e(i) = 0
       do j = 1, 5
          if (first + j - 1 == i) cycle
          t = cf(j)/dx(j)
          do m = 1, 5
             if (m == j .or. first + m - 1 == i) cycle
             t = t*dx(m)/(dx(m) - dx(j))
          end do
          e(i) = e(i) + t
       end do
    end do
    do i = 1, n - 1
       e(i) = min(max(e(i), min(d(i), d(i+1))), max(d(i), d(i+1)))
    end do
    a = d(1) - e(1)
    b = e(0) - d(1)
    e(0) = d(1) + merge(sign(min(abs(b), 2*abs(a)), a), 0.0_real_kind, a*b > 0)
    a = d(n) - e(n-1)
    b = e(n) - d(n)
    e(n) = d(n) + merge(sign(min(abs(b), 2*abs(a)), a), 0.0_real_kind, a*b > 0)
    do k = 1, n
       g(k) = h(k)*(e(k) - e(k-1))
       q(k) = 3*h(k)*(e(k) + e(k-1) - 2*d(k))
    end do
  end subroutine face_parabola


  elemental function limited(dc, da, db) result(d)
    ! the central difference dc across a layer, limited by twice the differences da and
    ! db to the layers above and below; zero where da and db have opposite signs

    real (kind=real_kind), intent(in) :: dc, da, db
    real (kind=real_kind) :: d

    if (da*db <= 0) then
       d = 0
    else
       d = sign(min(abs(dc), 2*abs(da), 2*abs(db)), dc)
    end if
  end function limited


  subroutine rk4_flux(f, c, x, y, h, x1, y1)
    ! one Runge-Kutta step of length h (stretched time) in the mass flux flux_vel(f, c)

    real (kind=real_kind), intent(in)  :: f(4), c(4), x, y, h
    real (kind=real_kind), intent(out) :: x1, y1

    real (kind=real_kind) :: u(4), v(4)

    call flux_vel(f, c, x, y, u(1), v(1))
    call flux_vel(f, c, x + h/2*u(1), y + h/2*v(1), u(2), v(2))
    call flux_vel(f, c, x + h/2*u(2), y + h/2*v(2), u(3), v(3))
    call flux_vel(f, c, x + h*u(3), y + h*v(3), u(4), v(4))
    x1 = x + h/6*(u(1) + 2*u(2) + 2*u(3) + u(4))
    y1 = y + h/6*(v(1) + 2*v(2) + 2*v(3) + v(4))
  end subroutine rk4_flux


  subroutine flux_vel(f, c, x, y, u, v)
    ! Mass flux at (x,y) in the unit cell: f are the masses that enter through the faces
    ! and c the coefficients of the stream function of move_one_o2, both in the order
    ! south, east, north, west.

    real (kind=real_kind), intent(in)  :: f(4), c(4), x, y
    real (kind=real_kind), intent(out) :: u, v

    u = f(4)*(1 - x) - f(2)*x + ((1 - x)*c(4) + x*c(2))*(2*y - 1) + (c(3) - c(1))*(x*x - x)
    v = f(1)*(1 - y) - f(3)*y - (c(2) - c(4))*(y*y - y) - ((1 - y)*c(1) + y*c(3))*(2*x - 1)
  end subroutine flux_vel
  ! <<< cell path


  subroutine cross_face(face, ie, i, j, x, y, dest)
    ! Take a particle that is on a face of its cell (1 south, 2 east, 3 north, 4 west) into
    ! the cell on the other side. dest becomes the task that owns the new element if it is
    ! another one.

    integer,               intent(in)    :: face
    integer,               intent(inout) :: ie, i, j, dest
    real (kind=real_kind), intent(inout) :: x, y

    real (kind=real_kind) :: t
    integer :: e, idx

    e = 0
    select case (face)
    case (1)
       if (j > 1) then
          j = j - 1
          y = 1
       else
          e = 1
       end if
       idx = i
       t = x
    case (2)
       if (i < pmc_nc) then
          i = i + 1
          x = 0
       else
          e = 2
       end if
       idx = j
       t = y
    case (3)
       if (j < pmc_nc) then
          j = j + 1
          y = 0
       else
          e = 3
       end if
       idx = i
       t = x
    case (4)
       if (i > 1) then
          i = i - 1
          x = 1
       else
          e = 4
       end if
       idx = j
       t = y
    end select
    if (e == 0) return

    ! into the neighbouring element: idx and t are the cell and the position along the
    ! shared edge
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
  end subroutine cross_face


  subroutine move_one_interp(p, dest)
    ! As move_one, for pmc_transport = 2: midpoint steps in the reference coordinates
    ! (xi, eta) of the element with the displacement field disp, cut at the element edge.
    !
    ! The interpolated winds of two elements can both point to their common edge. A
    ! particle that has crossed an edge in this step and would leave its new element at
    ! once stays on the edge and moves along it for the rest of the step (counted with the
    ! stuck particles).

    integer, intent(in)  :: p
    integer, intent(out) :: dest

    real (kind=real_kind) :: xi, eta, rem, u(2), x1, y1, th, a, s
    real (kind=real_kind), parameter :: th_min = 1e-12_real_kind
    integer :: ie, k, it, e
    logical :: crossed

    dest = -1
    if (force_stop) then
       p_tau(p) = 1
       nstuck = nstuck + 1
       return
    end if
    ie = p_ie(p)
    k = p_k(p)
    xi = -1 + 2*((p_i(p) - 1) + p_x(p))/pmc_nc
    eta = -1 + 2*((p_j(p) - 1) + p_y(p))/pmc_nc
    s = p_s(p)
    rem = 1 - p_tau(p)     ! fraction of the step still to do
    crossed = p_tau(p) > 0 ! under way: it has come here across an edge in this step

    do it = 1, max_cross
       u = interp_disp(xi, eta, k, s, ie)
       u = interp_disp(xi + rem*u(1)/2, eta + rem*u(2)/2, k, s, ie)
       x1 = xi + rem*u(1)
       y1 = eta + rem*u(2)
       if (abs(x1) <= 1 .and. abs(y1) <= 1) then
          if (pmc_vorder >= 2) call shift_s((xi + x1)/2, (eta + y1)/2, k, ie, 1 - rem, rem, s)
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
       if (th <= th_min .and. crossed) then
          ! pushed back to the edge it has just crossed: move along the edge
          if (e == 2 .or. e == 4) then
             eta = min(1.0_real_kind, max(-1.0_real_kind, y1))
          else
             xi = min(1.0_real_kind, max(-1.0_real_kind, x1))
          end if
          if (pmc_vorder >= 2) call shift_s(xi, eta, k, ie, 1 - rem, rem, s)
          rem = 0
          nstuck = nstuck + 1
          exit
       end if
       if (pmc_vorder >= 2) call shift_s(xi + th*(x1 - xi)/2, eta + th*(y1 - eta)/2, k, ie, &
            1 - rem, rem*th, s)
       xi = min(1.0_real_kind, max(-1.0_real_kind, xi + th*(x1 - xi)))
       eta = min(1.0_real_kind, max(-1.0_real_kind, eta + th*(y1 - eta)))
       rem = rem*(1 - th)
       ! a particle that crosses at the very start of the step is marked as under way
       if (th <= th_min) rem = rem*(1 - 1e-9_real_kind)
       crossed = .true.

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
    p_s(p) = s
    p_tau(p) = 1 - rem
  end subroutine move_one_interp


  subroutine shift_s(xi, eta, k, ie, tau, dtau, s)
    ! pmc_vorder = 2, for a particle that is moved by the interpolated wind: the motion
    ! across the layer of cell_path_rho during the part dtau of the step that starts at
    ! tau, with the shear and the air mass of the cell that holds (xi, eta)

    real (kind=real_kind), intent(in)    :: xi, eta, tau, dtau
    integer,               intent(in)    :: k, ie
    real (kind=real_kind), intent(inout) :: s

    real (kind=real_kind) :: m, z, g, q, sm
    integer :: i, j

    i = min(pmc_nc, max(1, int((xi + 1)/2*pmc_nc) + 1))
    j = min(pmc_nc, max(1, int((eta + 1)/2*pmc_nc) + 1))
    m = smf_mass0(i,j,k,ie) + (tau + dtau/2)*sum(smf_flux(i,j,:,k,ie))
    ! ds/dtau = -a s (1 - s) keeps s/(1 - s) exp(a tau)
    g = sum(shear(i,j,:,k,ie))/2
    if (pmc_vorder == 4) then
       ! a = g + q (s - 1/2), with s in the middle of this part of the step
       q = sum(curv(i,j,:,k,ie))/3
       z = exp(-(g + q*(s - 0.5_real_kind))/m*dtau/2)
       sm = s*z/(1 - s + s*z)
       g = g + q*(sm - 0.5_real_kind)
    end if
    z = exp(-g/m*dtau)
    s = s*z/(1 - s + s*z)
  end subroutine shift_s


  function interp_disp(xi, eta, k, s, ie) result(u)
    ! disp at a point of the element, by Lagrange interpolation from the GLL nodes; with
    ! pmc_vorder = 2 it varies linearly across the layer, and s is the place in the layer

    real (kind=real_kind), intent(in) :: xi, eta, s
    integer,               intent(in) :: k, ie
    real (kind=real_kind) :: u(2)

    real (kind=real_kind) :: lx(np), ly(np), q
    integer :: a, b

    call lagrange(xi, lx)
    call lagrange(eta, ly)
    u = 0
    if (pmc_vorder == 4) then
       q = s - 0.5_real_kind
       do b = 1, np
          do a = 1, np
             u = u + lx(a)*ly(b)*(disp(a,b,:,k,ie) + q*dslp(a,b,:,k,ie) &
                  + (q*q - 1.0_real_kind/12)*dcur(a,b,:,k,ie))
          end do
       end do
    else if (pmc_vorder >= 2) then
       q = s - 0.5_real_kind
       do b = 1, np
          do a = 1, np
             u(1) = u(1) + lx(a)*ly(b)*(disp(a,b,1,k,ie) + q*dslp(a,b,1,k,ie))
             u(2) = u(2) + lx(a)*ly(b)*(disp(a,b,2,k,ie) + q*dslp(a,b,2,k,ie))
          end do
       end do
    else
       do b = 1, np
          do a = 1, np
             u(1) = u(1) + lx(a)*ly(b)*disp(a,b,1,k,ie)
             u(2) = u(2) + lx(a)*ly(b)*disp(a,b,2,k,ie)
          end do
       end do
    end if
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
    p_r0(:,to) = p_r0(:,from)
    p_c0(to) = p_c0(from)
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
         p_tau(p), p_id(p), p_r0(1,p), p_r0(2,p), p_r0(3,p), p_c0(p) /)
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
          p_r0(:,npart) = rbuf(10:12,m)
          p_c0(npart) = rbuf(13,m)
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


  subroutine pair_statistics(hybrid)
    ! pmc_transport = 3: how far apart the two particles of each pair are, on the sphere
    ! and in the vertical (in layers)

    type (hybrid_t),  intent(in) :: hybrid

    real (kind=real_kind), allocatable :: loc(:,:,:), glob(:,:,:)
    real (kind=real_kind) :: r(3), d, dk, s1, s2, dmax, sk
    integer :: npair, p, g, m, ierr, nsame

    npair = nelem*nlev*npts
    ! (x, y, z on the unit sphere and layer plus fraction; flux or wind; pair)
    allocate(loc(4,2,npair), glob(4,2,npair))
    loc = 0
    do p = 1, npart
       call position(p, r)
       g = nint(abs(p_id(p)))
       m = merge(1, 2, p_id(p) > 0)
       loc(1:3,m,g) = r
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
    ! largest. A second line gives chi2 for the upper and the lower half of every cell
    ! and layer (s below and above 1/2), each with half of the cell's mass: it is 1 if the
    ! particles are uniformly distributed across the layers.

    type (hybrid_t),       intent(in) :: hybrid
    real (kind=real_kind), intent(in) :: mass(:,:,:,:)

    integer, allocatable :: cnt(:,:,:,:), cup(:,:,:,:)
    real (kind=real_kind) :: loc(9+3*nlev), glob(9+3*nlev), lam, n, chi2(7), bias
    real (kind=real_kind) :: hloc(3), hglob(3)
    integer :: p, ie, k, ierr, imax(3), gmax(3), kmax

    allocate(cnt(pmc_nc,pmc_nc,nlev,nelemd), cup(pmc_nc,pmc_nc,nlev,nelemd))
    cnt = 0
    cup = 0
    hloc = 0
    do p = 1, npart
       cnt(p_i(p),p_j(p),p_k(p),p_ie(p)) = cnt(p_i(p),p_j(p),p_k(p),p_ie(p)) + 1
       if (p_s(p) < 0.5_real_kind) &
            cup(p_i(p),p_j(p),p_k(p),p_ie(p)) = cup(p_i(p),p_j(p),p_k(p),p_ie(p)) + 1
       hloc(3) = hloc(3) + p_s(p)
    end do
    ! hloc: sum of (n-lam)^2/lam over the halves, particles in the upper halves, sum of s
    do ie = 1, nelemd
       hloc(1) = hloc(1) + sum(((cup(:,:,:,ie) - cnum*mass(:,:,:,ie)/2)**2 &
            + (cnt(:,:,:,ie) - cup(:,:,:,ie) - cnum*mass(:,:,:,ie)/2)**2) &
            /(cnum*mass(:,:,:,ie)/2))
    end do
    hloc(2) = sum(cup)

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
    deallocate(cnt, cup)

    call MPI_Allreduce(loc, glob, size(loc), MPIreal_t, MPI_SUM, hybrid%par%comm, ierr)
    call MPI_Allreduce(hloc, hglob, size(hloc), MPIreal_t, MPI_SUM, hybrid%par%comm, ierr)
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
       ! by layer: the number over its expectation, and chi2 by cell
       write(iulog,'(a,i7,500f8.4)') 'pmc layer ratio:', nstep, &
            glob(10:9+nlev)/glob(10+nlev:9+2*nlev)
       write(iulog,'(a,i7,500f8.4)') 'pmc layer chi2: ', nstep, &
            glob(10+2*nlev:9+3*nlev)/(glob(5)/nlev)
       write(iulog,'(a,i7,f9.4,2f10.6)') 'pmc half: step, chi2 by the upper and lower'// &
            ' halves of the cells and layers, fraction of the particles in the upper'// &
            ' halves, mean place in the layer:', nstep, hglob(1)/(2*glob(5)), &
            hglob(2)/glob(9), hglob(3)/glob(9)
    end if
  end subroutine statistics


  subroutine return_statistics(hybrid)
    ! How far every particle is from where it started: the distance on the sphere (km)
    ! and the difference of the air mass above it per unit area (hPa). Particles moved by
    ! the fluxes and by the interpolated wind are counted apart.

    type (hybrid_t), intent(in) :: hybrid

    integer, parameter :: nbin = 500     ! of log10(distance in km), from -5 to 5
    real (kind=real_kind) :: loc(6+nbin,2), glob(6+nbin,2), lmax(2,2), gmax(2,2)
    real (kind=real_kind) :: r(3), d, dp, q(2), acc
    integer :: p, m, b, ierr, iq
    character(len=6) :: how(2) = (/ 'fluxes', 'wind  ' /)

    loc = 0
    lmax = 0
    do p = 1, npart
       if (p_c0(p) > pmc_ret_cmax) cycle
       if (pmc_transport == 2 .or. (pmc_transport == 3 .and. p_id(p) < 0)) then
          m = 2
       else
          m = 1
       end if
       call position(p, r)
       d = 2*asin(min(1.0_real_kind, sqrt(sum((r - p_r0(:,p))**2))/2))*rearth/1000
       dp = (depth(p) - p_c0(p))/100
       loc(1,m) = loc(1,m) + 1
       loc(2,m) = loc(2,m) + d
       loc(3,m) = loc(3,m) + d*d
       loc(4,m) = loc(4,m) + abs(dp)
       loc(5,m) = loc(5,m) + dp*dp
       loc(6,m) = loc(6,m) + dp
       lmax(1,m) = max(lmax(1,m), d)
       lmax(2,m) = max(lmax(2,m), abs(dp))
       b = int((log10(max(d, 1e-5_real_kind)) + 5)*(nbin/10)) + 1
       b = min(nbin, max(1, b))
       loc(6+b,m) = loc(6+b,m) + 1
    end do
    call MPI_Allreduce(loc, glob, size(loc), MPIreal_t, MPI_SUM, hybrid%par%comm, ierr)
    call MPI_Allreduce(lmax, gmax, size(lmax), MPIreal_t, MPI_MAX, hybrid%par%comm, ierr)

    if (hybrid%masterthread) then
       do m = 1, 2
          if (glob(1,m) <= 0) cycle
          ! median and 95th percentile of the distance from the histogram
          q = 0
          acc = 0
          iq = 1
          do b = 1, nbin
             acc = acc + glob(6+b,m)
             do while (iq <= 2)
                if (acc < merge(0.5_real_kind, 0.95_real_kind, iq == 1)*glob(1,m)) exit
                q(iq) = 10.0_real_kind**(-5 + (b - 0.5_real_kind)*10/nbin)
                iq = iq + 1
             end do
          end do
          write(iulog,'(a,a,a,i7,f14.0,5es11.3,4es11.3)') 'pmc return: ', how(m), &
               ' step, particles, distance from the start (km) mean, rms, median, 95%,'// &
               ' max, pressure difference (hPa) mean abs, rms, max abs, mean:', nstep, &
               glob(1,m), glob(2,m)/glob(1,m), sqrt(glob(3,m)/glob(1,m)), q, gmax(1,m), &
               glob(4,m)/glob(1,m), sqrt(glob(5,m)/glob(1,m)), gmax(2,m), &
               glob(6,m)/glob(1,m)
       end do
    end if
  end subroutine return_statistics


#if !defined(CAM) && !defined(SCREAM)
  subroutine exact_statistics(elem, hybrid, time)
    ! In the prescribed flows of the transport tests 3a to 3f the air that started at a point is
    ! at a known place at every time (test1_conv_exact_path). Printed here:
    !
    ! pmc exact: for a sample of the particles, the distance on the sphere (km) and in
    !   pressure (hPa) between the particle and the place where the air of its starting
    !   point is now. Particles that started below pmc_ret_cmax only, as for pmc return.
    !
    ! pmc groups, pmc places: the same distance for the sample in 10 groups of equal
    !   ranges of the starting pressure, from the model top to pmc_ret_cmax below it, and
    !   in 10 groups of the place s of the particle in its layer now. For each group the
    !   number of particles, the mean and the largest distance.
    !
    ! pmc tracer: every particle carries the initial values of the four tracers of the
    !   test at its starting point. Their error is the difference from the exact solution
    !   at the place and time of the particle. For the sample of all particles: the l2
    !   norm of the error over that of the exact values, and the largest error over the
    !   largest exact value, as test1_conv_print_results gives them for the tracers of
    !   the model. The layers have equal weights, as there.
    !
    ! pmc cells: when the flow has returned, for all particles (not for the pairs), with
    !   S the sum of the carried values in a cell and layer, E the sum of the exact
    !   values, N the number of particles and L its expectation: the same norms of the
    !   error (S - E)/N of the mean mixing ratio of the cell, the l2 norm of the error
    !   S/L - E/N of the tracer mass per unit air mass, which has the sampling noise of
    !   the number, and of E/L - E/N, which has the sampling noise alone.
    !
    ! Particles moved by the fluxes and by the interpolated wind are counted apart.

    type (element_t),      intent(in) :: elem(:)
    type (hybrid_t),       intent(in) :: hybrid
    real (kind=real_kind), intent(in) :: time

    integer, parameter :: nq = 4, nbin = 500, nsample = 300000
    real (kind=real_kind), allocatable :: fs(:,:,:,:,:), fe(:,:,:,:,:)
    integer, allocatable :: fn(:,:,:,:)
    logical :: fields
    real (kind=real_kind) :: loc(7+nbin,2), glob(7+nbin,2), lmax(3,2), gmax(3,2)
    real (kind=real_kind) :: tloc(2*nq+1,2), tglob(2*nq+1,2), tlmax(2*nq,2), tgmax(2*nq,2)
    real (kind=real_kind) :: cloc(4*nq+1), cglob(4*nq+1), clmax(2*nq), cgmax(2*nq)
    real (kind=real_kind), allocatable :: csum(:,:,:,:,:), esum(:,:,:,:,:)
    integer, allocatable :: cnt(:,:,:,:)
    real (kind=real_kind) :: r(3), rx(3), px, pnow, above, d, d0, dp, qc(nq), qe(nq), w, lam
    real (kind=real_kind) :: total, period, q(2), acc, em(nq), ec(nq), en(nq), ex(nq)
    integer, parameter :: ng = 10
    real (kind=real_kind) :: bsum(2,ng,2,2), bglob(2,ng,2,2), bmax(ng,2,2), bgmax(ng,2,2)
    integer :: p, m, b, ierr, iq, stride, ie, i, j, k
    logical :: returned, cells
    character(len=6) :: how(2) = (/ 'fluxes', 'wind  ' /)

    period = test1_conv_period(test_case)
    returned = abs(time/period - nint(time/period)) < 1.0e-6_real_kind .and. &
         nint(time/period) >= 1
    ! (not for the tracers near the surface, for which the exact values of all particles would
    ! need their paths)
    cells = returned .and. pmc_transport /= 3 .and. pmc_low_tracers == 0
    ! all particles by cell and layer for the maps of pmc_field_out
    fields = pmc_field_out == 1 .and. pmc_transport /= 3
    if (fields) then
       allocate(fs(nq,pmc_nc,pmc_nc,nlev,nelemd), fe(nq,pmc_nc,pmc_nc,nlev,nelemd), &
            fn(pmc_nc,pmc_nc,nlev,nelemd))
       fs = 0
       fe = 0
       fn = 0
    end if
    if (pmc_transport == 3) then
       total = real(nelem, real_kind)*nlev*npts
    else
       total = pmc_npart*real(nelem, real_kind)*pmc_nc*pmc_nc*nlev
    end if
    stride = max(1, nint(total/nsample))
    if (cells) then
       allocate(csum(nq,pmc_nc,pmc_nc,nlev,nelemd), esum(nq,pmc_nc,pmc_nc,nlev,nelemd), &
            cnt(pmc_nc,pmc_nc,nlev,nelemd))
       csum = 0
       esum = 0
       cnt = 0
    end if

    loc = 0
    lmax = 0
    tloc = 0
    tlmax = 0
    bsum = 0
    bmax = 0
    do p = 1, npart
       if (.not. (cells .or. fields) .and. &
            mod(nint(mod(abs(p_id(p)), 1.0e9_real_kind)), stride) /= 0) cycle
       if (pmc_transport == 2 .or. (pmc_transport == 3 .and. p_id(p) < 0)) then
          m = 2
       else
          m = 1
       end if
       ie = p_ie(p)
       i = p_i(p)
       j = p_j(p)
       k = p_k(p)
       call position(p, r)
       pnow = ptop + depth(p)
       ! the values that the particle carries, and the exact ones where it is now
       call test1_conv_exact_tracers(test_case, 0.0_real_kind, p_r0(:,p), ptop + p_c0(p), qc)
       if (returned .and. pmc_low_tracers == 0) then
          call test1_conv_exact_tracers(test_case, 0.0_real_kind, r, pnow, qe)
       else
          call test1_conv_exact_tracers(test_case, time, r, pnow, qe)
       end if
       if (fields) then
          fs(:,i,j,k,ie) = fs(:,i,j,k,ie) + qc
          fe(:,i,j,k,ie) = fe(:,i,j,k,ie) + qe
          fn(i,j,k,ie) = fn(i,j,k,ie) + 1
       end if
       if (cells) then
          csum(:,i,j,k,ie) = csum(:,i,j,k,ie) + qc
          esum(:,i,j,k,ie) = esum(:,i,j,k,ie) + qe
          cnt(i,j,k,ie) = cnt(i,j,k,ie) + 1
       end if
       if ((cells .or. fields) .and. &
            mod(nint(mod(abs(p_id(p)), 1.0e9_real_kind)), stride) /= 0) cycle
       ! equal weights of the layers: the number in a layer is as its air mass
       w = 1
       if (pmc_transport /= 3) w = area(i,j,ie)/mass_end(i,j,k,ie)*(1.0e5_real_kind/nlev)
       tloc(1:nq,m) = tloc(1:nq,m) + w*(qc - qe)**2
       tloc(nq+1:2*nq,m) = tloc(nq+1:2*nq,m) + w*qe**2
       tloc(2*nq+1,m) = tloc(2*nq+1,m) + 1
       tlmax(1:nq,m) = max(tlmax(1:nq,m), abs(qc - qe))
       tlmax(nq+1:2*nq,m) = max(tlmax(nq+1:2*nq,m), abs(qe))

       if (p_c0(p) > pmc_ret_cmax) cycle
       ! where the air of the starting point is now
       rx = p_r0(:,p)
       px = ptop + p_c0(p)
       call test1_conv_exact_path(test_case, 0.0_real_kind, time, rx, px)
       d = 2*asin(min(1.0_real_kind, sqrt(sum((r - rx)**2))/2))*rearth/1000
       dp = (pnow - px)/100
       ! the distance of that place from the starting point: when the flow has returned
       ! this is the error of the exact path itself
       d0 = 2*asin(min(1.0_real_kind, sqrt(sum((rx - p_r0(:,p))**2))/2))*rearth/1000
       loc(1,m) = loc(1,m) + 1
       loc(2,m) = loc(2,m) + d
       loc(3,m) = loc(3,m) + d*d
       loc(4,m) = loc(4,m) + abs(dp)
       loc(5,m) = loc(5,m) + dp*dp
       loc(6,m) = loc(6,m) + dp
       loc(7,m) = loc(7,m) + d0
       lmax(1,m) = max(lmax(1,m), d)
       lmax(2,m) = max(lmax(2,m), abs(dp))
       lmax(3,m) = max(lmax(3,m), d0)
       b = int((log10(max(d, 1e-5_real_kind)) + 5)*(nbin/10)) + 1
       b = min(nbin, max(1, b))
       loc(7+b,m) = loc(7+b,m) + 1
       ! in ng groups of the starting pressure (up to pmc_ret_cmax below the model top),
       ! and of the place in the layer now
       b = min(ng, int(ng*p_c0(p)/pmc_ret_cmax) + 1)
       bsum(1,b,1,m) = bsum(1,b,1,m) + 1
       bsum(2,b,1,m) = bsum(2,b,1,m) + d
       bmax(b,1,m) = max(bmax(b,1,m), d)
       b = min(ng, int(ng*p_s(p)) + 1)
       bsum(1,b,2,m) = bsum(1,b,2,m) + 1
       bsum(2,b,2,m) = bsum(2,b,2,m) + d
       bmax(b,2,m) = max(bmax(b,2,m), d)
    end do
    call MPI_Allreduce(bsum, bglob, size(bsum), MPIreal_t, MPI_SUM, hybrid%par%comm, ierr)
    call MPI_Allreduce(bmax, bgmax, size(bmax), MPIreal_t, MPI_MAX, hybrid%par%comm, ierr)
    call MPI_Allreduce(loc, glob, size(loc), MPIreal_t, MPI_SUM, hybrid%par%comm, ierr)
    call MPI_Allreduce(lmax, gmax, size(lmax), MPIreal_t, MPI_MAX, hybrid%par%comm, ierr)
    call MPI_Allreduce(tloc, tglob, size(tloc), MPIreal_t, MPI_SUM, hybrid%par%comm, ierr)
    call MPI_Allreduce(tlmax, tgmax, size(tlmax), MPIreal_t, MPI_MAX, hybrid%par%comm, ierr)

    if (cells) then
       ! cloc: for each tracer the sums of the squares of (S-E)/N, S/L-E/N, E/L-E/N and
       ! E/N with the areas of the cells as weights, then the number of cells
       cloc = 0
       clmax = 0
       do ie = 1, nelemd
          do k = 1, nlev
             do j = 1, pmc_nc
                do i = 1, pmc_nc
                   if (cnt(i,j,k,ie) == 0) cycle
                   lam = cnum*mass_end(i,j,k,ie)
                   ex = esum(:,i,j,k,ie)/cnt(i,j,k,ie)
                   em = (csum(:,i,j,k,ie) - esum(:,i,j,k,ie))/cnt(i,j,k,ie)
                   ec = csum(:,i,j,k,ie)/lam - ex
                   en = esum(:,i,j,k,ie)/lam - ex
                   w = area(i,j,ie)
                   cloc(1:nq) = cloc(1:nq) + w*em**2
                   cloc(nq+1:2*nq) = cloc(nq+1:2*nq) + w*ec**2
                   cloc(2*nq+1:3*nq) = cloc(2*nq+1:3*nq) + w*en**2
                   cloc(3*nq+1:4*nq) = cloc(3*nq+1:4*nq) + w*ex**2
                   cloc(4*nq+1) = cloc(4*nq+1) + 1
                   clmax(1:nq) = max(clmax(1:nq), abs(em))
                   clmax(nq+1:2*nq) = max(clmax(nq+1:2*nq), abs(ex))
                end do
             end do
          end do
       end do
       call MPI_Allreduce(cloc, cglob, size(cloc), MPIreal_t, MPI_SUM, hybrid%par%comm, ierr)
       call MPI_Allreduce(clmax, cgmax, size(clmax), MPIreal_t, MPI_MAX, hybrid%par%comm, ierr)
       deallocate(csum, esum, cnt)
    end if

    if (hybrid%masterthread) then
       do m = 1, 2
          if (tglob(2*nq+1,m) <= 0) cycle
          if (glob(1,m) > 0) then
             ! median and 95th percentile of the distance from the histogram
             q = 0
             acc = 0
             iq = 1
             do b = 1, nbin
                acc = acc + glob(7+b,m)
                do while (iq <= 2)
                   if (acc < merge(0.5_real_kind, 0.95_real_kind, iq == 1)*glob(1,m)) exit
                   q(iq) = 10.0_real_kind**(-5 + (b - 0.5_real_kind)*10/nbin)
                   iq = iq + 1
                end do
             end do
             write(iulog,'(a,a,a,i7,f9.4,f14.0,5es11.3,4es11.3,2es11.3)') 'pmc exact: ', &
                  how(m), ' step, days, particles, distance from the exact path (km) mean,'// &
                  ' rms, median, 95%, max, pressure difference (hPa) mean abs, rms, max abs,'// &
                  ' mean, exact path from its start (km) mean, max:', nstep, time/86400, &
                  glob(1,m), glob(2,m)/glob(1,m), sqrt(glob(3,m)/glob(1,m)), q, gmax(1,m), &
                  glob(4,m)/glob(1,m), sqrt(glob(5,m)/glob(1,m)), gmax(2,m), &
                  glob(6,m)/glob(1,m), glob(7,m)/glob(1,m), gmax(3,m)
             ! the same distance by the starting pressure and by the place in the layer
             write(iulog,'(a,a,a,i7,f9.4,10(f8.0,2f9.2))') 'pmc groups: ', how(m), &
                  ' step, days, in 10 groups of the starting pressure from the top the'// &
                  ' number, the mean and the largest distance from the exact path (km):', &
                  nstep, time/86400, (bglob(1,b,1,m), bglob(2,b,1,m)/max(bglob(1,b,1,m), &
                  1.0_real_kind), bgmax(b,1,m), b = 1, ng)
             write(iulog,'(a,a,a,i7,f9.4,10(f8.0,2f9.2))') 'pmc places: ', how(m), &
                  ' step, days, in 10 groups of the place in the layer from its top the'// &
                  ' number, the mean and the largest distance from the exact path (km):', &
                  nstep, time/86400, (bglob(1,b,2,m), bglob(2,b,2,m)/max(bglob(1,b,2,m), &
                  1.0_real_kind), bgmax(b,2,m), b = 1, ng)
          end if
          write(iulog,'(a,a,a,i7,f9.4,f14.0,8es11.3)') 'pmc tracer: ', how(m), &
               ' step, days, particles, for each of the 4 tracers the l2 and the linf norm'// &
               ' of the error of the carried values:', nstep, time/86400, tglob(2*nq+1,m), &
               (sqrt(tglob(iq,m)/tglob(nq+iq,m)), tgmax(iq,m)/tgmax(nq+iq,m), iq = 1, nq)
       end do
       if (cells) then
          m = merge(2, 1, pmc_transport == 2)
          write(iulog,'(a,a,a,i7,f9.4,f14.0,16es11.3)') 'pmc cells: ', how(m), &
               ' step, days, cells with particles, for each of the 4 tracers the l2 and'// &
               ' the linf norm of the error of the cell mean, the l2 norm of the error of'// &
               ' the mass per unit air mass, and of the sampling noise alone:', nstep, &
               time/86400, cglob(4*nq+1), (sqrt(cglob(iq)/cglob(3*nq+iq)), &
               cgmax(iq)/cgmax(nq+iq), sqrt(cglob(nq+iq)/cglob(3*nq+iq)), &
               sqrt(cglob(2*nq+iq)/cglob(3*nq+iq)), iq = 1, nq)
       end if
    end if
    if (fields) then
       call write_tracer_cells(elem, fs, fe, fn)
       deallocate(fs, fe, fn)
    end if
  end subroutine exact_statistics


  subroutine write_tracer_cells(elem, fs, fe, fn)
    ! pmc_field_out = 1: write, for every cell and layer of this task, the number of particles,
    ! the sums of the values of the 4 tracers that they carry, and the sums of the exact
    ! values at their places, to pmc_tcells_SSSSSSS_RRRRR.bin (step, task), as a stream:
    !   nelemd, pmc_nc, nlev, nstep (integers)
    !   for each element: GlobalId; for its cells (i then j) the latitude and longitude of
    !   the centre (radians) and the area on the unit sphere; the numbers (integer, cells and
    !   layers), the sums of the carried values and the sums of the exact values (4 tracers,
    !   cells, layers)

    type (element_t),      intent(in) :: elem(:)
    real (kind=real_kind), intent(in) :: fs(:,:,:,:,:), fe(:,:,:,:,:)
    integer,               intent(in) :: fn(:,:,:,:)

    real (kind=real_kind) :: geo(3,pmc_nc,pmc_nc), lx(np), ly(np), r(3)
    integer :: ie, i, j, a, b, u
    character(len=40) :: name

    write(name,'(a,i7.7,a,i5.5,a)') 'pmc_tcells_', nstep, '_', myrank, '.bin'
    open(newunit=u, file=trim(name), access='stream', form='unformatted', status='replace')
    write(u) nelemd, pmc_nc, nlev, nstep
    do ie = 1, nelemd
       do j = 1, pmc_nc
          call lagrange(-1 + 2*(j - 0.5_real_kind)/pmc_nc, ly)
          do i = 1, pmc_nc
             call lagrange(-1 + 2*(i - 0.5_real_kind)/pmc_nc, lx)
             r = 0
             do b = 1, np
                do a = 1, np
                   r = r + lx(a)*ly(b)*xyz(:,a,b,ie)
                end do
             end do
             r = r/sqrt(sum(r*r))
             geo(1,i,j) = asin(r(3))
             geo(2,i,j) = atan2(r(2), r(1))
          end do
       end do
       geo(3,:,:) = area(:,:,ie)
       write(u) elem(ie)%GlobalId
       write(u) geo
       write(u) fn(:,:,:,ie)
       write(u) fs(:,:,:,:,ie)
       write(u) fe(:,:,:,:,ie)
    end do
    close(u)
  end subroutine write_tracer_cells
#endif


  subroutine write_cells(elem)
    ! Write the particle count and the reference mass of every cell and layer of this
    ! task to pmc_cells_SSSSSSS_RRRRR.bin (step, task) in the run directory, as a stream:
    !   nelemd, pmc_nc, nlev, nstep (integers), cnum
    !   for each element: GlobalId; for its cells (i then j) the latitude and longitude of
    !   the centre (radians), the area on the unit sphere and the surface geopotential;
    !   the counts (integer) and the reference masses of the cells and layers

    type (element_t), intent(in) :: elem(:)

    integer, allocatable :: cnt(:,:,:,:)
    real (kind=real_kind) :: geo(4,pmc_nc,pmc_nc), lx(np), ly(np), r(3)
    integer :: p, ie, i, j, a, b, u
    character(len=40) :: name

    allocate(cnt(pmc_nc,pmc_nc,nlev,nelemd))
    cnt = 0
    do p = 1, npart
       cnt(p_i(p),p_j(p),p_k(p),p_ie(p)) = cnt(p_i(p),p_j(p),p_k(p),p_ie(p)) + 1
    end do
    write(name,'(a,i7.7,a,i5.5,a)') 'pmc_cells_', nstep, '_', myrank, '.bin'
    open(newunit=u, file=trim(name), access='stream', form='unformatted', status='replace')
    write(u) nelemd, pmc_nc, nlev, nstep, cnum
    do ie = 1, nelemd
       do j = 1, pmc_nc
          call lagrange(-1 + 2*(j - 0.5_real_kind)/pmc_nc, ly)
          do i = 1, pmc_nc
             call lagrange(-1 + 2*(i - 0.5_real_kind)/pmc_nc, lx)
             r = 0
             do b = 1, np
                do a = 1, np
                   r = r + lx(a)*ly(b)*xyz(:,a,b,ie)
                end do
             end do
             r = r/sqrt(sum(r*r))
             geo(1,i,j) = asin(r(3))
             geo(2,i,j) = atan2(r(2), r(1))
          end do
       end do
       geo(3,:,:) = area(:,:,ie)
       geo(4,:,:) = subcell_integration(elem(ie)%state%phis, np, pmc_nc, elem(ie)%metdet) &
            /area(:,:,ie)
       write(u) elem(ie)%GlobalId
       write(u) geo
       write(u) cnt(:,:,:,ie)
       write(u) refmass(:,:,:,ie)
    end do
    close(u)
    deallocate(cnt)
  end subroutine write_cells

end module pmc_particle_mod
