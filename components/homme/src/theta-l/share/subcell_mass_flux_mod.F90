#ifdef HAVE_CONFIG_H
#include "config.h"
#endif

module subcell_mass_flux_mod
  !
  ! Air-mass fluxes between the cells of a uniform pmc_nc x pmc_nc subdivision of each
  ! spectral element, accumulated over one dynamics step. Lagrangian particles that follow
  ! these fluxes stay consistent with the air mass that the dynamical core carries, so a
  ! uniform mixing ratio stays uniform (the PartMC coupling relies on this).
  !
  ! For element ie, layer k and cell (i,j), with i along the first reference coordinate:
  !   smf_mass0(i,j,k,ie)  = integral of dp3d over the cell at the start of the step
  !                          (subcell_integration: Pa times area on the unit sphere)
  !   smf_flux(i,j,f,k,ie) = mass that entered the cell through face f during the step,
  !                          f = 1 south, 2 east, 3 north, 4 west
  !   smf_mom(i,j,f,k,ie)  = first moment of the profile of that mass along the face:
  !                          integral of q(t) (t - 1/2) dt, where t in [0,1] is the place
  !                          along the face in the direction of increasing reference
  !                          coordinate and q(t) dt the mass that entered between t and
  !                          t + dt. Only the divergence terms contribute: the masses moved
  !                          by the viscosity and by the DSS count as uniform along the face.
  ! To round-off the fluxes satisfy
  !   closure:       mass at the end of the step - smf_mass0 = sum over f of smf_flux
  !   antisymmetry:  the two cells that share a face hold opposite values for it, also
  !                  when the face lies on an element edge.
  ! Closure holds layer by layer because the layers float between vertical remaps. It
  ! fails where limiter_dp3d_k moves mass between layers; smf_step_end reports the residual
  ! when pmc_flux_check > 0.
  !
  ! The step changes dp3d in three ways. Each is split into a part that is local to the
  ! element and the direct stiffness summation (DSS) that follows it:
  !   1. the divergence of the mass flux in each weighted Runge-Kutta stage;
  !      local part: integrals of the normal component of v*dp3d over the cell faces
  !   2. the hyperviscosity on dp3d;
  !      local part: the weak Laplacian moves mass between the nodes of one element and
  !      nothing through the element edge
  !   3. the sponge-layer Laplacian on dp3d near the model top (as 2)
  !   DSS: replaces the element's value at an edge node by the mass-weighted mean over the
  !      elements that share the node. What an element gains at a node comes from the
  !      elements across the edges that meet at the node.
  ! This follows the fluxes that CAM-SE computes for CSLAM (Lauritzen et al., 2017,
  ! Mon. Wea. Rev. 145, 833-855). The rule at element corners (smf_add_dss) is written
  ! for elements with unequal mass weights.
  !
  ! Limits: tstep_type = 5; vertically Lagrangian dynamics; at most four elements at a
  ! node (no regionally refined meshes yet).
  !
  use bndry_mod,          only: bndry_exchangev
  use control_mod,        only: pmc_nc, pmc_flux_check, hypervis_scaling, qsplit, &
       dt_remap_factor, tstep_type, north, south, east, west, swest
  use quadrature_mod,     only: gausslobatto, quadrature_t
  use derivative_mod,     only: derivative_t, gradient_sphere, subcell_integration, &
       subcell_div_fluxes, subcell_dss_fluxes, allocate_subcell_integration_matrix
  use dimensions_mod,     only: np, nlev, nelemd, max_corner_elem
  use edge_mod,           only: edge_g, edgevpack_nlyr
  use edgetype_mod,       only: EdgeBuffer_t, EdgeDescriptor_t
  use gllfvremap_mod,     only: gfr_g2f_scalar, gfr_f_get_area
  use element_mod,        only: element_t
  use hybrid_mod,         only: hybrid_t
  use kinds,              only: iulog, real_kind
  use parallel_mod,       only: abortmp
  use physical_constants, only: scale_factor_inv
  use reduction_mod,      only: parallelmax

  implicit none
  private
  save

  public :: smf_init1, smf_init2, smf_step_begin, smf_step_end
  public :: smf_add_div, smf_add_laplace, smf_save_local, smf_add_dss
  public :: smf_flux, smf_mom, smf_mass0, smf_dg_halo
  public :: smf_grad0, smf_grad1, smf_gradient, smf_face_mass

  real (kind=real_kind), allocatable :: smf_flux(:,:,:,:,:)  ! (nc,nc,4,nlev,nelemd)
  real (kind=real_kind), allocatable :: smf_mom(:,:,:,:,:)   ! (nc,nc,4,nlev,nelemd)
  real (kind=real_kind), allocatable :: smf_mass0(:,:,:,:)   ! (nc,nc,nlev,nelemd)
  ! gradients of the linear fit of the air mass over each cell (smf_gradient), at the
  ! start and at the end of the step: (nc,nc,2,nlev,nelemd)
  real (kind=real_kind), allocatable :: smf_grad0(:,:,:,:,:), smf_grad1(:,:,:,:,:)
  ! For the moments: the Lagrange polynomials of the GLL points at the cell boundaries
  ! bnd(0:nc,np), their integrals over each cell imat(nc,np), and their integrals times
  ! (t - 1/2) over each cell mmat(nc,np), with t in [0,1] the place in the cell.
  real (kind=real_kind), allocatable :: bnd(:,:), imat(:,:), mmat(:,:)

  ! element-local values before the DSS, as packed (times spheremp): (np,np,nlev,nelemd)
  real (kind=real_kind), allocatable :: local(:,:,:,:)
  ! spheremp of the two edge neighbours at each corner node: (a,b,d,ie), where (a,b) is the
  ! corner (1 = low, 2 = high end of each reference coordinate) and d = 1 for the neighbour
  ! across the west or east edge, d = 2 for the one across the south or north edge
  real (kind=real_kind), allocatable :: sp_nbr(:,:,:,:)
  ! whether a fourth element touches the corner node only (false at the cube corners)
  logical, allocatable :: has_diag(:,:,:)

  integer :: nstep_check = 0
  real (kind=real_kind) :: worst(7) = 0

contains

  subroutine smf_init1()
    ! allocate; call outside threaded regions

    ! Gauss-Legendre points and weights on [-1,1]
    real (kind=real_kind), parameter :: gx(4) = (/ -0.861136311594052575224d0, &
         -0.339981043584856264803d0, 0.339981043584856264803d0, 0.861136311594052575224d0 /)
    real (kind=real_kind), parameter :: gw(4) = (/ 0.347854845137453857373d0, &
         0.652145154862546142627d0, 0.652145154862546142627d0, 0.347854845137453857373d0 /)
    type (quadrature_t) :: gll
    real (kind=real_kind) :: gp(np), l(np), t, test(np,np), one(np,np)
    integer :: c, q, a, b

    if (pmc_nc <= 0) return
    allocate(smf_flux(pmc_nc,pmc_nc,4,nlev,nelemd), smf_mass0(pmc_nc,pmc_nc,nlev,nelemd), &
         smf_mom(pmc_nc,pmc_nc,4,nlev,nelemd), &
         smf_grad0(pmc_nc,pmc_nc,2,nlev,nelemd), smf_grad1(pmc_nc,pmc_nc,2,nlev,nelemd), &
         local(np,np,nlev,nelemd), sp_nbr(2,2,2,nelemd), has_diag(2,2,nelemd))
    smf_flux = 0
    smf_mom = 0
    smf_mass0 = 0
    smf_grad0 = 0
    smf_grad1 = 0
    local = 0
    call allocate_subcell_integration_matrix(np, pmc_nc)

    gll = gausslobatto(np)
    gp = gll%points
    deallocate(gll%points, gll%weights)
    allocate(bnd(0:pmc_nc,np), imat(pmc_nc,np), mmat(pmc_nc,np))
    do c = 0, pmc_nc
       call lagrange_at(-1 + 2*real(c,real_kind)/pmc_nc, gp, bnd(c,:))
    end do
    imat = 0
    mmat = 0
    do c = 1, pmc_nc
       do q = 1, 4
          t = (1 + gx(q))/2
          call lagrange_at(-1 + 2*(c - 1 + t)/pmc_nc, gp, l)
          imat(c,:) = imat(c,:) + gw(q)/pmc_nc*l
          mmat(c,:) = mmat(c,:) + gw(q)/pmc_nc*l*(t - 0.5_real_kind)
       end do
    end do

    ! imat has to be the matrix with which subcell_integration integrates over the cells
    do b = 1, np
       do a = 1, np
          test(a,b) = 1 + gp(a)**3 - 2*gp(b)**2 + gp(a)*gp(b)
       end do
    end do
    one = 1
    if (maxval(abs(subcell_integration(test, np, pmc_nc, one) &
         - matmul(imat, matmul(test, transpose(imat))))) > 1e-12_real_kind) &
         call abortmp('subcell_mass_flux_mod: cell integrals disagree')
  end subroutine smf_init1


  subroutine smf_gradient(dp, metdet, g)
    ! Linear fit of the air mass over each cell. With (x,y) in [0,1]^2 the place in the
    ! cell, the mass per unit area of the cell is fitted by m + g(1)(x-1/2) + g(2)(y-1/2),
    ! where m is the cell mass of subcell_integration. The fit has the first moments of
    ! the polynomial through metdet*dp.

    real (kind=real_kind), intent(in)  :: dp(np,np), metdet(np,np)
    real (kind=real_kind), intent(out) :: g(pmc_nc,pmc_nc,2)

    real (kind=real_kind) :: p(np,np)

    p = dp*metdet
    g(:,:,1) = 12*matmul(mmat, matmul(p, transpose(imat)))
    g(:,:,2) = 12*matmul(imat, matmul(p, transpose(mmat)))
  end subroutine smf_gradient


  subroutine smf_face_mass(dp, hx, hy)
    ! Integrals of the layer thickness dp along the cell faces, in the reference
    ! coordinate: hx(i,j) for the face between the cells (i,j) and (i+1,j), hy(i,j) for the
    ! face between (i,j) and (i,j+1). On an element edge only the nodes of the edge count,
    ! where dp is the same in the two elements, so both find the same value for the face.

    real (kind=real_kind), intent(in)  :: dp(np,np)
    real (kind=real_kind), intent(out) :: hx(0:pmc_nc,pmc_nc), hy(pmc_nc,0:pmc_nc)

    hx = matmul(matmul(bnd, dp), transpose(imat))
    hy = matmul(matmul(imat, dp), transpose(bnd))
  end subroutine smf_face_mass


  subroutine lagrange_at(x, gp, l)
    ! the Lagrange polynomials of the points gp, at x

    real (kind=real_kind), intent(in)  :: x, gp(np)
    real (kind=real_kind), intent(out) :: l(np)

    integer :: a, b

    do a = 1, np
       l(a) = 1
       do b = 1, np
          if (b /= a) l(a) = l(a)*(x - gp(b))/(gp(a) - gp(b))
       end do
    end do
  end subroutine lagrange_at


  subroutine smf_init2(elem, hybrid, nets, nete)
    ! fetch the neighbours' mass matrix at the corner nodes

    type (element_t), intent(in) :: elem(:)
    type (hybrid_t),  intent(in) :: hybrid
    integer,          intent(in) :: nets, nete

    real (kind=real_kind) :: tmp(np,np,1), halo(0:np+1,0:np+1,1)
    integer :: ie, a, b, ia, jb, ih, jh, l0, n

    if (pmc_nc <= 0) return
    if (tstep_type /= 5) call abortmp('pmc_nc > 0 needs tstep_type = 5')
    if (dt_remap_factor == 0) &
         call abortmp('pmc_nc > 0 needs vertically Lagrangian dynamics (dt_remap_factor > 0)')

    do ie = nets, nete
       tmp(:,:,1) = elem(ie)%spheremp
       call edgeVpack_nlyr(edge_g, elem(ie)%desc, tmp, 1, 0, 1)
    end do
    call bndry_exchangeV(hybrid, edge_g)
    do ie = nets, nete
       call smf_dg_halo(edge_g, elem(ie)%desc, halo, 1, 0, 1)
       do b = 1, 2
          do a = 1, 2
             ia = 1 + (a-1)*(np-1)
             jb = 1 + (b-1)*(np-1)
             ih = (a-1)*(np+1)
             jh = (b-1)*(np+1)
             sp_nbr(a,b,1,ie) = halo(ih,jb,1)
             sp_nbr(a,b,2,ie) = halo(ia,jh,1)
             ! corner neighbours are stored in the order SW, SE, NW, NE
             l0 = swest + ((a-1) + 2*(b-1))*max_corner_elem
             n = count(elem(ie)%desc%getmapP(l0:l0+max_corner_elem-1) /= -1)
             if (n > 1) call abortmp('pmc_nc > 0: more than four elements meet at a node')
             has_diag(a,b,ie) = (n == 1)
          end do
       end do
    end do
    if (hybrid%masterthread) write(iulog,*) 'sub-element mass fluxes: pmc_nc = ', pmc_nc, &
         ' check = ', pmc_flux_check
  end subroutine smf_init2


  subroutine smf_step_begin(elem, nt, nets, nete)
    ! start of a dynamics step: record the cell masses and zero the fluxes

    type (element_t), intent(in) :: elem(:)
    integer,          intent(in) :: nt, nets, nete

    integer :: ie, k

    do ie = nets, nete
       smf_flux(:,:,:,:,ie) = 0
       smf_mom(:,:,:,:,ie) = 0
       do k = 1, nlev
          smf_mass0(:,:,k,ie) = subcell_integration(elem(ie)%state%dp3d(:,:,k,nt), np, &
               pmc_nc, elem(ie)%metdet)
          call smf_gradient(elem(ie)%state%dp3d(:,:,k,nt), elem(ie)%metdet, &
               smf_grad0(:,:,:,k,ie))
       end do
    end do
  end subroutine smf_step_begin


  subroutine smf_add_div(ie, k, vdp, elem, w)
    ! local part of a Runge-Kutta stage: dp3d changes at the rate -div(vdp)

    integer,               intent(in) :: ie, k
    real (kind=real_kind), intent(in) :: vdp(np,np,2)  ! velocity times dp3d, lat-lon
    type (element_t),      intent(in) :: elem
    real (kind=real_kind), intent(in) :: w             ! weight of the stage

    real (kind=real_kind) :: v(np,np,2), xb(0:pmc_nc,np), yb(np,0:pmc_nc), ws
    integer :: i, j, n

    ! contravariant components
    v(:,:,1) = elem%Dinv(:,:,1,1)*vdp(:,:,1) + elem%Dinv(:,:,1,2)*vdp(:,:,2)
    v(:,:,2) = elem%Dinv(:,:,2,1)*vdp(:,:,1) + elem%Dinv(:,:,2,2)*vdp(:,:,2)
    ! subcell_div_fluxes gives the flux out of each cell
    smf_flux(:,:,:,k,ie) = smf_flux(:,:,:,k,ie) &
         - w*subcell_div_fluxes(v, np, pmc_nc, elem%metdet)

    ! First moments of the same fluxes along the faces. The mass flux in the reference
    ! coordinates is the polynomial through metdet*v at the nodes.
    n = pmc_nc
    v(:,:,1) = v(:,:,1)*elem%metdet
    v(:,:,2) = v(:,:,2)*elem%metdet
    xb = matmul(bnd, v(:,:,1))              ! first component on the lines xi = boundary
    yb = matmul(v(:,:,2), transpose(bnd))   ! second component on the lines eta = boundary
    ws = w*scale_factor_inv
    do j = 1, n
       do i = 1, n
          smf_mom(i,j,4,k,ie) = smf_mom(i,j,4,k,ie) + ws*sum(mmat(j,:)*xb(i-1,:))
          smf_mom(i,j,2,k,ie) = smf_mom(i,j,2,k,ie) - ws*sum(mmat(j,:)*xb(i,:))
          smf_mom(i,j,1,k,ie) = smf_mom(i,j,1,k,ie) + ws*sum(mmat(i,:)*yb(:,j-1))
          smf_mom(i,j,3,k,ie) = smf_mom(i,j,3,k,ie) - ws*sum(mmat(i,:)*yb(:,j))
       end do
    end do
  end subroutine smf_add_div


  subroutine smf_add_laplace(ie, k, u, deriv, elem, var_coef, w)
    ! local part of a viscosity step: dp3d changes at the rate
    ! w*laplace_sphere_wk(u, var_coef)/spheremp

    integer,               intent(in) :: ie, k
    real (kind=real_kind), intent(in) :: u(np,np)
    type (derivative_t),   intent(in) :: deriv
    type (element_t),      intent(in) :: elem
    logical,               intent(in) :: var_coef
    real (kind=real_kind), intent(in) :: w

    real (kind=real_kind) :: g(np,np,2), v(np,np,2), div(np,np,2), s(pmc_nc,pmc_nc,2)
    real (kind=real_kind) :: g1
    integer :: i, j, n

    n = pmc_nc
    g = gradient_sphere(u, deriv, elem%Dinv)
    if (var_coef .and. hypervis_scaling /= 0) then
       ! tensor viscosity, as in laplace_sphere_wk
       do j = 1, np
          do i = 1, np
             g1 = g(i,j,1)
             g(i,j,1) = g1*elem%tensorVisc(i,j,1,1) + g(i,j,2)*elem%tensorVisc(i,j,1,2)
             g(i,j,2) = g1*elem%tensorVisc(i,j,2,1) + g(i,j,2)*elem%tensorVisc(i,j,2,2)
          end do
       end do
    end if
    v(:,:,1) = elem%Dinv(:,:,1,1)*g(:,:,1) + elem%Dinv(:,:,1,2)*g(:,:,2)
    v(:,:,2) = elem%Dinv(:,:,2,1)*g(:,:,1) + elem%Dinv(:,:,2,2)*g(:,:,2)

    ! The weak divergence (divergence_sphere_wk) is a sum of two terms, one for each
    ! reference direction. Term d sums to zero along every line of nodes in direction d,
    ! so its integral over the cells sums to zero along every row of cells in direction
    ! d: it is a flux through the faces between the cells of the row.
    do j = 1, np
       do i = 1, np
          div(i,j,1) = -sum(elem%spheremp(:,j)*v(:,j,1)*deriv%Dvv(i,:))
          div(i,j,2) = -sum(elem%spheremp(i,:)*v(i,:,2)*deriv%Dvv(j,:))
       end do
    end do
    div(:,:,1) = div(:,:,1)*scale_factor_inv/elem%spheremp
    div(:,:,2) = div(:,:,2)*scale_factor_inv/elem%spheremp
    s(:,:,1) = subcell_integration(div(:,:,1), np, n, elem%metdet)
    s(:,:,2) = subcell_integration(div(:,:,2), np, n, elem%metdet)
    ! s(i,j,1): what cells 1..i of row j gain = what crosses the east face of cell i inward
    do i = 2, n
       s(i,:,1) = s(i,:,1) + s(i-1,:,1)
       s(:,i,2) = s(:,i,2) + s(:,i-1,2)
    end do
    do i = 1, n-1
       smf_flux(i,:,2,k,ie)   = smf_flux(i,:,2,k,ie)   + w*s(i,:,1)
       smf_flux(i+1,:,4,k,ie) = smf_flux(i+1,:,4,k,ie) - w*s(i,:,1)
       smf_flux(:,i,3,k,ie)   = smf_flux(:,i,3,k,ie)   + w*s(:,i,2)
       smf_flux(:,i+1,1,k,ie) = smf_flux(:,i+1,1,k,ie) - w*s(:,i,2)
    end do
  end subroutine smf_add_laplace


  subroutine smf_save_local(ie, nk, f)
    ! keep the element-local values that are about to be packed for a DSS

    integer,               intent(in) :: ie, nk
    real (kind=real_kind), intent(in) :: f(np,np,nk)

    local(:,:,1:nk,ie) = f
  end subroutine smf_save_local


  subroutine smf_add_dss(ie, elem, edge, kptr, nlyr_tot, nk, summed, w)
    ! DSS part. The element-local field f (times spheremp, as saved by smf_save_local and
    ! packed at layer offset kptr of edge) was summed over the elements that share each
    ! node, giving summed; the DSS result is rspheremp*summed. dp3d changes at the rate
    ! w*(rspheremp*summed - f).
    !
    ! At an edge node that is not a corner, what this element gains the element across
    ! the edge loses, so that is the flux through the edge. At a corner node the gain has
    ! to be divided between the two edges that meet there. With h_e the excess of element
    ! e at the node (its local value minus its share of the mean, times its spheremp; the
    ! h_e sum to zero), the flows between edge neighbours with no net circulation around
    ! the node are
    !   four elements A, X, D, Y in order around the node:
    !     from X to A = (3 (h_X - h_A) + h_D - h_Y)/8
    !   three elements (cube corners):
    !     from X to A = (h_X - h_A)/3
    ! Both elements of a pair compute the same flow, and the flows into A sum to -h_A.

    integer,                 intent(in) :: ie, kptr, nlyr_tot, nk
    type (element_t),        intent(in) :: elem
    type (EdgeBuffer_t),     intent(in) :: edge
    real (kind=real_kind),   intent(in) :: summed(np,np,nk)
    real (kind=real_kind),   intent(in) :: w

    real (kind=real_kind) :: halo(0:np+1,0:np+1,nk), ubar(np,np), dss(np,np), c(2,2,2)
    real (kind=real_kind) :: ha, hx, hy, hd
    integer :: k, a, b, ia, jb, ih, jh

    call smf_dg_halo(edge, elem%desc, halo, nk, kptr, nlyr_tot)
    do k = 1, nk
       ubar = elem%rspheremp*summed(:,:,k)
       dss = ubar - local(:,:,k,ie)/elem%spheremp
       do b = 1, 2
          do a = 1, 2
             ia = 1 + (a-1)*(np-1)
             jb = 1 + (b-1)*(np-1)
             ih = (a-1)*(np+1)
             jh = (b-1)*(np+1)
             ha = local(ia,jb,k,ie) - elem%spheremp(ia,jb)*ubar(ia,jb)
             hx = halo(ih,jb,k) - sp_nbr(a,b,1,ie)*ubar(ia,jb)
             hy = halo(ia,jh,k) - sp_nbr(a,b,2,ie)*ubar(ia,jb)
             if (has_diag(a,b,ie)) then
                hd = -(ha + hx + hy)
                c(a,b,1) = (3*(hx - ha) + hd - hy)/8
                c(a,b,2) = (3*(hy - ha) + hd - hx)/8
             else
                c(a,b,1) = (hx - ha)/3
                c(a,b,2) = (hy - ha)/3
             end if
             c(a,b,:) = c(a,b,:)/elem%spheremp(ia,jb)
          end do
       end do
       ! subcell_dss_fluxes gives the flux into each cell
       smf_flux(:,:,:,k,ie) = smf_flux(:,:,:,k,ie) &
            + w*subcell_dss_fluxes(dss, np, pmc_nc, elem%metdet, c)
    end do
  end subroutine smf_add_dss


  subroutine smf_dg_halo(edge, desc, halo, vlyr, kptr, nlyr_tot)
    ! the edge neighbours' packed values along the four edges, in this element's node
    ! order (edgeDGVunpack for a buffer packed with edgeVpack_nlyr)

    type (EdgeBuffer_t),     intent(in)  :: edge
    type (EdgeDescriptor_t), intent(in)  :: desc
    integer,                 intent(in)  :: vlyr, kptr, nlyr_tot
    real (kind=real_kind),   intent(out) :: halo(0:np+1,0:np+1,vlyr)

    integer :: i, k, iptr, is, ie, in, iw

    is = nlyr_tot*desc%getmapP(south)
    ie = nlyr_tot*desc%getmapP(east)
    in = nlyr_tot*desc%getmapP(north)
    iw = nlyr_tot*desc%getmapP(west)
    halo = 0
    do k = 1, vlyr
       iptr = np*(kptr+k-1)
       do i = 1, np
          halo(i   ,0   ,k) = edge%receive(iptr+is+i)
          halo(np+1,i   ,k) = edge%receive(iptr+ie+i)
          halo(i   ,np+1,k) = edge%receive(iptr+in+i)
          halo(0   ,i   ,k) = edge%receive(iptr+iw+i)
       end do
    end do
  end subroutine smf_dg_halo


  subroutine smf_step_end(elem, hybrid, nt, dt, nets, nete)
    ! end of a dynamics step: turn the weighted rates into the mass moved in the step,
    ! and check them if asked to

    type (element_t), intent(in) :: elem(:)
    type (hybrid_t),  intent(in) :: hybrid
    integer,          intent(in) :: nt, nets, nete
    real (kind=real_kind), intent(in) :: dt

    real (kind=real_kind) :: m1(pmc_nc,pmc_nc), res(pmc_nc,pmc_nc), col(pmc_nc,pmc_nc)
    real (kind=real_kind) :: colm(pmc_nc,pmc_nc), mbar, err(7), fv(pmc_nc*pmc_nc,nlev)
    real (kind=real_kind), allocatable :: v(:,:,:), halo(:,:,:)
    integer :: ie, k, n, s, nslot, fa, fb, kk, i, j, m, k2

    n = pmc_nc
    ! the stage weights sum to 1/qsplit over the step
    do ie = nets, nete
       smf_flux(:,:,:,:,ie) = smf_flux(:,:,:,:,ie)*(dt*qsplit)
       smf_mom(:,:,:,:,ie) = smf_mom(:,:,:,:,ie)*(dt*qsplit)
       do k = 1, nlev
          call smf_gradient(elem(ie)%state%dp3d(:,:,k,nt), elem(ie)%metdet, &
               smf_grad1(:,:,:,k,ie))
       end do
    end do
    if (pmc_flux_check <= 0) return

    ! err, all relative to the mean cell mass of the layer (4: of the column):
    !   1 closure per layer        2 size of the largest flux
    !   3 antisymmetry in elements 4 closure per column
    !   5 antisymmetry across element edges
    !   6 cell mass against the physics grid: its dp times its cell area
    !   7 the linear flux profiles of the two cells at a face, at the two ends of the face
    !     (inside elements and across element edges)
    err = 0
    do ie = nets, nete
       col = 0
       colm = 0
       if (pmc_flux_check > 1) call gfr_g2f_scalar(ie, elem(ie)%metdet, &
            elem(ie)%state%dp3d(:,:,:,nt), fv)
       do k = 1, nlev
          m1 = subcell_integration(elem(ie)%state%dp3d(:,:,k,nt), np, n, elem(ie)%metdet)
          mbar = sum(m1)/n**2
          res = m1 - smf_mass0(:,:,k,ie) - sum(smf_flux(:,:,:,k,ie), 3)
          col = col + res
          colm = colm + m1
          err(1) = max(err(1), maxval(abs(res))/mbar)
          err(2) = max(err(2), maxval(abs(smf_flux(:,:,:,k,ie)))/mbar)
          do i = 1, n-1
             err(3) = max(err(3), &
                  maxval(abs(smf_flux(i,:,2,k,ie) + smf_flux(i+1,:,4,k,ie)))/mbar, &
                  maxval(abs(smf_flux(:,i,3,k,ie) + smf_flux(:,i+1,1,k,ie)))/mbar)
             err(7) = max(err(7), &
                  6*maxval(abs(smf_mom(i,:,2,k,ie) + smf_mom(i+1,:,4,k,ie)))/mbar, &
                  6*maxval(abs(smf_mom(:,i,3,k,ie) + smf_mom(:,i+1,1,k,ie)))/mbar)
          end do
          if (pmc_flux_check > 1) then
             do j = 1, n
                do i = 1, n
                   err(6) = max(err(6), &
                        abs(fv(n*(j-1)+i,k)*gfr_f_get_area(ie,i,j) - m1(i,j))/mbar)
                end do
             end do
          end if
       end do
       err(4) = max(err(4), maxval(abs(col))/(sum(colm)/n**2))
    end do

    ! Across element edges: send the fluxes through the element's boundary faces to the
    ! neighbours. Faces s and n+1-s of each edge go to the edge nodes 2 and np-1 of slot
    ! s, which holds for either orientation of the neighbour and leaves the corner nodes
    ! (shared by two edges) unused.
    nslot = (n+1)/2
    allocate(v(np,np,nlev*nslot), halo(0:np+1,0:np+1,nlev*nslot))
    do ie = nets, nete
       v = 0
       do s = 1, nslot
          fa = s
          fb = n+1-s
          do k = 1, nlev
             kk = (s-1)*nlev + k
             v(2,1,kk)     = smf_flux(fa,1,1,k,ie)
             v(np-1,1,kk)  = smf_flux(fb,1,1,k,ie)
             v(2,np,kk)    = smf_flux(fa,n,3,k,ie)
             v(np-1,np,kk) = smf_flux(fb,n,3,k,ie)
             v(1,2,kk)     = smf_flux(1,fa,4,k,ie)
             v(1,np-1,kk)  = smf_flux(1,fb,4,k,ie)
             v(np,2,kk)    = smf_flux(n,fa,2,k,ie)
             v(np,np-1,kk) = smf_flux(n,fb,2,k,ie)
          end do
       end do
       call edgeVpack_nlyr(edge_g, elem(ie)%desc, v, nlev*nslot, 0, nlev*nslot)
    end do
    call bndry_exchangeV(hybrid, edge_g)
    do ie = nets, nete
       call smf_dg_halo(edge_g, elem(ie)%desc, halo, nlev*nslot, 0, nlev*nslot)
       do s = 1, nslot
          fa = s
          fb = n+1-s
          do k = 1, nlev
             kk = (s-1)*nlev + k
             mbar = sum(smf_mass0(:,:,k,ie))/n**2
             err(5) = max(err(5), &
                  abs(smf_flux(fa,1,1,k,ie) + halo(2,0,kk))/mbar, &
                  abs(smf_flux(fb,1,1,k,ie) + halo(np-1,0,kk))/mbar, &
                  abs(smf_flux(fa,n,3,k,ie) + halo(2,np+1,kk))/mbar, &
                  abs(smf_flux(fb,n,3,k,ie) + halo(np-1,np+1,kk))/mbar, &
                  abs(smf_flux(1,fa,4,k,ie) + halo(0,2,kk))/mbar, &
                  abs(smf_flux(1,fb,4,k,ie) + halo(0,np-1,kk))/mbar, &
                  abs(smf_flux(n,fa,2,k,ie) + halo(np+1,2,kk))/mbar, &
                  abs(smf_flux(n,fb,2,k,ie) + halo(np+1,np-1,kk))/mbar)
          end do
       end do
    end do
    deallocate(v, halo)

    ! The same for the flux profiles: the values q = flux -+ 6*moment at the two ends of
    ! each boundary face. Set m = 1 holds the low end of face s at node 2 and the high end
    ! of face n+1-s at node np-1, set m = 2 the other two ends, so that a neighbour that
    ! runs along the edge the other way finds the matching end in the same set.
    allocate(v(np,np,2*nlev*nslot), halo(0:np+1,0:np+1,2*nlev*nslot))
    do ie = nets, nete
       v = 0
       do m = 1, 2
          do s = 1, nslot
             fa = s
             fb = n+1-s
             do k = 1, nlev
                kk = ((m-1)*nslot + s-1)*nlev + k
                v(2,1,kk)     = prof_end(fa,1,1,k,ie,m)
                v(np-1,1,kk)  = prof_end(fb,1,1,k,ie,3-m)
                v(2,np,kk)    = prof_end(fa,n,3,k,ie,m)
                v(np-1,np,kk) = prof_end(fb,n,3,k,ie,3-m)
                v(1,2,kk)     = prof_end(1,fa,4,k,ie,m)
                v(1,np-1,kk)  = prof_end(1,fb,4,k,ie,3-m)
                v(np,2,kk)    = prof_end(n,fa,2,k,ie,m)
                v(np,np-1,kk) = prof_end(n,fb,2,k,ie,3-m)
             end do
          end do
       end do
       call edgeVpack_nlyr(edge_g, elem(ie)%desc, v, 2*nlev*nslot, 0, 2*nlev*nslot)
    end do
    call bndry_exchangeV(hybrid, edge_g)
    do ie = nets, nete
       call smf_dg_halo(edge_g, elem(ie)%desc, halo, 2*nlev*nslot, 0, 2*nlev*nslot)
       do m = 1, 2
          do s = 1, nslot
             fa = s
             fb = n+1-s
             do k = 1, nlev
                kk = ((m-1)*nslot + s-1)*nlev + k
                mbar = sum(smf_mass0(:,:,k,ie))/n**2
                err(7) = max(err(7), &
                     abs(prof_end(fa,1,1,k,ie,m) + halo(2,0,kk))/mbar, &
                     abs(prof_end(fb,1,1,k,ie,3-m) + halo(np-1,0,kk))/mbar, &
                     abs(prof_end(fa,n,3,k,ie,m) + halo(2,np+1,kk))/mbar, &
                     abs(prof_end(fb,n,3,k,ie,3-m) + halo(np-1,np+1,kk))/mbar, &
                     abs(prof_end(1,fa,4,k,ie,m) + halo(0,2,kk))/mbar, &
                     abs(prof_end(1,fb,4,k,ie,3-m) + halo(0,np-1,kk))/mbar, &
                     abs(prof_end(n,fa,2,k,ie,m) + halo(np+1,2,kk))/mbar, &
                     abs(prof_end(n,fb,2,k,ie,3-m) + halo(np+1,np-1,kk))/mbar)
             end do
          end do
       end do
    end do
    deallocate(v, halo)

    do i = 1, 7
       err(i) = ParallelMax(err(i), hybrid)
    end do
    if (hybrid%masterthread) then
       nstep_check = nstep_check + 1
       worst = max(worst, err)
       write(iulog,'(a,i7,7es10.2)') 'smf check: step, closure, max flux, antisym in elem,'// &
            ' column closure, antisym across edges, physics grid, profiles:', nstep_check, err
       write(iulog,'(a,i7,7es10.2)') 'smf check: worst so far:', nstep_check, worst
    end if
  end subroutine smf_step_end


  function prof_end(i, j, f, k, ie, m) result(q)
    ! the linear flux profile of face f of cell (i,j) at its low (m = 1) or high (m = 2) end

    integer, intent(in) :: i, j, f, k, ie, m
    real (kind=real_kind) :: q

    q = smf_flux(i,j,f,k,ie) + (2*m - 3)*6*smf_mom(i,j,f,k,ie)
  end function prof_end

end module subcell_mass_flux_mod
