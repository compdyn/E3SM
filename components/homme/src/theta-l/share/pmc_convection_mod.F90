#ifdef HAVE_CONFIG_H
#include "config.h"
#endif

module pmc_convection_mod
  !
  ! Transport of Lagrangian particles by a mass-flux scheme for deep convection, in one
  ! column.
  !
  ! The scheme gives, for every layer k of the column, the air mass per unit area that the
  ! updraft entrains (eu) and detrains (du) during the step, and the same for the downdraft
  ! (ed, dd). All are >= 0 and have the units of the air mass m of the layers. Entrainment
  ! and detrainment are uniform over the air mass of the layer. The fluxes mu (updraft, up)
  ! and md (downdraft, down) through the interfaces follow from the budgets of the drafts
  ! (pmc_conv_fluxes) and are linear across each layer. The drafts hold no air, so the air
  ! between them moves down with the flux mu - md.
  !
  ! A particle has a layer k and the fraction s of the mass of the layer that lies above
  ! it. It moves with the environment air, ds/dt = (mu - md)/m, which is linear in s, and
  ! it is entrained at the rate (eu + ed)/m. The time to the next entrainment is
  ! exponentially distributed, and both the path and the time to the edge of the layer have
  ! closed forms. An entrained particle rides up or down without delay. It leaves the draft
  ! at the rate du/mu (dd/md) per unit of s that it passes, for which the place of
  ! detrainment has a closed form as well, and goes on with the environment air from there.
  !
  ! So the only approximation is the profile of the fluxes inside the layers. There is no
  ! error of a time step and no numerical diffusion. Where the number of particles per unit
  ! air mass is uniform, also inside the layers, it stays so in expectation: the divergence
  ! of the flux of the environment air is du + dd - eu - ed in every part of a layer. This
  ! holds for any masses m, so m can be the mass of the dry air.
  !
  use kinds, only: real_kind

  implicit none
  private

  public :: pmc_conv_fluxes, pmc_conv_path

  ! a draft flux below this fraction of the air entrained in the column is zero
  real (kind=real_kind), parameter :: flux_eps = 1e-10_real_kind
  integer, parameter :: max_events = 100000
  real (kind=real_kind), parameter :: zmin = -1 + 1e-15_real_kind

contains

  subroutine pmc_conv_fluxes(n, eu, du, ed, dd, mu, md, active)
    ! The fluxes mu and md through the interfaces, mu(k) and md(k) below layer k, from the
    ! entrainment and detrainment. du and dd are corrected by rounding errors, so that the
    ! drafts end where their flux has become zero and no air leaves the column. active
    ! is false if the column has no convection.

    integer,               intent(in)    :: n
    real (kind=real_kind), intent(in)    :: eu(n), ed(n)
    real (kind=real_kind), intent(inout) :: du(n), dd(n)
    real (kind=real_kind), intent(out)   :: mu(0:n), md(0:n)
    logical,               intent(out)   :: active

    real (kind=real_kind) :: small
    integer :: k

    mu = 0
    md = 0
    small = flux_eps*(sum(eu) + sum(ed))
    active = small > 0
    if (.not. active) return
    do k = n, 1, -1
       mu(k-1) = mu(k) + eu(k) - du(k)
       if (mu(k-1) <= small .or. k == 1) then
          du(k) = mu(k) + eu(k)
          mu(k-1) = 0
       end if
    end do
    do k = 1, n
       md(k) = md(k-1) + ed(k) - dd(k)
       if (md(k) <= small .or. k == n) then
          dd(k) = md(k-1) + ed(k)
          md(k) = 0
       end if
    end do
  end subroutine pmc_conv_fluxes


  subroutine pmc_conv_path(n, m, eu, du, ed, dd, mu, md, k, s, nride)
    ! Move one particle for the step that the fluxes are for.

    integer,               intent(in)    :: n
    real (kind=real_kind), intent(in)    :: m(n), eu(n), du(n), ed(n), dd(n)
    real (kind=real_kind), intent(in)    :: mu(0:n), md(0:n)
    integer,               intent(inout) :: k
    real (kind=real_kind), intent(inout) :: s
    integer,               intent(inout) :: nride   ! number of rides in drafts, added to

    real (kind=real_kind) :: left, v, vexit, b, te, tx, d, ent, u
    integer :: it

    left = 1     ! of the step
    do it = 1, max_events
       ! environment air: velocity v + b (s' - s) at the place s'
       b = (mu(k) - md(k) - mu(k-1) + md(k-1))/m(k)
       v = (mu(k-1) - md(k-1))/m(k) + b*s
       ! time to the edge of the layer that the particle moves to, if it reaches it:
       ! log(vexit/v)/b, vexit being the velocity at the edge at the distance d
       tx = huge(tx)
       d = 0
       if (v > 0) then
          d = 1 - s
          vexit = (mu(k) - md(k))/m(k)
          if (vexit > 0) tx = d/vexit*log1p_over(max(v/vexit - 1, zmin))
       else if (v < 0) then
          d = -s
          vexit = (mu(k-1) - md(k-1))/m(k)
          if (vexit < 0) tx = d/vexit*log1p_over(max(v/vexit - 1, zmin))
       end if
       ! time to the next entrainment
       te = huge(te)
       ent = (eu(k) + ed(k))/m(k)
       if (ent > 0) then
          call random_number(u)
          te = -log(1 - u)/ent
       end if

       if (min(te, tx) >= left) then
          s = inside(s + v*left*expm1_over(b*left))
          return
       end if
       if (tx <= te) then
          left = left - tx
          if (v > 0) then
             k = k + 1
             s = 0
          else
             k = k - 1
             s = 1
          end if
       else
          left = left - te
          s = inside(s + v*te*expm1_over(b*te))
          nride = nride + 1
          call random_number(u)
          if (u*(eu(k) + ed(k)) < eu(k)) then
             call ride_up(n, eu, du, mu, k, s)
          else
             call ride_down(n, ed, dd, md, k, s)
          end if
       end if
    end do
  end subroutine pmc_conv_path


  subroutine ride_up(n, eu, du, mu, k, s)
    ! The particle is entrained into the updraft in layer k at the place s and leaves it
    ! at the new k and s.

    integer,               intent(in)    :: n
    real (kind=real_kind), intent(in)    :: eu(n), du(n), mu(0:n)
    integer,               intent(inout) :: k
    real (kind=real_kind), intent(inout) :: s

    real (kind=real_kind) :: u, x, d

    ! optical depth to detrainment that the particle passes
    call random_number(u)
    x = -log(1 - u)
    do
       if (du(k) > 0) then
          ! the flux at the place s is mu(k) + (eu - du) (1 - s)
          d = (mu(k) + (eu(k) - du(k))*(1 - s))
          if (x*(eu(k) - du(k)) > 700*du(k)) then
             d = huge(d)
          else
             d = d*x/du(k)*expm1_over((eu(k) - du(k))*x/du(k))
          end if
          if (d < s .or. mu(k-1) <= 0) then
             s = inside(s - d)
             return
          end if
          ! the part of x used up on the way to the top of the layer
          d = (mu(k) + (eu(k) - du(k))*(1 - s))
          x = max(x - du(k)*s/d*log1p_over((eu(k) - du(k))*s/d), 0.0_real_kind)
       end if
       k = k - 1
       s = 1
    end do
  end subroutine ride_up


  subroutine ride_down(n, ed, dd, md, k, s)
    ! As ride_up for the downdraft.

    integer,               intent(in)    :: n
    real (kind=real_kind), intent(in)    :: ed(n), dd(n), md(0:n)
    integer,               intent(inout) :: k
    real (kind=real_kind), intent(inout) :: s

    real (kind=real_kind) :: u, x, d

    call random_number(u)
    x = -log(1 - u)
    do
       if (dd(k) > 0) then
          ! the flux at the place s is md(k-1) + (ed - dd) s
          d = md(k-1) + (ed(k) - dd(k))*s
          if (x*(ed(k) - dd(k)) > 700*dd(k)) then
             d = huge(d)
          else
             d = d*x/dd(k)*expm1_over((ed(k) - dd(k))*x/dd(k))
          end if
          if (d < 1 - s .or. md(k) <= 0) then
             s = inside(s + d)
             return
          end if
          d = md(k-1) + (ed(k) - dd(k))*s
          x = max(x - dd(k)*(1 - s)/d*log1p_over((ed(k) - dd(k))*(1 - s)/d), 0.0_real_kind)
       end if
       k = k + 1
       s = 0
    end do
  end subroutine ride_down


  pure function inside(s) result(r)
    real (kind=real_kind), intent(in) :: s
    real (kind=real_kind) :: r
    r = min(max(s, 0.0_real_kind), 1.0_real_kind)
  end function inside


  pure function log1p_over(z) result(r)
    ! log(1+z)/z
    real (kind=real_kind), intent(in) :: z
    real (kind=real_kind) :: r
    if (abs(z) < 1e-5_real_kind) then
       r = 1 - z/2 + z*z/3
    else
       r = log(1 + z)/z
    end if
  end function log1p_over


  pure function expm1_over(z) result(r)
    ! (exp(z) - 1)/z
    real (kind=real_kind), intent(in) :: z
    real (kind=real_kind) :: r
    if (abs(z) < 1e-5_real_kind) then
       r = 1 + z/2 + z*z/6
    else
       r = (exp(z) - 1)/z
    end if
  end function expm1_over

end module pmc_convection_mod
