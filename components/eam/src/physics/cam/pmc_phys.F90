module pmc_phys

  ! PartMC coupling: column data that the physics hands to the particles in the
  ! dynamical core.
  !
  ! pmc_exch(icol,k,lchnk): the air mass per unit area, as a pressure (Pa), that the
  ! turbulent mixing of the aerosol (dropmixnuc) exchanged between layers k and k+1 of a
  ! column during the present physics step, summed over the sub-steps of the cloud
  ! physics. The particles of the dynamical core jump between the layers at the rates
  ! that this exchange gives (pmc_mix in pmc_particle_mod); p_d_coupling takes it there.
  !
  ! pmc_draft(icol,k,1:4,lchnk): the dry air mass per unit area (Pa) that the deep
  ! convection moves between the environment and the drafts in layer k during the present
  ! physics step, with the closed budgets that the convective transport of the aerosol
  ! uses (ma_convproc_tend). 1: entrained into the updraft, 2: detrained from the updraft,
  ! 3: entrained into the downdraft, 4: detrained from the downdraft. The particles follow
  ! the drafts and the subsidence between them (pmc_conv in pmc_particle_mod).

  use shr_kind_mod, only: r8 => shr_kind_r8
  use ppgrid,       only: pcols, pver, begchunk, endchunk
  use cam_history,  only: addfld, outfld

  implicit none
  private

  public :: pmc_phys_init, pmc_phys_zero, pmc_phys_set_conv, pmc_phys_history

  integer, parameter, public :: pmc_ndraft = 4
  real(r8), allocatable, public :: pmc_exch(:,:,:)
  real(r8), allocatable, public :: pmc_draft(:,:,:,:)

  character(len=6), parameter :: draft_name(pmc_ndraft) = &
       (/ 'PMC_EU', 'PMC_DU', 'PMC_ED', 'PMC_DD' /)

contains

  subroutine pmc_phys_init()
    if (.not. allocated(pmc_exch)) then
       allocate(pmc_exch(pcols,pver,begchunk:endchunk))
       allocate(pmc_draft(pcols,pver,pmc_ndraft,begchunk:endchunk))
       call addfld('PMC_EX', (/ 'lev' /), 'A', 'Pa', &
            'Air mass exchanged with the layer below by turbulent mixing in a physics step')
       call addfld(draft_name(1), (/ 'lev' /), 'A', 'Pa', &
            'Dry air mass entrained into the deep updraft in a physics step')
       call addfld(draft_name(2), (/ 'lev' /), 'A', 'Pa', &
            'Dry air mass detrained from the deep updraft in a physics step')
       call addfld(draft_name(3), (/ 'lev' /), 'A', 'Pa', &
            'Dry air mass entrained into the deep downdraft in a physics step')
       call addfld(draft_name(4), (/ 'lev' /), 'A', 'Pa', &
            'Dry air mass detrained from the deep downdraft in a physics step')
    end if
    pmc_exch = 0._r8
    pmc_draft = 0._r8
  end subroutine pmc_phys_init

  subroutine pmc_phys_zero(lchnk)
    ! at the start of the physics step of chunk lchnk
    integer, intent(in) :: lchnk
    pmc_exch(:,:,lchnk) = 0._r8
    pmc_draft(:,:,:,lchnk) = 0._r8
  end subroutine pmc_phys_zero

  subroutine pmc_phys_set_conv(lchnk, icol, fac, eudp, dudp, eddp, dddp)
    ! Budgets of the drafts in a column, in units of which fac makes Pa per physics step.
    ! Where the convection scheme has cut off a flux, a budget can hold a small negative
    ! entrainment or detrainment; it is counted as its opposite.
    integer,  intent(in) :: lchnk, icol
    real(r8), intent(in) :: fac
    real(r8), intent(in) :: eudp(:), dudp(:), eddp(:), dddp(:)

    integer :: k

    if (.not. allocated(pmc_draft)) return
    do k = 1, pver
       pmc_draft(icol,k,1,lchnk) = fac*(max(eudp(k), 0._r8) + max(-dudp(k), 0._r8))
       pmc_draft(icol,k,2,lchnk) = fac*(max(dudp(k), 0._r8) + max(-eudp(k), 0._r8))
       pmc_draft(icol,k,3,lchnk) = fac*(max(eddp(k), 0._r8) + max(-dddp(k), 0._r8))
       pmc_draft(icol,k,4,lchnk) = fac*(max(dddp(k), 0._r8) + max(-eddp(k), 0._r8))
    end do
  end subroutine pmc_phys_set_conv

  subroutine pmc_phys_history(lchnk)
    ! at the end of the physics step of chunk lchnk
    integer, intent(in) :: lchnk

    integer :: i

    if (.not. allocated(pmc_draft)) return
    call outfld('PMC_EX', pmc_exch(:,:,lchnk), pcols, lchnk)
    do i = 1, pmc_ndraft
       call outfld(draft_name(i), pmc_draft(:,:,i,lchnk), pcols, lchnk)
    end do
  end subroutine pmc_phys_history

end module pmc_phys
