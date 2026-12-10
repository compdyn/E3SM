module pmc_phys

  ! PartMC coupling: column data that the physics hands to the particles in the
  ! dynamical core.
  !
  ! pmc_exch(icol,k,lchnk): the air mass per unit area, as a pressure (Pa), that the
  ! turbulent mixing of the aerosol (dropmixnuc) exchanged between layers k and k+1 of a
  ! column during the present physics step, summed over the sub-steps of the cloud
  ! physics. The particles of the dynamical core jump between the layers at the rates
  ! that this exchange gives (pmc_mix in pmc_particle_mod); p_d_coupling takes it there.

  use shr_kind_mod, only: r8 => shr_kind_r8
  use ppgrid,       only: pcols, pver, begchunk, endchunk

  implicit none
  private

  public :: pmc_phys_init, pmc_phys_zero

  real(r8), allocatable, public :: pmc_exch(:,:,:)

contains

  subroutine pmc_phys_init()
    if (.not. allocated(pmc_exch)) allocate(pmc_exch(pcols,pver,begchunk:endchunk))
    pmc_exch = 0._r8
  end subroutine pmc_phys_init

  subroutine pmc_phys_zero(lchnk)
    ! at the start of the physics step of chunk lchnk
    integer, intent(in) :: lchnk
    pmc_exch(:,:,lchnk) = 0._r8
  end subroutine pmc_phys_zero

end module pmc_phys
