! ------------------------------------------------------------------------------
! Copyright (C) 2006-2026 Mats Bentsen, Mehmet Ilicak, Aleksi Nummelin
!
! This file is part of BLOM.
!
! BLOM is free software: you can redistribute it and/or modify it under the
! terms of the GNU Lesser General Public License as published by the Free
! Software Foundation, either version 3 of the License, or (at your option)
! any later version.
!
! BLOM is distributed in the hope that it will be useful, but WITHOUT ANY
! WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
! FOR A PARTICULAR PURPOSE. See the GNU Lesser General Public License for
! more details.
!
! You should have received a copy of the GNU Lesser General Public License
! along with BLOM. If not, see <https://www.gnu.org/licenses/>.
! ------------------------------------------------------------------------------

module mod_temmin

  ! ------------------------------------------------------------------
  ! This module contains variables and procedures related to defining
  ! the lower bound of physical temperature values in isopycnic
  ! layers.
  ! ------------------------------------------------------------------

  use dimensions,    only: idm, jdm, kdm
  use mod_types,     only: r8
  use mod_xc,        only: ii, jj, kk, isp, ifp, ilp, lp, mnproc, nbdy
  use mod_pointtest, only: itest, jtest, ptest

  implicit none
  private

  real(r8), dimension(1-nbdy:idm+nbdy,1-nbdy:jdm+nbdy,kdm), public :: &
       temmin ! Minimum temperature allowed in an isopycnic layer
              ! [deg C].

  public :: settemmin

contains

  ! --- ------------------------------------------------------------------

  subroutine settemmin()

    ! ------------------------------------------------------------------
    ! Set minimum physical temperature values in isopycnic layers
    ! ------------------------------------------------------------------

    integer :: i,j,k,l

    ! Set temmin to a constant freezing temperature for all layers
    !$omp parallel do private(k,l,i)
    do j = 1,jj
      do k = 2,kk
        do l = 1,isp(j)
          do i = max(1,ifp(j,l)),min(ii,ilp(j,l))
            temmin(i,j,k) = -3.
          end do
        end do
      end do
    end do
    !$omp end parallel do

    if (mnproc == ptest) then
      write (lp,'(a/(6(i5,f8.3)))') 'minimum temperature values:', &
           (k,temmin(itest,jtest,k),k = 2,kk)
    end if

  end subroutine settemmin

end module mod_temmin
