! test_particle.f08
!
! Author: D. Younis
!         Unaffiliated
!
! Written: 10/2/2024
! Revised: 3/12/2025
!
! Usage: ./test <field amplitude, a0> <Lorentz factor, gamma_p0>

module part
use omp_lib

implicit none

integer, parameter, public :: sngl_t = selected_real_kind(6,37)
integer, parameter, public :: dble_t = selected_real_kind(15,307)
integer, parameter, public :: num = dble_t

type, public :: electron
    real(num) :: x, y, z
    real(num) :: px, py, pz
contains
    procedure :: init => electron_initialize
end type electron

type, public :: rk4_vars
    real(num) :: r(3), p(3), t
    real(num) :: x(4), y(4), z(4)
    real(num) :: px(4), py(4), pz(4)
end type rk4_vars

type, public :: pconst_cgs
    real(dble_t) :: c = 2.99792458d+10 ! speed of light (cm/s, exact)
    real(dble_t) :: e = 4.803204712570263d-10 ! elementary charge (statC, exact)
    real(dble_t) :: m_e = 9.1093837015d-28 ! electron mass (g, +/- 2.8d-37 g)
    real(dble_t) :: hbar = 1.0545718176461565d-27 ! reduced Planck constant (erg.s, exact)
    real(dble_t) :: alpha = 7.2973525693d-3 ! fine-structure constant (+/- 1.1d-12)
    real(dble_t) :: lambda_Compton = 2.42631023867d-10 ! Compton wavelength (cm, +/- 7.3d-20 cm)
end type pconst_cgs

interface operator (.cross.)
    module procedure cross
end interface

interface operator (.dot.)
    module procedure dot
end interface

contains

subroutine electron_initialize(self, r0, p0)
    class(electron), intent(inout) :: self
    real(num), intent(in) :: r0(3), p0(3)
    self%x = r0(1); self%y = r0(2); self%z = r0(3);
    self%px = p0(1); self%py = p0(2); self%pz = p0(3);
    return
end subroutine electron_initialize

function cross(a,b) result(v)
    real(num), intent(in) :: a(3), b(3)
    real(num) :: v(3)
    v(1) = a(2)*b(3) - a(3)*b(2)
    v(2) = a(3)*b(1) - a(1)*b(3)
    v(3) = a(1)*b(2) - a(2)*b(1)
end function cross

real(num) function dot(a,b)
    real(num), intent(in) :: a(3), b(3)
    dot = sum(a*b)
end function dot

real(num) function Norm(a)
    real(num), intent(in) :: a(3)
    Norm = sqrt(sum(a**2))
end function Norm

function linspace_d(a,b,dx) result(vec)
    implicit none
    real(num), intent(in) :: a, b
    real(num), intent(in) :: dx
    real(num), dimension(:), allocatable :: vec

    integer :: n, j

    n = nint((b-a)/dx) + 1
    allocate(vec(n))

    do j=1,n
        vec(j) = a + (j-1)*dx
    end do
    return
end function linspace_d

end module part


program main
    use part
    use omp_lib

    implicit none

    real(8), parameter :: pi = 4.d0*datan(1.d0)

    ! units: [length] = 1/k0, [mass] = m_e, [time] = 1/w0, [charge] = |e|
    real(num), parameter :: k0_=1.0_num, w0_=1.0_num, lam0_=2*pi ! wavenumber, frequency, wavelength
    ! do not modify the above line, it is for reference !

    real(num), parameter :: r0=5.*lam0_, kp=pi/(2*r0) ! spot size, transverse wavenumber
    real(num), parameter :: tau=3.d+2 ! pulse duration
    real(num) :: a0 ! normalized field amplitude
    character(len=64) :: a0_str, gamma_p0_str ! input starting a0, Lorentz factor
    real(num) :: gamma_p0

    real(num) :: dt, t_max
    real(num) :: dt_p_dot(3)
    real(num), allocatable :: t(:), out(:,:)

    type(electron) :: e
    type(rk4_vars) :: R
    type(pconst_cgs) :: C
    integer :: iu, it, nt, j, io(3)

    real(num), allocatable :: T_chi_e(:) ! tabulated quantum parameter
    real(num), allocatable :: T_F_RadReac(:) ! tabulated F_RadReac

    real(num) :: hbar_, w0_Hz, q_e
    real(num), parameter :: lam0_cm = 193.d-7 ! required to set hbar_ for quantum parameter (chi_e)
    hbar_ = C%hbar*(2*pi/lam0_cm)/C%m_e/C%c ! reduced Planck constant (dimensionless)
    w0_Hz = (2*pi*C%c)/lam0_cm ! central frequency
    q_e = sqrt(C%alpha*hbar_) ! charge in these units

    ! get normalized amplitude a0
    call get_command_argument(1,a0_str)
    read(a0_str,*) a0

    ! get starting Lorentz factor
    call get_command_argument(2,gamma_p0_str)
    read(gamma_p0_str,*) gamma_p0

    ! load tabulated data
    call load_tables(fx='Q-tab_chi_e.bin', fy='Q-tab_F_RadReac.bin')

    dt = 2.5d-4; t_max = (2*pi)*1.5d+2;
    t = linspace_d(0._num, t_max, dt); nt = size(t);

    call set_output_info(dt_out=5.d-2)
    print *, 'nt_prop:', nt
    print *, 'nt_save:', io(1)

    call e%init([0._num, 0._num, 0._num], [0._num, 0._num, -sqrt((gamma_p0**2)-1.)])

    print *, 'Lorentz gamma(t=0):', Lorentz([e%px,e%py,e%pz])
    print *, 'enrg(t=0):', 1.d-6*Lorentz([e%px,e%py,e%pz])*(C%m_e*1.d-3) &
        * (1.d-4*(C%c**2))/(1.d+1*C%e/C%c), ' MeV'

    do it=1,nt
        if (mod(it,io(2)) == 0) then
            call store_output_data(it)
            if (isnan(e%x)) then
                print *, 'NaN'
                call exit(1)
            end if
        end if

        ! compute RK4 coefficients
        do j=1,4
            select case (j)
            case (1)
                R%r = [e%x, e%y, e%z]
                R%p = [e%px, e%py, e%pz]
                R%t = t(it)
            case (2:3)
                R%r = [e%x + 0.5*R%x(j-1), e%y + 0.5*R%y(j-1), e%z + 0.5*R%z(j-1)]
                R%p = [e%px + 0.5*R%px(j-1), e%py + 0.5*R%py(j-1), e%pz + 0.5*R%pz(j-1)]
                R%t = t(it) + 0.5*dt
            case (4)
                R%r = [e%x + R%x(j-1), e%y + R%y(j-1), e%z + R%z(j-1)]
                R%p = [e%px + R%px(j-1), e%py + R%py(j-1), e%pz + R%pz(j-1)]
                R%t = t(it) + dt
            end select

            R%x(j) = dt*R%p(1)/Lorentz(R%p)
            R%y(j) = dt*R%p(2)/Lorentz(R%p)
            R%z(j) = dt*R%p(3)/Lorentz(R%p)
            dt_p_dot = dt*p_dot(R%r, R%p, R%t)
            R%px(j) = dt_p_dot(1)
            R%py(j) = dt_p_dot(2)
            R%pz(j) = dt_p_dot(3)
        end do

        ! dt-advance position & momentum
        e%x = e%x + (R%x(1) + 2*R%x(2) + 2*R%x(3) + R%x(4))/6.0
        e%y = e%y + (R%y(1) + 2*R%y(2) + 2*R%y(3) + R%y(4))/6.0
        e%z = e%z + (R%z(1) + 2*R%z(2) + 2*R%z(3) + R%z(4))/6.0
        e%px = e%px + (R%px(1) + 2*R%px(2) + 2*R%px(3) + R%px(4))/6.0
        e%py = e%py + (R%py(1) + 2*R%py(2) + 2*R%py(3) + R%py(4))/6.0
        e%pz = e%pz + (R%pz(1) + 2*R%pz(2) + 2*R%pz(3) + R%pz(4))/6.0
    end do

    open(newunit=iu, file='gam0-'//trim(adjustl(gamma_p0_str))//'.dat', &
        status='replace', form='unformatted')
    write(iu) out
    close(iu)
    call exit()

contains

! electron Lorentz factor
real(num) function Lorentz(p)
    real(num), intent(in) :: p(3)
    Lorentz = sqrt(1.+(p.dot.p))
end function Lorentz

! electron quantum parameter
real(num) function chi_e(r,p,t)
    real(num), intent(in) :: r(3), p(3), t
    real(num) :: v(3), E(3), B(3), t1(3), t2
    v = p/Lorentz(p)
    E = [Ex(r,t), Ey(r,t), Ez(r,t)]
    B = [Bx(r,t), By(r,t), Bz(r,t)]
    t1 = E + (v.cross.B)
    t2 = (v.dot.E)**2
    chi_e = hbar_*Lorentz(p)*sqrt((t1.dot.t1)-t2)
end function chi_e

! total force vector
function p_dot(r,p,t) result(F)
    real(num), intent(in) :: r(3), p(3), t
    real(num) :: F(3)
    F = F_Lorentz(r,p,t) + F_RadReac_Q(r,p,t)
end function p_dot

! Lorentz force
function F_Lorentz(r,p,t) result(F)
    real(num), intent(in) :: r(3), p(3), t
    real(num) :: F(3), v(3)
    v = p/Lorentz(p)
    F = -[Ex(r,t), Ey(r,t), Ez(r,t)] - (v.cross.[Bx(r,t), By(r,t), Bz(r,t)])
end function F_Lorentz

! L&L classical radiation-reaction force
function F_RadReac_C(r,p,t) result(F)
    real(num), intent(in) :: r(3), p(3), t
    real(num) :: F(3), v(3), temp(3)
    v = p/Lorentz(p)
    temp = [Ex(r,t), Ey(r,t), Ez(r,t)] + (v.cross.[Bx(r,t), By(r,t), Bz(r,t)])
    F = -(2/3.) * (q_e**2) * (Lorentz(p)**2) * v &
        * ((temp.dot.temp) - (v.dot.[Ex(r,t), Ey(r,t), Ez(r,t)])**2)
end function F_RadReac_C

! L&L tabulated quantum radiation-reaction force
function F_RadReac_Q(r,p,t) result(F)
    real(num), intent(in) :: r(3), p(3), t
    real(num) :: F(3), Fmag, chi_e_val, x(2), y(2)
    integer :: ix

    chi_e_val = chi_e(r,p,t)

    ! get index of nearest-neighbor (<) in look-up table
    ix = minloc(abs(T_chi_e-chi_e_val),1)
    if (T_chi_e(ix) >= chi_e_val) ix=ix-1

    ! fetch tabulated values
    x = [T_chi_e(ix), T_chi_e(ix+1)]
    y = [T_F_RadReac(ix), T_F_RadReac(ix+1)]

    ! interpolate rad. react. force
    Fmag = ((x(2)-chi_e_val)*y(1) + (chi_e_val-x(1))*y(2))/(x(2)-x(1))

    F = -abs(Fmag)*p/(Norm(p) + EPSILON(Fmag))
end function F_RadReac_Q

! field components (Z-Longitudinal, X/Y-Transverse)
real(num) function Ez(r,t)
    real(num), intent(in) :: r(3), t
    Ez = 0._num
end function Ez

real(num) function Ex(r,t)
    real(num), intent(in) :: r(3), t
    Ex = aEnv(r,t)*Ecos_v2(kp,r(1))*Ecos_v2(kp,r(2))*sin(t-r(3) + 0.5*pi)
end function Ex

real(num) function Ey(r,t)
    real(num), intent(in) :: r(3), t
    Ey = aEnv(r,t)*Esin_v2(kp,r(1))*Esin_v2(kp,r(2))*sin(t-r(3) + 0.5*pi)
end function Ey

real(num) function Bz(r,t)
    real(num), intent(in) :: r(3), t
    Bz = -2*aEnv(r,t)*kp*Ecos_v2(kp,r(1))*Esin_v2(kp,r(2))*cos(t-r(3) + 0.5*pi)
end function Bz

real(num) function Bx(r,t)
    real(num), intent(in) :: r(3), t
    Bx = -Ey(r,t)
end function Bx

real(num) function By(r,t)
    real(num), intent(in) :: r(3), t
    By = Ex(r,t)
end function By

! envelope functions
real(num) function aEnv(r,t)
    real(num), intent(in) :: r(3), t
    aEnv = a0*exp(-((t-r(3))/tau)**2)
end function aEnv

real(num) function Ecos(k,x)
    real(num), intent(in) :: k,x
    Ecos = cos(k*x)! * exp(-(k*x)**2)
end function Ecos

real(num) function Esin(k,x)
    real(num), intent(in) :: k,x
    Esin = sin(k*x)! * exp(-(k*x)**2)
end function Esin

real(num) function Ecos_v2(k,x)
    real(num), intent(in) :: k,x
    if (abs(x) < pi/k/2.) then; Ecos_v2 = cos(k*x);
    else; Ecos_v2 = 0._num; end if;
end function Ecos_v2

real(num) function Esin_v2(k,x)
    real(num), intent(in) :: k,x
    if (abs(x) < pi/k/2.) then; Esin_v2 = sin(k*x);
    else; Esin_v2 = 0._num; end if;
end function Esin_v2

! routines for data processing
subroutine load_tables(fx,fy)
    character(len=*), intent(in) :: fx,fy
    integer :: iu, ns
    ! tabulated electron quant. param. values
    open(newunit=iu, file=fx, &
        form='unformatted', access='stream')
    read(iu) ns
    allocate(T_chi_e(ns))
    read(iu) T_chi_e
    close(iu)
    ! tabulated rad. react. force (/m_e*c) (1/s) values
    open(newunit=iu, file=fy, &
        form='unformatted', access='stream')
    read(iu) ns
    allocate(T_F_RadReac(ns))
    read(iu) T_F_RadReac
    close(iu)
    T_F_RadReac = T_F_RadReac/w0_Hz ! (1/s) -> dimensionless
    return
end subroutine load_tables

subroutine set_output_info(dt_out)
    real(num), intent(in) :: dt_out ! output rate
    integer :: k
    ! io = [total number, frequency, current index] of saves
    io = [0, nint(dt_out/dt), 1]
    do k=1,nt
        if (mod(k,io(2)) == 0) io(1)=io(1)+1
    end do
    allocate(out(18,io(1)))
    return
end subroutine set_output_info

subroutine store_output_data(it)
    integer, intent(in) :: it
    out(1,io(3)) = t(it)
    out(2:4,io(3)) = [e%x, e%y, e%z]
    out(5:7,io(3)) = [e%px, e%py, e%pz]
    out(8,io(3)) = Ex([e%x,e%y,e%z], t(it))
    out(9:11,io(3)) = F_Lorentz([e%x,e%y,e%z], [e%px,e%py,e%pz], t(it))
    out(12:14,io(3)) = F_RadReac_C([e%x,e%y,e%z], [e%px,e%py,e%pz], t(it))
    out(15:17,io(3)) = F_RadReac_Q([e%x,e%y,e%z], [e%px,e%py,e%pz], t(it))
    out(18,io(3)) = chi_e([e%x,e%y,e%z], [e%px,e%py,e%pz], t(it))
    io(3) = io(3) + 1
    return
end subroutine store_output_data

! [Python script to read-in data]
! import numpy as np
! from scipy.io import FortranFile
!
! with FortranFile('/path/to/data.dat','r') as fi:
!     q = fi.read_reals(dtype='float64')
! q = q.reshape((q.shape[0]//18, 18)).T
!
! (t,x,y,z,px,py,pz,Ex,\\
!  Lx,Ly,Lz,RCx,RCy,RCz,RQx,RQy,RQz,chi_e) = (q[i,:] for i in range(q.shape[0]))

end program main
