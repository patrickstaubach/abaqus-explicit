program bench_hypo
  implicit none
  integer :: ntens, nprops, nstatv, noel
  integer :: i, iterations, count, rate
  real(8) :: T(3,3), D(3,3), props(15), statev(20)
  real(8) :: DDSDDE(6,6), doth(3,3)
  real(8) :: sumout

  ntens = 6
  nprops = 15
  nstatv = 1 + ntens
  noel = 1

  ! initialize tensors
  T = 0.0d0
  D = 0.0d0
  props = 0.0d0
  statev = 0.0d0

  ! sample values (simple plausible defaults)
  props(1) = 0.5235987755982988d0  ! 30 deg in rad
  props(2) = 0.3d0
  props(3) = 100.0d0
  props(4) = 0.5d0
  props(5) = 0.6d0
  props(6) = 0.7d0
  props(7) = 0.8d0
  props(8) = 1.0d0
  props(9) = 1.0d0
  props(10)= 1.0d0
  props(11)= 1.0d0
  props(12)= 0.1d0
  props(13)= 0.5d0
  props(14)= 1.0d0
  props(15)= 2.0d0

  ! set a small stress tensor
  T(1,1) = -10.0d0
  T(2,2) = -10.0d0
  T(3,3) = -10.0d0
  T(1,2) = 0.0d0
  T(1,3) = 0.0d0
  T(2,3) = 0.0d0

  ! small strain increment
  D(1,1) = -1.0d-6
  D(2,2) = -1.0d-6
  D(3,3) = -1.0d-6

  statev(1) = 0.65d0  ! epor

  iterations = 20000

  call system_clock(count, rate)

  do i = 1, iterations
    call hypoStiff(T, ntens, props, nprops, D, statev, nstatv, DDSDDE, doth, noel)
    sumout = sum(DDSDDE)
  end do

  call system_clock(count)

  write(*,'(A,I0,A,I0,A)') 'Iterations=', iterations, ', clock ticks=', count, ', rate=', rate
  write(*,'(A,F12.6)') 'sumout=', sumout

end program bench_hypo
