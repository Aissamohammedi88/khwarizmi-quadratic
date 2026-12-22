module natan_kfs_q24_40_v3
use, intrinsic :: iso_fortran_env, only: int64
implicit none
private

public :: q24_40_t, u128_t, Q_OK, Q_OVERFLOW, Q_DOMAIN
public :: from_int, q_add, q_sub, q_half, q_mul, q_sqrt_o1
public :: solve_khwarizmi_q24_40, q_verify_residual

integer, parameter :: Q_OK = 0
integer, parameter :: Q_OVERFLOW = 1
integer, parameter :: Q_DOMAIN = 2

integer(int64), parameter :: FRAC_BITS = 40_int64
integer(int64), parameter :: MASK32 = int(z'00000000FFFFFFFF', int64)
integer(int64), parameter :: SIGN_BIT = ishft(1_int64, 63)

type :: q24_40_t
  integer(int64) :: raw = 0_int64
end type q24_40_t

type :: u128_t
  integer(int64) :: hi = 0_int64
  integer(int64) :: lo = 0_int64
end type u128_t

contains

pure function u64_lt(a, b) result(res)
  integer(int64), intent(in) :: a, b
  logical :: res
  res = ieor(a, SIGN_BIT) < ieor(b, SIGN_BIT)
end function u64_lt

pure function ge_u128(a, b) result(res)
  type(u128_t), intent(in) :: a, b
  logical :: res
  if (a%hi /= b%hi) then
    res = ieor(a%hi, SIGN_BIT) > ieor(b%hi, SIGN_BIT)
  else
    res = ieor(a%lo, SIGN_BIT) >= ieor(b%lo, SIGN_BIT)
  end if
end function ge_u128

pure function add_u128(a, b) result(r)
  type(u128_t), intent(in) :: a, b
  type(u128_t) :: r
  integer(int64) :: carry
  r%lo = a%lo + b%lo
  carry = merge(1_int64, 0_int64, u64_lt(r%lo, a%lo))
  r%hi = a%hi + b%hi + carry
end function add_u128

pure function sub_u128(a, b) result(r)
  type(u128_t), intent(in) :: a, b
  type(u128_t) :: r
  integer(int64) :: borrow
  borrow = merge(1_int64, 0_int64, u64_lt(a%lo, b%lo))
  r%lo = a%lo - b%lo
  r%hi = a%hi - b%hi - borrow
end function sub_u128

pure function from_int(v, status) result(q)
  integer(int64), intent(in) :: v
  integer, intent(out) :: status
  type(q24_40_t) :: q
  integer(int64), parameter :: MAX_INT = ishft(huge(0_int64), -int(FRAC_BITS))

  if (v > MAX_INT .or. v < -MAX_INT - 1_int64) then
    status = Q_OVERFLOW
    q%raw = 0_int64
  else
    status = Q_OK
    q%raw = ishft(v, int(FRAC_BITS))
  end if
end function from_int

pure function q_add(x, y, status) result(z)
  type(q24_40_t), intent(in) :: x, y
  integer, intent(out) :: status
  type(q24_40_t) :: z

  if ((y%raw > 0_int64 .and. x%raw > huge(0_int64) - y%raw) .or. &
      (y%raw < 0_int64 .and. x%raw < -huge(0_int64) - 1_int64 - y%raw)) then
    status = Q_OVERFLOW
    z%raw = 0_int64
  else
    status = Q_OK
    z%raw = x%raw + y%raw
  end if
end function q_add

pure function q_sub(x, y, status) result(z)
  type(q24_40_t), intent(in) :: x, y
  integer, intent(out) :: status
  type(q24_40_t) :: z

  if ((y%raw < 0_int64 .and. x%raw > huge(0_int64) + y%raw) .or. &
      (y%raw > 0_int64 .and. x%raw < -huge(0_int64) - 1_int64 + y%raw)) then
    status = Q_OVERFLOW
    z%raw = 0_int64
  else
    status = Q_OK
    z%raw = x%raw - y%raw
  end if
end function q_sub

pure function q_half(x) result(z)
  type(q24_40_t), intent(in) :: x
  type(q24_40_t) :: z
  z%raw = ishft(x%raw, -1)
end function q_half

! Précondition : 0 <= a, b <= huge(0_int64)
pure function mul_u64(a, b) result(r)
  integer(int64), intent(in) :: a, b
  type(u128_t) :: r
  integer(int64) :: a0, a1, b0, b1
  integer(int64) :: p00, p01, p10, p11, mid1, mid2

  a0 = iand(a, MASK32); a1 = shiftr(a, 32)
  b0 = iand(b, MASK32); b1 = shiftr(b, 32)

  p00 = a0 * b0
  p01 = a0 * b1
  p10 = a1 * b0
  p11 = a1 * b1

  mid1 = shiftr(p00, 32) + iand(p01, MASK32) + iand(p10, MASK32)
  mid2 = shiftr(mid1, 32) + shiftr(p01, 32) + shiftr(p10, 32)

  r%lo = ior(iand(p00, MASK32), ishft(iand(mid1, MASK32), 32))
  r%hi = p11 + mid2
end function mul_u64

pure function q_mul(x, y, status) result(z)
  type(q24_40_t), intent(in) :: x, y
  integer, intent(out) :: status
  type(q24_40_t) :: z
  type(u128_t) :: prod
  integer(int64) :: ax, ay, mag
  logical :: neg

  if (x%raw == 0_int64 .or. y%raw == 0_int64) then
    status = Q_OK; z%raw = 0_int64; return
  end if
  if (x%raw == -huge(0_int64) - 1_int64 .or. y%raw == -huge(0_int64) - 1_int64) then
    status = Q_OVERFLOW; z%raw = 0_int64; return
  end if

  neg = (x%raw < 0_int64) .neqv. (y%raw < 0_int64)
  ax = abs(x%raw)
  ay = abs(y%raw)

  prod = mul_u64(ax, ay)
  if (prod%hi >= ishft(1_int64, 39)) then
    status = Q_OVERFLOW; z%raw = 0_int64; return
  end if

  mag = ior(shiftr(prod%lo, 40), ishft(prod%hi, 24))
  z%raw = merge(-mag, mag, neg)
  status = Q_OK
end function q_mul

! Racine carrée entière 128 bits en O(1) (63 itérations bornées, zéro FPU, retenue exacte)
pure function isqrt_u128(x) result(res)
  type(u128_t), intent(in) :: x
  integer(int64) :: res
  type(u128_t) :: rem, base, bit_u, trial
  integer :: k

  rem = x
  res = 0_int64
  do k = 62, 0, -1
    if (2*k >= 64) then
      bit_u%hi = ishft(1_int64, 2*k - 64)
      bit_u%lo = 0_int64
    else
      bit_u%hi = 0_int64
      bit_u%lo = ishft(1_int64, 2*k)
    end if

    if (k + 1 >= 64) then
      base%hi = ishft(res, k + 1 - 64)
      base%lo = 0_int64
    else
      base%hi = shiftr(res, 63 - k)
      base%lo = ishft(res, k + 1)
    end if

    trial = add_u128(base, bit_u)
    if (ge_u128(rem, trial)) then
      rem = sub_u128(rem, trial)
      res = ior(res, ishft(1_int64, k))
    end if
  end do
end function isqrt_u128

pure function q_sqrt_o1(x, status) result(z)
  type(q24_40_t), intent(in) :: x
  integer, intent(out) :: status
  type(q24_40_t) :: z
  type(u128_t) :: scaled

  if (x%raw < 0_int64) then
    status = Q_DOMAIN; z%raw = 0_int64; return
  end if
  if (x%raw == 0_int64) then
    status = Q_OK; z%raw = 0_int64; return
  end if

  scaled%hi = shiftr(x%raw, 24)
  scaled%lo = ishft(x%raw, 40)

  z%raw = isqrt_u128(scaled)
  status = Q_OK
end function q_sqrt_o1

subroutine solve_khwarizmi_q24_40(p_int, q_int, r_neg, r_pos, status)
  integer(int64), intent(in) :: p_int, q_int
  type(q24_40_t), intent(out) :: r_neg, r_pos
  integer, intent(out) :: status
  type(q24_40_t) :: p, q, half_p, sq_half_p, rhs, root, zero, neg_half_p

  p = from_int(p_int, status); if (status /= Q_OK) return
  q = from_int(q_int, status); if (status /= Q_OK) return
  zero = from_int(0_int64, status); if (status /= Q_OK) return

  half_p = q_half(p)
  sq_half_p = q_mul(half_p, half_p, status); if (status /= Q_OK) return
  rhs = q_add(q, sq_half_p, status); if (status /= Q_OK) return
  root = q_sqrt_o1(rhs, status); if (status /= Q_OK) return

  neg_half_p = q_sub(zero, half_p, status); if (status /= Q_OK) return
  r_neg = q_sub(neg_half_p, root, status); if (status /= Q_OK) return
  r_pos = q_sub(root, half_p, status)
end subroutine solve_khwarizmi_q24_40

pure function q_verify_residual(p_int, q_int, x, status) result(res)
  integer(int64), intent(in) :: p_int, q_int
  type(q24_40_t), intent(in) :: x
  integer, intent(out) :: status
  type(q24_40_t) :: res, p, q, x2, px, lhs

  p = from_int(p_int, status); if (status /= Q_OK) return
  q = from_int(q_int, status); if (status /= Q_OK) return
  x2 = q_mul(x, x, status); if (status /= Q_OK) return
  px = q_mul(p, x, status); if (status /= Q_OK) return
  lhs = q_add(x2, px, status); if (status /= Q_OK) return
  res = q_sub(lhs, q, status)
end function q_verify_residual

end module natan_kfs_q24_40_v3
