program test_natan_kfs_v3
use, intrinsic :: iso_fortran_env, only: int64
use natan_kfs_q24_40_v3
implicit none

type(q24_40_t) :: r1, r2, res1, res2, neg_one, s_err
integer :: st

! 1) Cas historique x² + 10x = 39
call solve_khwarizmi_q24_40(10_int64, 39_int64, r1, r2, st)
if (st /= Q_OK) error stop 'Echec solve (10, 39)'
res1 = q_verify_residual(10_int64, 39_int64, r1, st)
if (st /= Q_OK .or. res1%raw /= 0_int64) error stop 'Residu non nul sur x1'
res2 = q_verify_residual(10_int64, 39_int64, r2, st)
if (st /= Q_OK .or. res2%raw /= 0_int64) error stop 'Residu non nul sur x2'

! 2) Cas domaine negatif sur sqrt
neg_one = from_int(-1_int64, st)
s_err = q_sqrt_o1(neg_one, st)
if (st /= Q_DOMAIN) error stop 'Q_DOMAIN non detecte sur sqrt(-1)'

! 3) Cas overflow attendu sur from_int
s_err = from_int(10000000_int64, st)
if (st /= Q_OVERFLOW) error stop 'Q_OVERFLOW non detecte sur from_int'

write(*, '(a, i0, a, i0)') 'PASS (10,39): x1=', shiftr(r1%raw, 40), ', x2=', shiftr(r2%raw, 40)
write(*, '(a)') 'PASS: residus exacts = 0, Q_DOMAIN et Q_OVERFLOW verifies.'
end program test_natan_kfs_v3
