!> Exact linear dispersion relation for the Rayleigh-Plateau instability.
!>
!> Fortran counterpart of python/dispersion.py, and a generalisation of the solver's own utility NS_fluids_lib/run2d/rayleigh_capillary_growth.F90, which implements the inviscid Rayleigh (1878) result quoted in Popinet (2009) section 6.5.
!>
!> For an axisymmetric liquid column of radius r0, density rho and surface tension sigma, perturbed as r(z,t) = r0 + eps exp(s t) cos(k z),
!>
!> s^2 = (sigma/(rho r0^3)) * x * I1(x)/I0(x) * (1 - x^2),   x = k r0
!>
!> unstable for x < 1, peaking at x ~= 0.697 (lambda ~= 9.02 r0).
!>
!> The modified Bessel functions use the same truncated power series as the original .F90 so this module reproduces it bit for bit; test_dispersion checks that claim against an independent continued-fraction evaluation.
module dispersion_mod
   use, intrinsic :: iso_fortran_env, only: dp => real64
   use util_mod, only: nan_value
   implicit none
   private

   public :: dp
   public :: mod_bessel_i, growth_rate, growth_rate_squared
   public :: growth_rate_viscous, growth_rate_viscous_exact, ohnesorge
   public :: growth_rate_two_fluid_inviscid, bessel_i1_over_i0
   public :: bessel_k1_over_k0, viscous_residual
   public :: most_unstable_wavenumber, most_unstable_wavelength
   public :: box_length_for_mode

   real(dp), parameter, public :: PI = 3.141592653589793238462643383279502884_dp

contains

   !> Modified Bessel function of the first kind, I_n(x), n >= 0.
   !>
   !> Truncated power series, matching mod_bessel_first_kind in rayleigh_capillary_growth.F90: I_n(x) = sum_{m=0}^{M} (x/2)^{n+2m} / (m! (m+n)!), with at most 100 terms.
   !>
   !> The sum now stops once a term falls below a quarter of the unit roundoff of the partial sum. Such a term cannot change the sum under round-to-nearest, and every later term is smaller still, so the result is bit for bit the one of the full 100-term loop; what changes is that the factorials are no longer carried to i = 98 and beyond, where m! (m+n)! overflowed to Inf. That overflow was harmless (the term became zero) but it raised the IEEE overflow flag and aborted any build compiled with -ffpe-trap=overflow.
   pure function mod_bessel_i(x, n) result(val)
      real(dp), intent(in) :: x
      integer,  intent(in) :: n
      real(dp) :: val
      real(dp) :: m_fact, mpn_fact, xpower, term
      integer  :: i

      m_fact = 1.0_dp
      mpn_fact = 1.0_dp
      do i = 1, n
         mpn_fact = mpn_fact * real(i, dp)
      end do

      xpower = (0.5_dp * x) ** n
      val = 0.0_dp
      do i = 0, 100
         if (i > 0) then
            m_fact = m_fact * real(i, dp)
            mpn_fact = mpn_fact * real(i + n, dp)
            xpower = xpower * x * x / 4.0_dp
         end if
         term = xpower / (m_fact * mpn_fact)
         val = val + term
         if (i > 0 .and. term <= 0.25_dp * epsilon(1.0_dp) * abs(val)) exit
      end do
   end function mod_bessel_i

   !> s^2(k); negative in the stable band x > 1 (oscillatory, not growing).
   pure function growth_rate_squared(k, r0, sigma, rho) result(s2)
      real(dp), intent(in) :: k, r0, sigma, rho
      real(dp) :: s2, x, i0, i1

      x = k * r0
      if (x <= 0.0_dp) then
         s2 = 0.0_dp
         return
      end if
      i0 = mod_bessel_i(x, 0)
      i1 = mod_bessel_i(x, 1)
      s2 = sigma * i1 * x * (1.0_dp - x * x) / (rho * r0**3 * i0)
   end function growth_rate_squared

   !> Inviscid growth rate; zero rather than imaginary in the stable band.
   pure function growth_rate(k, r0, sigma, rho) result(s)
      real(dp), intent(in) :: k, r0, sigma, rho
      real(dp) :: s, s2

      s2 = growth_rate_squared(k, r0, sigma, rho)
      s = merge(sqrt(s2), 0.0_dp, s2 > 0.0_dp)
   end function growth_rate

   !> Ohnesorge number Oh = mu / sqrt(rho sigma r0).
   pure function ohnesorge(mu, rho, sigma, r0) result(oh)
      real(dp), intent(in) :: mu, rho, sigma, r0
      real(dp) :: oh
      oh = mu / sqrt(rho * sigma * r0)
   end function ohnesorge

   !> APPROXIMATE viscous growth rate (Weber-type, low Ohnesorge number).
   !>
   !> Solves s^2 + 3 nu k^2 s - s_inviscid^2 = 0 for its larger root, with the exact inviscid s_inviscid^2 (Rayleigh, I_1/I_0 kept). This is the long-wave viscous correction of Weber, the form of eq:3_longwave in the dissertation, and NOT Chandrasekhar's full viscous relation; that one is growth_rate_viscous_exact below, which the drivers now use as the viscous benchmark. The two agree closely at the Ohnesorge numbers of this study, which is why this cheaper form is kept for planning run lengths in make_inputs_mod.
   !>
   !> In the stable band, x > 1, s_inviscid^2 < 0 and the function returns the real part of the least-damped root, which is NEGATIVE: -a + sqrt(a^2 + s2) while the discriminant is positive, and -a once it turns negative (a damped oscillation). The previous comment said the result was clamped at zero, which it never was.
   pure function growth_rate_viscous(k, r0, sigma, rho, mu) result(s)
      real(dp), intent(in) :: k, r0, sigma, rho, mu
      real(dp) :: s, nu, a, s2, disc

      nu = mu / rho
      s2 = growth_rate_squared(k, r0, sigma, rho)
      a = 1.5_dp * nu * k * k
      disc = max(a * a + s2, 0.0_dp)
      s = -a + sqrt(disc)
   end function growth_rate_viscous

   !> I_1(z)/I_0(z) for z > 0, by backward recurrence of the ratio continued fraction I_{n+1}/I_n = 1 / (2(n+1)/z + I_{n+2}/I_{n+1}).
   !>
   !> The ratio of the two functions is all the viscous relation needs, and computing it directly avoids the power series, which loses accuracy and overflows at the large arguments l = sqrt(x^2 + s/Oh) reached at small Ohnesorge number. Backward recurrence of this ratio is stable because I_n is the minimal solution of the recurrence. The starting depth grows with z; at z = 0.7 the result agrees with the power series to round-off, and test_dispersion checks it across 0 < z < 200.
   pure function bessel_i1_over_i0(z) result(q)
      real(dp), intent(in) :: z
      real(dp) :: q
      integer :: n, nstart
      if (z <= 0.0_dp) then
         q = 0.0_dp; return
      end if
      nstart = 60 + 2 * int(min(z, 1.0e6_dp))
      q = 0.0_dp
      do n = nstart, 0, -1
         q = 1.0_dp / (2.0_dp * real(n + 1, dp) / z + q)
      end do
   end function bessel_i1_over_i0

   !> Residual of Chandrasekhar's viscous dispersion relation for a liquid column in a passive ambient, in units of the capillary time sqrt(rho r0^3 / sigma), in which the kinematic viscosity equals Oh.
   !>
   !> Chandrasekhar, Hydrodynamic and Hydromagnetic Stability (1961), ch. XII, eqs. (158), (159) and (89); dissertation eq:3_chandra. Written with q(z) = I_1(z)/I_0(z) only, using I_1'(z)/I_1(z) = 1/q(z) - 1/z and hence I_1'(x)/I_0(x) = 1 - q(x)/x:
   !>
   !>   s^2 + 2 Oh x^2 s [ (1 - q(x)/x) - 2 x l/(x^2 + l^2) q(x) (1/q(l) - 1/l) ] = (l^2 - x^2)/(l^2 + x^2) x (1 - x^2) q(x),   l^2 = x^2 + s/Oh.
   !>
   !> This is the same form as dispersion.growth_rate_viscous_exact in the Python tree. As Oh -> 0 it reduces to the Rayleigh relation.
   pure function viscous_residual(s, x, oh) result(f)
      real(dp), intent(in) :: s, x, oh
      real(dp) :: f, l, qx, ql, bracket
      l = sqrt(x * x + s / oh)
      qx = bessel_i1_over_i0(x)
      ql = bessel_i1_over_i0(l)
      bracket = (1.0_dp - qx / x) &
              - (2.0_dp * x * l / (x * x + l * l)) * qx * (1.0_dp / ql - 1.0_dp / l)
      f = s * s + 2.0_dp * oh * x * x * s * bracket &
        - ((l * l - x * x) / (l * l + x * x)) * x * (1.0_dp - x * x) * qx
   end function viscous_residual

   !> EXACT viscous growth rate (Chandrasekhar), by bisection on viscous_residual.
   !>
   !> The inviscid rate bounds the root from above, since viscosity can only retard the capillary instability, and zero bounds it from below in the unstable band, so a bracket always exists and no starting guess is needed. Bisection is used for its guarantee rather than its speed: 200 halvings take the bracket below round-off, and the routine is called a handful of times per analysis. Returned in the same units as growth_rate. In the stable band (x >= 1) there is no growing root and 0 is returned; NaN is returned if the bracket fails, which would mean the relation was evaluated outside its range of validity.
   function growth_rate_viscous_exact(k, r0, sigma, rho, mu) result(s)
      real(dp), intent(in) :: k, r0, sigma, rho, mu
      real(dp) :: s
      real(dp) :: x, oh, t_c, lo, hi, mid, flo, fmid, upper
      integer :: it

      x = k * r0
      s = 0.0_dp
      if (x <= 0.0_dp .or. x >= 1.0_dp) return
      t_c = sqrt(rho * r0**3 / sigma)
      oh = ohnesorge(mu, rho, sigma, r0)
      upper = sqrt(x * (1.0_dp - x * x) * bessel_i1_over_i0(x))
      if (oh <= 0.0_dp) then
         s = upper / t_c; return
      end if

      ! The lower end of the bracket is raised until the residual there is negative. Very close to s = 0 the bracket term of the residual is a difference of nearly equal quantities, and at large Oh rounding can make the residual positive at a tiny s although the true value is negative; a fixed lower end of 1e-14 * upper then had both ends of the same sign and returned NaN (for x >= 0.97 at Oh = 10, x >= 0.25 at Oh = 100).
      hi = upper
      lo = 1.0e-14_dp * upper
      flo = viscous_residual(lo, x, oh)
      do while (flo >= 0.0_dp .and. lo < 0.1_dp * hi)
         lo = 10.0_dp * lo
         flo = viscous_residual(lo, x, oh)
      end do
      if (flo * viscous_residual(hi, x, oh) > 0.0_dp) then
         s = nan_value(); return
      end if
      do it = 1, 200
         mid = 0.5_dp * (lo + hi)
         fmid = viscous_residual(mid, x, oh)
         if (flo * fmid <= 0.0_dp) then
            hi = mid
         else
            lo = mid; flo = fmid
         end if
         if (hi - lo <= 4.0_dp * epsilon(1.0_dp) * hi) exit
      end do
      s = 0.5_dp * (lo + hi) / t_c
   end function growth_rate_viscous_exact

   !> K_1(x)/K_0(x) for 0 < x <= 2, from the ascending series of Abramowitz and Stegun 9.6.13 (K_0) and 9.6.11 (K_1).
   !>
   !> Only the unstable band x < 1 is needed. Outside x <= 2 the series loses accuracy and the function returns NaN rather than a wrong number.
   function bessel_k1_over_k0(x) result(rk)
      real(dp), intent(in) :: x
      real(dp) :: rk
      real(dp), parameter :: EULER = 0.57721566490153286060651209_dp
      real(dp) :: q, term0, term1, k0, k1, psi1, psi2, lg
      integer :: m

      if (x <= 0.0_dp .or. x > 2.0_dp) then
         rk = nan_value(); return
      end if
      q = 0.25_dp * x * x
      lg = log(0.5_dp * x)
      ! K_0 = -(ln(x/2) + gamma) I_0 + sum_m q^m/(m!)^2 H_m,  H_m harmonic number.
      ! K_1 = 1/x + ln(x/2) I_1 - (x/4) sum_m [psi(m+1) + psi(m+2)] q^m/(m!(m+1)!)
      k0 = -(lg + EULER) * mod_bessel_i(x, 0)
      k1 = 1.0_dp / x + lg * mod_bessel_i(x, 1)
      term0 = 1.0_dp                          ! q^m/(m!)^2
      term1 = 1.0_dp                          ! q^m/(m!(m+1)!)
      psi1 = -EULER                           ! psi(m+1)
      psi2 = 1.0_dp - EULER                   ! psi(m+2)
      do m = 0, 60
         if (m > 0) then
            term0 = term0 * q / real(m * m, dp)
            term1 = term1 * q / real(m * (m + 1), dp)
            psi1 = psi1 + 1.0_dp / real(m, dp)
            psi2 = psi2 + 1.0_dp / real(m + 1, dp)
            k0 = k0 + term0 * (psi1 + EULER)  ! H_m = psi(m+1) + gamma
         end if
         k1 = k1 - 0.25_dp * x * (psi1 + psi2) * term1
         if (m > 0 .and. term1 < epsilon(1.0_dp) * 1.0e-3_dp) exit
      end do
      rk = k1 / k0
   end function bessel_k1_over_k0

   !> Inviscid growth rate with an ambient fluid of density rho_outer.
   !>
   !> Potential flow inside and outside the column, the outer disturbance decaying as K_0(kr), gives s^2 t_c^2 = x (1 - x^2) / [ I_0(x)/I_1(x) + (rho_outer/rho) K_0(x)/K_1(x) ]. The decks carry an ambient phase of density 1.225e-3 against a column of density 1, and the single-fluid relation omits it; this quantifies the omission. The ambient adds inertia and so always lowers the rate. Same form as dispersion.growth_rate_two_fluid_inviscid in the Python tree. Zero in the stable band and at k = 0.
   function growth_rate_two_fluid_inviscid(k, r0, sigma, rho, rho_outer) &
         result(s)
      real(dp), intent(in) :: k, r0, sigma, rho, rho_outer
      real(dp) :: s, x, t_c, s2
      x = k * r0
      s = 0.0_dp
      if (x <= 0.0_dp .or. x >= 1.0_dp) return
      t_c = sqrt(rho * r0**3 / sigma)
      s2 = x * (1.0_dp - x * x) / (1.0_dp / bessel_i1_over_i0(x) &
           + (rho_outer / rho) / bessel_k1_over_k0(x))
      s = sqrt(max(s2, 0.0_dp)) / t_c
   end function growth_rate_two_fluid_inviscid

   !> Fastest-growing wavenumber, by dense sampling plus parabolic refinement.
   subroutine most_unstable_wavenumber(r0, sigma, rho, k_max, s_max)
      real(dp), intent(in)  :: r0, sigma, rho
      real(dp), intent(out) :: k_max, s_max
      integer,  parameter   :: n = 200001
      real(dp) :: x, k, s, dk, y0, y1, y2, denom, delta
      real(dp) :: kbest, sbest, kprev, sprev, kprev2, sprev2
      integer  :: i

      kbest = 0.0_dp; sbest = -1.0_dp
      kprev = 0.0_dp; sprev = 0.0_dp
      kprev2 = 0.0_dp; sprev2 = 0.0_dp
      y0 = 0.0_dp; y1 = 0.0_dp; y2 = 0.0_dp
      dk = (1.0_dp / r0) / real(n - 1, dp)

      do i = 1, n
         x = real(i - 1, dp) / real(n - 1, dp)
         if (x <= 0.0_dp) x = 1.0e-9_dp
         k = x / r0
         s = growth_rate(k, r0, sigma, rho)
         if (s > sbest) then
            sbest = s
            kbest = k
            ! remember the bracketing samples for the parabolic refinement
            y0 = sprev2; y1 = sprev; y2 = s
         end if
         kprev2 = kprev; sprev2 = sprev
         kprev = k;      sprev = s
      end do

      ! Parabolic vertex through the three samples around the discrete max. y1 here is the sample just before the max, so shift accordingly.
      y0 = growth_rate(max(kbest - dk, 1.0e-12_dp), r0, sigma, rho)
      y1 = sbest
      y2 = growth_rate(min(kbest + dk, 1.0_dp / r0), r0, sigma, rho)
      denom = y0 - 2.0_dp * y1 + y2
      if (abs(denom) > 0.0_dp) then
         delta = 0.5_dp * (y0 - y2) / denom
      else
         delta = 0.0_dp
      end if

      k_max = kbest + delta * dk
      s_max = growth_rate(k_max, r0, sigma, rho)
   end subroutine most_unstable_wavenumber

   !> Wavelength of the fastest-growing mode.
   function most_unstable_wavelength(r0, sigma, rho) result(lam)
      real(dp), intent(in) :: r0, sigma, rho
      real(dp) :: lam, k_max, s_max
      call most_unstable_wavenumber(r0, sigma, rho, k_max, s_max)
      lam = 2.0_dp * PI / k_max
   end function most_unstable_wavelength

   !> Axial box length holding exactly n wavelengths of wavenumber k.
   pure function box_length_for_mode(k, n) result(L)
      real(dp), intent(in) :: k
      integer,  intent(in) :: n
      real(dp) :: L
      L = 2.0_dp * PI * real(n, dp) / k
   end function box_length_for_mode

end module dispersion_mod
