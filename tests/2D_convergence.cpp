#include <meep.hpp>
using namespace meep;
#include "config.h"
using std::complex;

const double diameter = 0.8;
const double r = diameter * 0.5;

// square lattice (period 1) of air holes in a dielectric, centered on the cell center.
// This is called many times during subpixel averaging, so keep it cheap.
double holey_2d(const vec &xx) {
  static const vec center = vol2d(2.0, 1.0, 100.0).center();
  double px = xx.x() - center.x(), py = xx.y() - center.y();
  while (px < -0.5)
    px += 1.0;
  while (px > 0.5)
    px -= 1.0;
  while (py < -0.5)
    py += 1.0;
  while (py > 0.5)
    py -= 1.0;
  if (fabs(px * px + py * py) < r * r - 1e-12) return 1.0;
  return 12.0;
}

double holey_shifted_2d(const vec &xx) { return holey_2d(xx + vec(pi * 0.01, 3 - pi) * 0.5); }

double get_the_freq(std::vector<complex<double> > &mon_data, double dt) {
  const int maxbands = 8;
  std::vector<complex<double> > amps(maxbands);
  std::vector<double> freq_re(maxbands), freq_im(maxbands);
  int num = do_harminv(mon_data.data(), int(mon_data.size()), dt, 0.15, 0.20, maxbands, amps.data(),
                       freq_re.data(), freq_im.data(), NULL);
  if (!num) return 0.0;
  double best_amp = abs(amps[0]), best_freq = fabs(freq_re[0]);
  for (int i = 1; i < num; i++)
    if (abs(amps[i]) > best_amp && fabs(freq_im[i] / freq_re[i]) < 0.002) {
      best_amp = abs(amps[i]);
      best_freq = fabs(freq_re[i]);
    }
  return best_freq;
}

double freq_at_resolution(double e(const vec &), double a, component c, double beta) {
  const grid_volume gv = vol2d(2.0, 1.0, a);
  structure s(gv, e);
  s.set_epsilon(e);

  fields f(&s, 0, beta);
  f.use_real_fields();
  f.use_bloch(vec(0, 0));
  f.add_point_source(c, 0.18, 2.5, 0.0, 6.0, vec(0.5, 0.5), 1.0);
  f.add_point_source(c, 0.18, 2.5, 0.0, 6.0, vec(1.5, 0.5), -1.0);

  while (f.time() <= f.last_source_time() + 10.0)
    f.step();
  const double fourier_timesteps = 3000.0;
  const double ttot = fourier_timesteps / a + f.time();
  std::vector<complex<double> > mon_data;
  while (f.time() <= ttot) {
    f.step();
    mon_data.push_back(f.get_field(c, vec(0.52, 0.97)));
  }
  const double freq = get_the_freq(mon_data, f.dt);
  return freq;
}

void check_convergence(component c, double best_guess, double beta) {
  const double amin = 5.0, amax = 30.0, adelta = 5.0;

  master_printf("Checking convergence for %s field...\n", component_name(c));
  if (beta != 0) master_printf("... using exp(i beta z) z-dependence with beta=%g\n", beta);
  if (best_guess) master_printf("(The correct frequency should be %g.)\n", best_guess);

  for (double a = amax; a >= amin; a -= adelta) {
    const double freq = freq_at_resolution(holey_2d, a, c, beta);
    const double freq_shifted = freq_at_resolution(holey_shifted_2d, a, c, beta);

    // Initialize best guess at the correct freq.
    if (!best_guess) {
      best_guess = freq + 0.5 * (freq_shifted - freq);
      master_printf("The frequency is approximately %g\n", best_guess);
    }
    else {
      master_printf("frequency for a=%g is %g, %g (shifted), %g (mean)\n", a, freq, freq_shifted,
                    0.5 * (freq + freq_shifted));
      master_printf("Unshifted freq error is %g/%g/%g\n", (freq - best_guess) * a * a, a, a);
      if (fabs(freq - best_guess) * a * a > 0.4)
        meep::abort("Frequency doesn't converge properly with a.\n");
      master_printf("Shifted freq error is %g/%g/%g\n", (freq_shifted - best_guess) * a * a, a, a);
      if (fabs(freq_shifted - best_guess) * a * a > 0.4)
        meep::abort("Frequency doesn't converge properly with a.\n");
    }

    // Check frequency difference...
    master_printf("Frequency difference with a of %g is %g/%g/%g\n", a,
                  (freq - freq_shifted) * a * a, a, a);
    if (fabs(freq - freq_shifted) * a * a > 0.4)
      meep::abort("Frequency difference = doesn't converge properly with a.\n");
  }
  master_printf("Passed 2D resolution convergence test for %s!\n", component_name(c));
}

int main(int argc, char **argv) {
  initialize mpi(argc, argv);
  verbosity = 0;
#ifdef HAVE_HARMINV
  master_printf("Running holes square-lattice resolution convergence test.\n");
  check_convergence(Ey, 0.179944, 0); // from MPB; correct to >= 4 dec. places
  // check_convergence(Ez, 0.166998, 0);  // from MPB; correct to >= 4 dec. places
  check_convergence(Ez, 0.173605, .1); // from MPB; correct to >= 4 dec. places
#endif
  return 0;
}
