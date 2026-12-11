/**
# Poiseuille flow in a periodic channel inclined at 45 degrees

We test the embedded boundaries by solving the viscous flow driven by
gravity in an inclined periodic channel. */

#include "embed.h"
#include "navier-stokes/centered.h"
#include "view.h"

#define MAX_LEVEL	8
#define MIN_LEVEL	8 // This constant is unused in Multigrid

#define rhoLeft		1.e3		// Density of left  phase (kg/m^3)
#define muLeft		1.e-1		// Dynamic viscosity of left  phase (kg/m/s)

#define rhoRight	1.e0		// Density of right phase (kg/m^3)
#define muRight		1.e-3		// Dynamic viscosity of right phase (kg/m/s) (air)

#define gamma		1.e-1		// Surface tension between phases (kg/s^2) (oil-air)

#define p_in		1.		// Atmospheric pressure at inlet (Pa)
#define p_out		0.		// Atmospheric pressure at outlet (Pa)

#define t_end		0.1		// End time of simulation (s)

#define L_ref		0.1			// Reference length of channel
#define R_ref		0.001		// Reference half-width of channel

void running_output_display(int iter);

u.t[left]  = neumann(0.); 					// Free influx
u.n[left]  = neumann(0.);
u.t[right] = neumann(0.);					// Free outflux
u.n[right] = neumann(0.);

p[left]   = dirichlet((p_in));			// Imposed pressure
pf[left]  = dirichlet_face((p_in));			// Unsure if dirichlet_face is required here, as opposed to dirichlet
p[right]  = dirichlet((p_out));			// Imposed pressure
pf[right] = dirichlet_face((p_out));

int main()
{
  /**
  Space and time are dimensionless. This is necessary to be able to
  use the 'mu = fm' trick. */

  size (1.);
  DT = HUGE ;
  
  origin (-0.5, -0.5);
  // periodic (right);
  
  TOLERANCE = 1e-7;
  
  N = 1 << 6;
  fprintf(stdout, "%d\n", N);
  run();
  
}

scalar un[];

#define WIDTH 0.5
#define EPS 1e-14

event init (i = 0) {
  // a[] = {1.,1.};
  // a[] = {1.,0.};
  mu = fm;

  solid (cs, fs, intersection (0.25+EPS-y, 0.25-EPS+y));

  u.n[embed] = dirichlet(0);
  u.t[embed] = dirichlet(0);

  /**
  We use "third-order" [face flux interpolation](/src/embed.h). */

  for (scalar s in {u})
    s.third = true;
  
  /**
  We initialize the reference velocity. */
  
  foreach()
    un[] = u.y[];
}

/**
We check for a stationary solution. */

event logfile (t += 0.1; i <= 1000) {
  double du = change (u.y, un);
  if (i > 100 && du < 1e-6)
    return 1; /* stop */
}

event running_output(i++; i <= 1000) {
	running_output_display(i);
  double du = change (u.y, un);
  if (i > 100 && du < 1e-6)
    return 1; /* stop */
}

/**
We compute the error and display the solution using bview. */

event profile (t = end) {
  printf ("\n");
  
  int data_points = N << 1;
  const double offset = 0.3;
  for(int i = 0; i <= data_points; i++) {
    double yy = -(2. * ((double)i / (double)data_points) - 1.) * offset;
    fprintf(stdout, "y = %+.3f: u.x = %.3e, p = %.3e\n", yy, interpolate(u.x, 0., yy), interpolate(p, 0., yy));
  }
  
  draw_vof ("cs", "fs", filled=-1, fc={0.8, 0.8, 0.8});
  // squares ("u.x", linear = true, spread = -1);
  squares ("u.x", spread = -1);
  save ("u.x.png");

  draw_vof ("cs", "fs", filled=-1, fc={0.8, 0.8, 0.8});
  squares ("p", spread = -1);
  save ("p.png");
}

void running_output_display(int iter) {

	// Computation of timings
	timing s = timer_timing(perf.gt, iter, perf.tnc, NULL);
	
	// fprintf(stdout, "%06d %8.4g - %9.3g - %7ld %5d %5d - %9.5g %9.5g %9.5g %9.5g %9.5g\n",
	// 	i, t1, s.real, grid->tn, mgu.i, mgp.i, normf(u.x).rms, growth_rate, int_pos, int_vel, inlet_flux);
	fprintf(stdout, "%06d %8.4g - %9.3g - %7ld %5d %5d - %9.5g\n",
		iter, t, s.real, grid->tn, mgu.i, mgp.i, normf(u.x).rms,);
}