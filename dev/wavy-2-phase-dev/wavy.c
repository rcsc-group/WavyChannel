////// TODO:
/* 
 *	Consider Neumann conditions
 *	Consider single-phase flow, do we get the correct Poiseuille profile?
 *	Absorb the flux/pressure gradient into a gravitational term
 *	Consider finer mesh levels
 *	Investigate sensitivity of channel width
 *	QoL clean up, move field outputs into separate header file, consider dynamic load balancing of field outputs
 *	QoL parameter input from file - done
 */ 

#define JACOBI 1
#define MOVIES_OUTPUT 1

// Required for directory and file handling
#include <sys/stat.h>

// #include "grid/quadtree.h"
#include "grid/multigrid.h"
#include "EBM_Chongsen/myembed.h"
#include "navier-stokes/centered.h"
#include "EBM_Chongsen/embed_contact.h"
#include "EBM_Chongsen/embed_two-phase.h"
#include "EBM_Chongsen/embed_tension.h"
#include "EBM_Chongsen/tmp_fraction_field.h"
#include "output-mpi.h"
#include "tag.h"

#if MOVIES_OUTPUT
# include "view.h"
#endif

////// Function to input all required parameters from file
int read_parameters(char* fname);

////// Mesh size variables
int MAX_LEVEL = 9, MIN_LEVEL = 9;
	// MIN_LEVEL is unused in Multigrid

////// Dimensional quanities

double rhoLeft = 1.e3;		// Density of left  phase (kg/m^3)
double muLeft  = 1.e-1;		// Dynamic viscosity of left  phase (kg/m/s)

double rhoRight	= 1.e0;		// Density of right phase (kg/m^3)
double muRight  = 1.e-3;	// Dynamic viscosity of right phase (kg/m/s) (air)

double gamma = 1.e-1;		// Surface tension between phases (kg/s^2) (oil-air)

double p_in	 = 1.e5;		// Atmospheric pressure at inlet (Pa)
double p_out = 1.e5;		// Atmospheric pressure at outlet (Pa)

double t_end = 100.;		// End time of simulation (s)

double R_ref = 1.e-3;		// Reference half-width of channel
double L_ref = 1.e-1;		// Reference length of channel

////// Dimensioned scales
#define U_ref_We		(sqrt(gamma/(rhoLeft*L_ref)))	// Reference velocity scale (From We = 1)
#define U_ref_Ca		(gamma/muLeft) 					// Reference velocity scale (From Ca = 1)
#define U_ref_Ca2		(gamma*R_ref/(muLeft*L_ref)) 	// Reference velocity scale (From Ca = R/L)
#define U_ref		U_ref_Ca2

#define T_ref		(R_ref/U_ref)					// Reference time scale
#define P_ref		(gamma/R_ref)					// Reference pressure scale
#define nd_P(p)		((p - p_out)/P_ref)				// Nondimensionalised pressure


////// Corrensponding dimensionless quantities
#define eps			(R_ref/L_ref)					// Ratio of length scales
#define epsInv		(L_ref/R_ref)					// Inverse ratio of length scales
#define Re			(rhoLeft*U_ref*R_ref/muLeft)	// Reynolds number
#define Ca			(muLeft*U_ref/gamma)			// Capillary number
#define rhoRatio	(rhoRight/rhoLeft)				// Ratio of densities
#define muRatio		(muRight/muLeft)				// Ratio of viscosities

double thetac		= 60.;							// Contact angle in degrees
#define thetar		(thetac*pi/180.)				// Contact angle in radians

#define t1			(t/T_ref)						// Dimensionless time units
#define t1_end		(t_end/T_ref)					// Dimensionless end time
#define t_spacing	(t1_end*1.e-4)					// Time spacing for sampling fields
double l_init		= 0.01;							// Initial position of interface (as a multiple of epsInv)

#define p_jump		(cos(thetar))														// Dimensionless leading-order pressure jump over interface
#define growth(u)	((cos(thetar)+(nd_P(p_in)-nd_P(p_out)))*(2*gamma)/(3*muLeft * u))	// Dimensionless leading-order growth rate

vector tmp_h[], o_interface[], ncc[], hnew1[];
double csTL = max(1.e-2, VFTL);

double int_pos, int_vel;
double inlet_flux;
int field_samples = 0;					// Number of times we take samples of the velocity/pressure/interface fields etc.
void running_output_display(int i);

////// Directory and outputs management
char *outdir;
char *file_at_time(char *filename);
char *obtain_dir_file_name(char* name, char* subdir = ".");
void clean_file(char *filename, FILE *fp);
void clean_file_at_time(char *filename1, char *filename2, FILE *fp);

// Boundary conditions
f[left] = dirichlet(1.);
cs[left] = neumann(0.);
// f[right] = dirichlet(0.);
cs[right] = neumann(0.);

u.t[embed] = dirichlet(0.); 
u.n[embed] = dirichlet(0.);
// u.t[embed] = navier(0., 0.045); 
// u.n[embed] = navier(0., 0.045);
// u.t[embed] = navier(0., (1-cs[])*Delta); 
// u.n[embed] = navier(0., (1-cs[])*Delta);
f[embed] = neumann(0.);

	// Boundary conditions for imposed pressure
// u.t[left]  = neumann(0.); 					// Free influx
// u.n[left]  = neumann(0.);
// u.t[right] = neumann(0.);					// Free outflux
// u.n[right] = neumann(0.);

// p[left]   = dirichlet(nd_P(p_in));			// Imposed pressure
// pf[left]  = dirichlet_face(nd_P(p_in));			// Unsure if dirichlet_face is required here, as opposed to dirichlet
// p[right]  = dirichlet(nd_P(p_out));			// Imposed pressure
// pf[right] = dirichlet_face(nd_P(p_out));

	// Boundary conditions for imposed flux
#define flux_in_bc			(epsInv * 2. * cos(thetar) / (sqrt(6.*t1*cos(thetar) + 3.*sq(l_init))))
#define profile_in_bc_flat		(0.5)
#define profile_in_bc_parabolic	(0.75 * (1.-sq(y)))
#define profile_trans_time		(0.1)
#define profile_in_bc			((1 - clamp(t1, 0., profile_trans_time)/profile_trans_time)*profile_in_bc_flat + clamp(t1, 0., profile_trans_time)/profile_trans_time*profile_in_bc_parabolic)
u.t[left]  = neumann(0.); 					// Free tangential inflow
u.n[left]  = dirichlet(max(flux_in_bc * profile_in_bc, 0));
u.t[right] = neumann(0.);					// Free tangential outflow
u.n[right] = dirichlet(max(flux_in_bc * profile_in_bc, 0));

////// Geometry of boundary perturbations
#define bp_square3(X)	((sin(X) + sin(3*X)/3 + sin(5*X)/5)  * 4. /   pi )		// Square wave approximation
#define bp_triangle3(X)	((sin(X) - sin(3*X)/9 + sin(5*X)/25) * 8. /sq(pi))		// Triangle wave approximation
#define bp_sawtooth3(X)	((sin(X) + sin(2*X)/2 + sin(3*X)/3)  * 2. /   pi )		// Sawtooth wave approximation	
#define bp_sinusoid(X)	(sin(X))    											// Single harmonic
#define bp_flat(X) 		(0.)    												// Flat

#define N_periods	4
#define s_pos(X)	bp_sinusoid(X)
#define s_neg(X)	bp_sinusoid(X)


int main(int argc, char** argv) {

	if (read_parameters(argv[1])) {
		fprintf(stdout, "Input file read error\n");
		return 1;
	}

	// Setting up directories for outputs
	
	int outdir_nchar;
	if(pid() == 0) {

		// Outermost directory
		int dirlenb;
		char *dir0 = "fields", *dir1, *dir2;
		struct stat st = {0};
		if(stat(dir0, &st) != 0) { // Global output directory doesn't yet exist
			mkdir(dir0, 0777);
			fprintf(stdout, "Made global outputs directory %s\n", dir0);
		}
		
		// Parameter-specific directory (Level, Contact Angle)
		dirlenb = snprintf(NULL, 0, "%s/%02d-%03ld", dir0, MAX_LEVEL, lround(thetac))+1;
		dir1 = malloc(dirlenb);
		snprintf(dir1, dirlenb, "%s/%02d-%03ld", dir0, MAX_LEVEL, lround(thetac));

		if(stat(dir1, &st) != 0) { // Parameter-specific output directory doesn't yet exist
			mkdir(dir1, 0777);
			fprintf(stdout, "Made parameter-specific outputs directory %s\n", dir1);
		}
		
		// Simulation instance directory
		for(int dirN=0; dirN<1000; dirN++) {
			dirlenb = snprintf(NULL, 0, "%s/%03d", dir1, dirN)+1;
			dir2 = malloc(dirlenb);
			snprintf(dir2, dirlenb, "%s/%03d", dir1, dirN);

			if(stat(dir2, &st) != 0) { // Simulation instance directory doesn't yet exist
				mkdir(dir2, 0777);
				fprintf(stdout, "Made instance directory %s\n", dir2);
				outdir = dir2;
				outdir_nchar = dirlenb;
				free(dir1);
				break;
			} else {
				free(dir2);
			}
		}

		// Subdirectories for extracted outputs
		char *out_arrays[] = {"interface", "local-pressure", "pressure", "u-x-vel", "movies"};
		for (int i = 0; i < sizeof(out_arrays) / sizeof(char*); i++) {
			char *subdir = obtain_dir_file_name(out_arrays[i]);
			mkdir(subdir, 0777);
			fprintf(stdout, "Made sub-directory %s\n", subdir);
			free(subdir);
		}
	}

#if _MPI
	MPI_Bcast(&outdir_nchar, 1, MPI_INT, 0, MPI_COMM_WORLD);
	if(pid() != 0) outdir = malloc(outdir_nchar);
	MPI_Bcast(outdir, outdir_nchar, MPI_CHAR, 0, MPI_COMM_WORLD);
#endif

#if TREE
	// Tree grid
	origin(0., -0.5*epsInv);
#elif MULTIGRID
	// Multigrid: Utilise non-square domains
	dimensions(nx = npe(), ny = 1);
	origin(0., -0.5*epsInv/(double)npe());
#endif

	size(epsInv);
	init_grid(1 << MAX_LEVEL);
	
	// 1: left (f=1)
	// 2: right (f=0)
	rho1 = Re*Ca, rho2 = Re*Ca*rhoRatio;
	mu1 = Ca, mu2 = Ca*muRatio;

	f.sigma = 1.;

	tmp_c.height = tmp_h;
	tmp_c.hnew1 = hnew1;
	tmp_c.oxyi = o_interface;
	tmp_c.nc = ncc;

	fprintf(stdout, "\n\nGrid type: %2s\n", GRIDNAME);
	fprintf(stdout, "Max level: %2d\nMin level: %2d\n", MAX_LEVEL, MIN_LEVEL);
	fprintf(stdout, "Number of MPI processes: %2d\n", npe());
	
	fprintf(stdout, "\nReynolds: %0.9g\n", Re);
	fprintf(stdout, "epsReynolds: %0.9g\n", eps*Re);
	fprintf(stdout, "Capillary: %0.9g\n", Ca);
	fprintf(stdout, "Density ratio: %0.9g\n", rhoRatio);
	fprintf(stdout, "Viscosity ratio: %0.9g\n", muRatio);

	fprintf(stdout, "\nVelocity scale: %0.9g\n", U_ref);
	fprintf(stdout, "Time scale: %0.9g\n", T_ref);
	fprintf(stdout, "Pressure scale: %0.9g\n", P_ref);
	
	fprintf(stdout, "\nDimensionless final time: %0.9g\n", t1_end);
	fprintf(stdout, "Leading-order pressure jump: %0.9g\n", p_jump);

	fprintf(stdout, "\nLeading-order growth rate: %0.9g\n", growth(U_ref));
	fprintf(stdout, "Leading-order growth rate (We=1): %0.9g\n", growth(U_ref_We));
	fprintf(stdout, "Leading-order growth rate (Ca=1): %0.9g\n", growth(U_ref_Ca));
	fprintf(stdout, "Leading-order growth rate (Ca=eps): %0.9g\n", growth(U_ref_Ca2));

	fprintf(stdout, "\nWavelength of boundary perturbation: %0.9g\n", epsInv/N_periods);

	fprintf(stdout, "\n%6s %8s %8s - %9s - %7s %5s %5s - %9s %9s %9s %9s %9s\n",
		"i", "t", "dt", "Wall time", "N", "mgu.i", "mgp.i", "u.x norm", "Gr rate", "Intf pos", "Intf vel", "Flux in");
	
	run();

}





event init(t = 0) {
	int_pos = l_init * epsInv;

	double ipe = N_periods * 2 * pi * eps;

	solid(cs, fs, intersection(
		(1. + eps*(eps + s_pos(ipe * x))) - y, // Top boundary
		(1. + eps*(eps + s_neg(ipe * x))) + y  // Bottom boundary
	));

	cleansmallcell(cs, fs, csTL);

	if(thetac == 90.) {
		fraction(f, l_init * epsInv - x);
	} else {
		fraction(f, l_init * epsInv + (1. - sqrt(1 - sq(y * cos(thetar)))) / cos(thetar) - x);
	}

	foreach() {
		f[] *= cs[];
		contact_angle[] = thetac;
		u.x[] = interpolate(cs, x, y) < 1. ? 0. : flux_in_bc * profile_in_bc;
		p[] = x < epsInv * l_init ? nd_P(p_in) - x * (p_jump + nd_P(p_in) - nd_P(p_out)) / (epsInv * l_init) : nd_P(p_out);
	}


	//// Outputting boundary profiles to file
	FILE *fp_pos, *fp_neg;
	char *str_pos, *str_neg;

	int data_points = (1 << (MAX_LEVEL+2));
	double dxx = epsInv / (double)(data_points+1);
	
	str_pos = obtain_dir_file_name("boundary-pos.dat");
	str_neg = obtain_dir_file_name("boundary-neg.dat");

	fp_pos = fopen(str_pos, "w");
	fp_neg = fopen(str_neg, "w");

	for(int nx = 0; nx <= data_points; nx++) {
		double xx = (double)nx * dxx;
		fprintf(fp_pos, "%f %f\n", xx, s_pos(ipe * xx));
		fprintf(fp_neg, "%f %f\n", xx, s_neg(ipe * xx));
	}
	clean_file(str_pos, fp_pos);
	clean_file(str_neg, fp_neg);
}

event early_end(i++, t1 <= t1_end) {

	// Removing all droplets except for the bulk
	remove_droplets(f, minsize=-1);

	double xx = epsInv - 0.1;
	double dyy = 0.1;
	double max_y = min(2., 0.5*epsInv/(double)npe());
	for (double yy = 0.; yy <= max_y; yy += dyy) {
		if (interpolate(cs, xx, yy) * interpolate(f, xx, yy) > 1e-2) {
			running_output_display(i);
			fprintf(stdout, "Fluid has reached end of channel at time t = %g\n", t1);
			return 1;
		}
	}
}

event properties_file_and_cleanup(i = end) {

	char *str_prop = obtain_dir_file_name("properties.dat");
	FILE *fp = fopen(str_prop, "w");

	fprintf(fp, "%s\n", GRIDNAME);						// Name of Grid
	fprintf(fp, "%d\n", MAX_LEVEL);						// Max mesh level
	fprintf(fp, "%d\n", MIN_LEVEL);						// Min mesh level
	fprintf(fp, "%d\n", npe());							// Number of MPI processes
	fprintf(fp, "%d\n", N);								// Final number of grid cells
	fprintf(fp, "%d\n", i);								// Final iteration count
	fprintf(fp, "%f\n", t1);							// Final time
	fprintf(fp, "%f\n", t_spacing);						// Separation of samples
	fprintf(fp, "%d\n", field_samples);					// Number of samples of velocity, pressure, interface etc.
	fprintf(fp, "%f\n", epsInv / (1 << MAX_LEVEL));		// Side length of smallest possible grid cell
	fprintf(fp, "%f\n", eps);							// Aspect ratio epsilon
	fprintf(fp, "%f\n", thetar);						// Contact angle in degrees theta
	fprintf(fp, "%f\n", l_init);						// Starting position of interface as a fraction of epsilon
	fprintf(fp, "%f\n", Re);							// Reynolds number
	fprintf(fp, "%f\n", Ca);							// Capillary number
	fprintf(fp, "%f\n", rhoRatio);						// Ratio of densities
	fprintf(fp, "%f\n", muRatio);						// Ratio of viscosities
	fprintf(fp, "%f\n", nd_P(p_in));					// Dimensionless inlet pressure
	fprintf(fp, "%f\n", nd_P(p_out));					// Dimensionless outlet pressure

	clean_file(str_prop, fp);

}

// Computation of flux through inlet
event inlet_flux(i++) {

	double temp_flux = 0.;
	foreach_boundary(left, reduction(+:temp_flux)) {
		// Factoring in mean of ghost and interior cell velocities and mean of ghost and interior cell solid fraction (0.5 * 0.5 = 0.25)
		temp_flux += (u.x[-1] + u.x[]) * Delta * (cs[-1] + cs[]) * 0.25;
	}

	inlet_flux = temp_flux;
}

// Computation of position of interface in a manner similar to output_facets_mpi
event interface_position_and_velocity(i++) {

	// Find x-coordinate of interfacial cell first via binary search
	double ipos = 0.5*epsInv, shift = 0.25*epsInv; //, jpos = epsInv;
	for (int i = 0; i < MAX_LEVEL+10; i++) {
		ipos = 0.5 > interpolate(f, ipos, 0.) ? ipos - shift : ipos + shift;
		shift *= 0.5;
		// jpos *= 0.5;
	}

	int_vel = (ipos - int_pos) / dt; // Approximating interface velocity via finite differences

	int_pos = ipos;

	///// FIXME: identification of position of interface using color function
	/////		 in a way that is independent of MPI processes. Need to construct
	///// 		 interface facets using normal and color function, then extract
	///// 		 x-position of interface from facet coordinates

}

void running_output_display(int i) {

	// Computation of timings
	timing s = timer_timing(perf.gt, i, perf.tnc, NULL);

	// Computation of current mean growth rate
	double growth_rate = (sq(int_pos) - sq(l_init*epsInv))/t1;
	
	fprintf(stdout, "%06d %8.2g %8.2g - %9.3g - %7ld %5d %5d - %9.5g %9.5g %9.5g %9.5g %9.5g\n",
		i, t1, dt/T_ref, s.real, grid->tn, mgu.i, mgp.i, normf(u.x).rms, growth_rate, int_pos, int_vel, inlet_flux);

}

event running_output(i += 100) {
	running_output_display(i);
}

event fields(t += t_spacing*T_ref) {

	// Name of directory for field outputs and other variables
	char* fp_name, *fp_name_at_time;
	FILE* fp;
	double dxx, dyy;

	//// Inlet flux
	fp_name = obtain_dir_file_name("inlet-flux.dat");
	fp = fopen(fp_name, "a");

	if (pid() == 0) // Ensuring only one process appends
		fprintf(fp, "%09.3f %.8f\n", t1, inlet_flux);
	clean_file(fp_name, fp);


	//// Interface position
	fp_name = obtain_dir_file_name("interface-position.dat");
	fp = fopen(fp_name, "a");

	if (pid() == 0) // Ensuring only one process appends
		fprintf(fp, "%09.3f %.8f\n", t1, int_pos);
	clean_file(fp_name, fp);


	//// Interface profile
	fp_name_at_time = file_at_time("interface");
	fp_name = obtain_dir_file_name(fp_name_at_time, "interface");
	
	output_facets_mpi(f, fp_name);
	free(fp_name_at_time);
	free(fp_name);

		// Serial code
	// fp = fopen(file_name, "w");
	// output_facets(f, fp);
	// fclose(fp);


	//// Pressure field
	fp_name_at_time = file_at_time("pressure");
	fp_name = obtain_dir_file_name(fp_name_at_time, "pressure");
	fp = fopen(fp_name, "w");

	int data_points = 2000;
	dxx = epsInv / (double)(data_points+2);
	for(int nx = 1; nx <= data_points; nx++) {

		// Basically extracting the pressure from the centreline
		double xx = (double)nx * dxx;
		double yy = 0.01;
		fprintf(fp, "%f %f\n", xx, interpolate(p, xx, yy));

	}
	clean_file_at_time(fp_name, fp_name_at_time, fp);


	//// Local pressure
	fp_name_at_time = file_at_time("local-pressure");
	fp_name = obtain_dir_file_name(fp_name_at_time, "local-pressure");
	fp = fopen(fp_name, "w");

	int x_samples = 100;
	int y_samples = 20;
	dxx = 1. / (double)(x_samples);
	dyy = 1. / (double)(y_samples);
	double xx, yy;
	for(int nx = 0; nx <= x_samples; nx++) {
		for(int ny = 0; ny <= y_samples; ny++) {

			// Extracting the pressure in a grid
			xx = clamp(2. * (double)nx * dxx - 1. + int_pos, 0., epsInv);
			yy = (double)ny * dyy;
			fprintf(fp, "%f %f %f\n", xx, yy, interpolate(p, xx, yy));
		}
	}
	clean_file_at_time(fp_name, fp_name_at_time, fp);


	//// X-velocity from four points (left, near left, quarter, half)
	fp_name_at_time = file_at_time("u-x-vel");
	fp_name = obtain_dir_file_name(fp_name_at_time, "u-x-vel");
	fp = fopen(fp_name, "w");

	data_points = 300;
	dyy = (3.) / (double)(data_points);
	for(int ny = 0; ny <= data_points; ny++) {
		xx = 0.;
		yy = (-1.5) + (double)ny * dyy;
		fprintf(fp, "%f %f %f %f %f\n", yy,
					interpolate(cs, 0.,          yy) > 0. ? interpolate(u.x, 0.,          yy) : 0.,
					interpolate(cs, 1.,          yy) > 0. ? interpolate(u.x, 1.,          yy) : 0.,
					interpolate(cs, 0.25*epsInv, yy) > 0. ? interpolate(u.x, 0.25*epsInv, yy) : 0.,
					interpolate(cs, 0.5*epsInv,  yy) > 0. ? interpolate(u.x, 0.5*epsInv,  yy) : 0.);

	}
	clean_file_at_time(fp_name, fp_name_at_time, fp);

	field_samples++;
}

#if MOVIES_OUTPUT
event images(t += 10.*t_spacing*T_ref) {
	scalar u_r[], l[];
	foreach() {
		u_r[] = sqrt(sq(u.x[]) + sq(u.y[]));
		l[] = level;
	}
	
	// Exporting basic movies
	scalar *movie_fields = {u_r, u.x, u.y, f, p, l};
	for (scalar s in movie_fields) {

		int strlen = snprintf(NULL, 0, "movie-%s.mp4", s.name)+1;
		char *movie_name = malloc(strlen);
		snprintf(movie_name, strlen, "movie-%s.mp4", s.name);

		char *movie_outname = obtain_dir_file_name(movie_name, "movies");

		output_ppm(s, file = movie_outname);
		// output_ppm(s, file = movie_outname, box={{0.,-4.}, {epsInv,4.}});
		
		free(movie_name);
		free(movie_outname);
	}
	
	double grey = 0.8;
	char *flow_name;

	// Unstretched movie of fluid fraction
	clear();
	view(tx = -0.5, ty = 0.,
		 fov = 1,
		 width = 2160, height = 108);
	draw_vof("cs", "fs", filled=-1, fc={grey, grey, grey});
	draw_vof("f", filled=1, fc={0.5, 0.5, 1.}, lw=2, min=0., max=1.);
	isoline("f", 0.5);
	cells();

	flow_name = obtain_dir_file_name("flow-f-0.mp4", "movies");
	save(flow_name);
	free(flow_name);


	// Stretched video of fluid fraction
	view(tx = -0.5, ty = 0., sy = 8.,
		 fov = 4,
		 width = 2160, height = 432);

	clear();
	draw_vof("cs", "fs", filled=-1, fc={grey, grey, grey});
	draw_vof("f", filled=1, fc={0.5, 0.5, 1.}, lw=2, min=0., max=1.);
	isoline("f", 0.5);
	cells();

	flow_name = obtain_dir_file_name("flow-f.mp4", "movies");
	save(flow_name);
	free(flow_name);

	// Pressure field
	clear();
	draw_vof("cs", "fs", filled=-1, fc={grey, grey, grey});
	squares("p", linear=true);
	isoline("f", 0.5);

	flow_name = obtain_dir_file_name("flow-p.mp4", "movies");
	save(flow_name);
	free(flow_name);

	// X-velocity
	clear();
	// draw_vof("cs", "fs", filled=-1, fc={grey, grey, grey}, min=0., max=1., spread=-1.);
	draw_vof("cs", "fs", filled=-1, fc={grey, grey, grey}, min=0., max=interpolate(u.x, 1., 0.), spread=-1.);
	squares("u.x", linear=true);
	isoline("f", 0.5);

	flow_name = obtain_dir_file_name("flow-u_x.mp4", "movies");
	save(flow_name);
	free(flow_name);

}
#endif

#if TREE
event adapt (i++) {
  scalar sf1[];
  foreach() {
    sf1[] = (8. * tmp_c[] +
	     4. * (tmp_c[-1] + tmp_c[1] +
		   tmp_c[0, 1] + tmp_c[0, -1] +
		   tmp_c[0, 0, 1] + tmp_c[0, 0, -1]) +
	     2. * (tmp_c[-1, 1] + tmp_c[-1, 0, 1] + tmp_c[-1, 0, -1] + tmp_c[-1, -1] +
		   tmp_c[0, 1, 1] + tmp_c[0, 1, -1] + tmp_c[0, -1, 1] + tmp_c[0, -1, -1] +
		   tmp_c[1, 1] + tmp_c[1, 0, 1] + tmp_c[1, -1] + tmp_c[1, 0, -1]) +
	     tmp_c[1, -1, 1] + tmp_c[-1, 1, 1] + tmp_c[-1, 1, -1] + tmp_c[1, 1, 1] +
	     tmp_c[1, 1, -1] + tmp_c[-1, -1, -1] + tmp_c[1, -1, -1] + tmp_c[-1, -1, 1]) / 64.;
    sf1[] += cs[];
  }
  adapt_wavelet ({sf1}, (double[]){1e-5}, minlevel = MIN_LEVEL, maxlevel = MAX_LEVEL);
}
#endif

int read_parameters(char* fname) {

	FILE *fp = fopen(fname, "r");
	if (fp == NULL) return 1;

	fscanf(fp, "%d %d", &MAX_LEVEL, &MIN_LEVEL); 
	fscanf(fp, "%lf", &thetac);
	fscanf(fp, "%lf", &l_init);
	fscanf(fp, "%lf", &t_end);
	fscanf(fp, "%lf %lf", &R_ref, &L_ref);
	fscanf(fp, "%lf %lf", &rhoLeft, &rhoRight);
	fscanf(fp, "%lf %lf", &muLeft, &muRight);
	fscanf(fp, "%lf", &gamma);
	fscanf(fp, "%lf %lf", &p_in, &p_out);

	fclose(fp);

	return 0;

}

char *file_at_time(char *filename) {
	int strlen = snprintf(NULL, 0, "%s-%09.3f.dat", filename, t1)+1;
	char* strname = malloc(strlen);
	snprintf(strname, strlen, "%s-%09.3f.dat", filename, t1);
	return strname;
}

char *obtain_dir_file_name(char* name, char* subdir = ".") {
	int strlen = snprintf(NULL, 0, "%s/%s/%s", outdir, subdir, name)+1;
	char* strname = malloc(strlen);
	snprintf(strname, strlen, "%s/%s/%s", outdir, subdir, name);
	return strname;
}

void clean_file(char *filename, FILE *fp) {
	free(filename);
	fclose(fp);
}

void clean_file_at_time(char *filename1, char *filename2, FILE *fp) {
	free(filename1);
	free(filename2);
	fclose(fp);
}