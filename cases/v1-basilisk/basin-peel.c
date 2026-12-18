/**
# Basin A big's reef in 3D, peeling: a computed barrel (docs/pool/cfd-run.md)

One arm of `pools/basin-a-big.json`'s V at full size: a solitary wave 2.2 m high in 6 m of water,
a 1 in 6 ramp onto a shelf 0.92 m deep (the floor of `pool-peel.c`, deeper and smaller), with
the depth lines turned ANGLE to the crest. The wall at z = 0 is a mirror, so it is the line down
the middle of the basin, the point of the V, where the break starts; it peels away from it at
c/sin(ANGLE) along the reef (9.8 m/s at 66°, basin-a-big's angle; step 5 of docs/pool/plan.md
has wavesim within 1 to 5% of that), which is c/tan(ANGLE) across, 4 m/s at 66°.

What `pool-peel.c` could not do, and why this one is laid out differently:

- **No mask.** `pool-peel.c` cut its 16 m strip out of the cube with `mask()`, which Basilisk
  cannot restart (src/COMPATIBILITY: solids and dump/restore, solids and MPI, "no"). So this
  case is the whole cube, 256 m on a side, and the strip is as wide as the cube. It saves its
  state every half second of wave and starts from it if it is there (`restart`), and it runs
  under MPI on many cores as well as on one.
- **The reef turns only up to z = ZTURN** (40 m) and runs straight beyond, so that its shifted
  ramps stay inside the cube. The far wall of the peel is therefore a soft one, at about ZTURN:
  the peel is measured and watched within z = 0 to about 25 m. Beyond ZTURN + 8 m the cells
  are never smaller than 2 m: water nobody looks at, which only has to move.
- **Fine cells only in a band along the reef, as the break reaches it.** The band is in the
  reef's own coordinate s = x - z tan(ANGLE): S0 to S1, around where the face goes vertical and
  the lip lands. At z = 0 it turns fine at T0, a little before the face stands up, and at z it
  turns fine z tan(ANGLE)/c later, as the incoming crest reaches the reef there. Elsewhere the
  cells are no smaller than MID, two levels coarser than the band (0.5 m at level 11), and never
  coarser than 1 m below FILL, as in `pool-peel.c`.
- **Small drops and bubbles are removed** (`remove_droplets`, fewer than 8 cells) every five
  steps once the band is fine. In `pool-peel.c` the splash after the lip landed pulled the time
  step down tenfold and took two thirds of its 11 hours; a peeling wave splashes all along its
  ride, so this matters more here. It costs a little water, which the log reports.

The cube's cells: level 10 is 0.25 m, 11 is 0.125 m (the laptop preview), 12 is 0.0625 m (the
cells `pool-peel.c` used at the break, for a rented machine).

    basin-peel LEVEL ANGLE T0 END_TIME band:S0:S1 run:depth [run:depth ...]
    basin-peel 11 66 7.5 11.5 band:95:130 6:0.92      # the laptop preview (S0, S1, T0 from the
                                                      # smoke run)

Environment: DEPTH (default 6), HEIGHT (2.2), INIT_ONLY=1 sets up the mesh, reports its cells by
level and stops.

Writes `case.json`; `log`, one line every 0.05 s (time, step, time step, cells, water in m³, wall
seconds, most memory); `facets-<t>.txt` every 0.05 s from T0 - 0.5, the surface in the band
(cut to z below ZTURN), one polygon per cut cell, each corner `x y z speed` with the speed of
the water in that cell (under MPI one file per process, `facets-<t>-<rank>.txt`); for sections
at z = 2, 6 and 10 m, `sec-<z>/case.json` and `sec-<z>/frames/f-<t>.bin` every 0.025 s from T0
in `pool.c`'s format, so `cases/v1-steep/measure.py out/<run>/sec-<z>` measures each tube;
`restart`, the state, every 0.5 s.
*/

#include "grid/octree.h"
#include "embed.h"
#include "navier-stokes/centered.h"
#include "two-phase.h"
#include "navier-stokes/conserving.h"
#include "tension.h"
#include "reduced.h"
#include "fractions.h"
#include "tag.h"
#define BOX_MAXLEVEL_GIVEN
#include "adapt-box.h"
#include <time.h>

#define G_ 9.81
#define LENGTH 256.
#define CREST 40.  // the solitary wave's crest at the start; its tail is 1% high at x = 0
#define FLAT 75.   // where the first ramp starts, at z = 0
#define ZTURN 40.  // the reef turns up to here, then runs straight
#define FILL 4.    // no cell larger than 1 m below this height (2 m beyond ZTURN + 8)
#define FAR 7      // the finest level beyond ZTURN + 8 m: 2 m
#define DROPS 8    // drops and bubbles of fewer cells are removed
#define FACETS_EVERY 0.05
#define FRAME_EVERY 0.025
#define DUMP_EVERY 0.5
#define WZ0 -2.    // the sections' window, up from the still water
#define WZ1 6.

int LEVEL = 11, MID = 9;
double ANGLE = 66., T0 = 0., END_TIME = 0., S0 = 0., S1 = 0.;
double DEPTH = 6., HEIGHT = 2.2, C0 = 0.;
double uemax = 0.05;
time_t wall0;
bool resumed = false; // reported at the first log line, once the restored mesh is in use
const double SECTIONS[] = {2., 6., 10.};

/** The floor along x at z = 0, as (x, still depth). */
#define MAXP 16
double PX[MAXP], PD[MAXP];
int NP = 0;

double floor_z (double x)
{
  for (int i = 0; i < NP - 1; i++)
    if (x <= PX[i + 1])
      return - (PD[i] + (PD[i + 1] - PD[i])*(x - PX[i])/(PX[i + 1] - PX[i]));
  return - PD[NP - 1];
}

/** How far the reef is shifted shoreward at z: z tan(ANGLE), up to ZTURN. */
double shift (double z)
{
  return clamp (z, 0., ZTURN)*tan (ANGLE*pi/180.);
}

double bed_z (double x, double z)
{
  return floor_z (x - shift (z));
}

void set_floor (int n, char * ramps[])
{
  double x = FLAT, above = DEPTH;
  PX[0] = 0., PD[0] = DEPTH, PX[1] = x, PD[1] = DEPTH, NP = 2;
  for (int k = 0; k < n; k++) {
    double run, to;
    if (sscanf (ramps[k], "%lf:%lf", &run, &to) != 2 || NP > MAXP - 2) {
      fprintf (stderr, "bad ramp '%s' (run:depth)\n", ramps[k]);
      exit (1);
    }
    if (run < 1. || to <= 0. || to >= above) {
      fprintf (stderr, "ramp '%s': 1 in at least 1, to a depth above the last and below 0\n",
	       ramps[k]);
      exit (1);
    }
    x += run*(above - to);
    PX[NP] = x, PD[NP] = to, NP++;
    above = to;
  }
  if (n < 1 || x + shift (ZTURN) >= LENGTH - 20.) {
    fprintf (stderr, "at least one ramp, ending more than 20 m before the wall where it is "
	     "shifted furthest (%g m)\n", shift (ZTURN));
    exit (1);
  }
  PX[NP] = LENGTH, PD[NP] = above, NP++;
}

/** The SGN solitary wave of `pool.c`, on the flat bed. */
void solitary (double x, double * eta, double * big, double * ubar,
	       double * ubar_x, double * ubar_xx)
{
  double h = DEPTH, a = HEIGHT;
  double kappa = sqrt (3.*a/(4.*h*h*(h + a)));
  double c = sqrt (G_*(h + a));
  double s = 1./cosh (kappa*(x - CREST)), th = tanh (kappa*(x - CREST));
  *eta = a*s*s;
  double eta_x = -2.*kappa*(*eta)*th;
  double eta_xx = 2.*kappa*kappa*(*eta)*(2.*th*th - s*s);
  *big = h + *eta;
  *ubar = c*(*eta)/(*big);
  *ubar_x = c*h*eta_x/sq(*big);
  *ubar_xx = c*h*(eta_xx/sq(*big) - 2.*sq(eta_x)/cube(*big));
}

double surface (double x)
{
  double eta, big, ub, ubx, ubxx;
  solitary (x, &eta, &big, &ub, &ubx, &ubxx);
  return eta;
}

/** When the band turns fine at z: T0 at the point, later along the reef as the crest gets there. */
double band_time (double z)
{
  return T0 + shift (z)/C0;
}

/**
The finest level a cell may have now (adapt-box.h calls this): LEVEL in the band once the break
has reached it, FAR well beyond the turned reef, MID elsewhere. A cell counts as in the band if
any part of it is. */
static inline int box_maxlevel (Point point, int maxlevel)
{
  if (z - Delta/2. > ZTURN + 8.)
    return min (FAR, maxlevel);
  double tn = tan (ANGLE*pi/180.);
  double zc = clamp (z, 0., ZTURN);
  double s = x - zc*tn, half = Delta*(1. + tn)/2.;
  if (s + half >= S0 && s - half <= S1 && t >= band_time (zc + Delta/2.) - 1e-9)
    return maxlevel;
  return min (MID, maxlevel);
}

u.n[embed] = dirichlet (0.);
u.t[embed] = neumann (0.);
u.r[embed] = neumann (0.);
u.n[top] = neumann (0.);
p[top] = dirichlet (0.);
pf[top] = dirichlet (0.);

int main (int argc, char * argv[])
{
  if (argc < 7) {
    fprintf (stderr, "usage: basin-peel LEVEL ANGLE T0 END_TIME band:S0:S1 run:depth "
	     "[run:depth ...]\n");
    return 1;
  }
  LEVEL = atoi (argv[1]);
  ANGLE = atof (argv[2]);
  T0 = atof (argv[3]);
  END_TIME = atof (argv[4]);
  if (sscanf (argv[5], "band:%lf:%lf", &S0, &S1) != 2 || S1 <= S0) {
    fprintf (stderr, "bad '%s' (band:S0:S1, in metres along x at z = 0)\n", argv[5]);
    return 1;
  }
  if (LEVEL < 8 || LEVEL > 13 || ANGLE < 0. || ANGLE > 80. || END_TIME <= T0) {
    fprintf (stderr, "LEVEL 8 to 13, ANGLE 0 to 80 degrees, END_TIME after T0\n");
    return 1;
  }
  if (getenv ("DEPTH"))
    DEPTH = atof (getenv ("DEPTH"));
  if (getenv ("HEIGHT"))
    HEIGHT = atof (getenv ("HEIGHT"));
  C0 = sqrt (G_*(DEPTH + HEIGHT));
  MID = max (LEVEL - 2, 8);
  if (MID > LEVEL)
    MID = LEVEL;
  set_floor (argc - 6, argv + 6);
  size (LENGTH);
  origin (0., - DEPTH, 0.);
  rho1 = 1000., rho2 = 1.;
  mu1 = 1e-3, mu2 = 1.48e-5;
  f.sigma = 0.07;
  G.y = - G_;
  N = 16;
  CFL = 0.5;
  DT = 0.01;
  wall0 = time (NULL);
  run();
}

void set_fields ()
{
  solid (cs, fs, y - bed_z (x, z) - 1e-3); // 1 mm up, as pool-peel.c
  fraction (f, surface (x) - y);
  foreach() {
    double eta, big, ub, ubx, ubxx;
    solitary (x, &eta, &big, &ub, &ubx, &ubxx);
    double zeta = clamp (y - bed_z (x, z), 0., big);
    u.x[] = f[]*cs[]*(ub + (sq(big)/6. - sq(zeta)/2.)*ubxx);
    u.y[] = f[]*cs[]*(- zeta*ubx);
    u.z[] = 0.;
  }
}

double water ()
{
  double vol = 0.;
  foreach (reduction(+:vol))
    vol += f[]*dv();
  return vol;
}

/** The largest resident memory so far, in MB, the most of any process (Linux, in Docker). */
long peak_mb ()
{
  long kb = -1;
  FILE * fp = fopen ("/proc/self/status", "r");
  if (fp) {
    char line[256];
    while (fgets (line, sizeof line, fp))
      if (sscanf (line, "VmHWM: %ld kB", &kb) == 1)
	break;
    fclose (fp);
  }
#if _MPI
  MPI_Allreduce (MPI_IN_PLACE, &kb, 1, MPI_LONG, MPI_MAX, MPI_COMM_WORLD);
#endif
  return kb < 0 ? -1 : kb/1024;
}

void write_case (const char * path, double zs)
{
  double dx = LENGTH/(1 << LEVEL);
  double sh = zs < 0. ? 0. : shift (zs);
  double wx0 = S0 + sh, wx1 = S1 + sh;
  FILE * fp = fopen (path, "w");
  fprintf (fp, "{\"code\": \"basilisk\", \"case\": \"basin-peel\", \"dims\": 3, \"level\": %d, "
	   "\"dx\": %.10g, \"angle\": %g, \"width\": %g, \"turned_to\": %g, \"section_z\": %g, "
	   "\"depth\": %g, \"height\": %g, \"wave_speed\": %.6g, "
	   "\"window\": [%g, %g, %g, %g], \"nx\": %d, \"nz\": %d, \"profile\": [",
	   LEVEL, dx, ANGLE, LENGTH, ZTURN, zs, DEPTH, HEIGHT, C0, wx0, wx1, WZ0, WZ1,
	   (int) round ((wx1 - wx0)/dx), (int) round ((WZ1 - WZ0)/dx));
  fprintf (fp, "[0, %.10g]", PD[0]);
  for (int k = 1; k < NP - 1; k++)
    fprintf (fp, ", [%.10g, %.10g]", PX[k] + sh, PD[k]);
  fprintf (fp, ", [%.10g, %.10g]", LENGTH, PD[NP - 1]);
  fprintf (fp, "], \"band\": [%g, %g], \"t0\": %g, \"end_time\": %g, \"frames_from\": %g, "
	   "\"frame_every\": %g, \"facets_every\": %g}\n",
	   S0, S1, T0, END_TIME, T0, FRAME_EVERY, FACETS_EVERY);
  fclose (fp);
}

event init (t = 0)
{
  // As src/test/starting.c: the pressure is saved too, so a restart carries on cleanly, and the
  // bed's face fractions, which a dump leaves out, are made again from the bed.
  p.nodump = false;
  if (restore (file = "restart")) {
    solid (cs, fs, y - bed_z (x, z) - 1e-3);
    resumed = true;
    return 0;
  }
  refine (level < (z - Delta/2. > ZTURN + 8. ? FAR : 8) && y - Delta/2. < FILL);
  astats s;
  int pass = 0;
  do {
    set_fields();
    s = adapt_wavelet_box ({cs, f, u.x, u.y, u.z}, (double[]){0.01, 0.01, uemax, uemax, uemax},
			   LEVEL, 8);
    if (pid() == 0)
      fprintf (stderr, "init: %d refined, %d coarsened, %ld cells, %lds\n",
	       s.nf, s.nc, grid->tn, (long) (time (NULL) - wall0));
  } while (s.nf > 100 && ++pass < 30);
  set_fields();
  long by_level[20] = {0};
  foreach (serial)
    by_level[level]++;
#if _MPI
  MPI_Allreduce (MPI_IN_PLACE, by_level, 20, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
#endif
  if (pid() == 0)
    for (int l = 0; l < 20; l++)
      if (by_level[l])
	fprintf (stderr, "init: level %d (%.3g m): %ld cells\n", l, LENGTH/(1 << l),
		 by_level[l]);
  if (getenv ("INIT_ONLY"))
    exit (0);

  if (pid() == 0) {
    write_case ("case.json", -1.);
    for (int k = 0; k < 3; k++) {
      char cmd[80], path[80];
      sprintf (cmd, "mkdir -p sec-%.2f/frames", SECTIONS[k]);
      system (cmd);
      sprintf (path, "sec-%.2f/case.json", SECTIONS[k]);
      write_case (path, SECTIONS[k]);
    }
  }
}

/** As in `pool-peel.c`: the fields are checked after each step; a NaN stops the run (exit 5). */
event nancheck (i++)
{
  if (i == 0)
    disable_fpe (FE_DIVBYZERO|FE_INVALID);
  long bad = 0;
  foreach (reduction(+:bad))
    if (isnan (f[]) || isnan (u.x[]) || isnan (u.y[]) || isnan (u.z[]) || isnan (p[])
	|| isnan (cs[]))
      bad++;
  if (!bad)
    return 0;
  if (pid() == 0)
    fprintf (stderr, "nancheck: t %.4f i %d: %ld cells with a NaN\n", t, i, bad);
  exit (5);
}

event drops (i += 5)
{
  if (t >= T0) {
    remove_droplets (f, DROPS);
    remove_droplets (f, DROPS, bubbles = true);
  }
}

event adapt (i++)
{
  adapt_wavelet_box ({cs, f, u.x, u.y, u.z}, (double[]){0.01, 0.01, uemax, uemax, uemax},
		     LEVEL, 8);
}

event logfile (t += 0.05)
{
  long cells = grid->tn;
  double vol = water();
  long mem = peak_mb();
  if (pid() == 0) {
    if (resumed)
      fprintf (stderr, "resumed at t %.4f, i %d, %ld cells\n", t, i, cells);
    FILE * fp = fopen ("log", "a");
    fprintf (fp, "t %.4f i %d dt %.3g cells %ld water %.8g wall %ld mem %ld\n",
	     t, i, dt, cells, vol, (long) (time (NULL) - wall0), mem);
    fclose (fp);
  }
  resumed = false;
}

/** The state, every half second of wave: written aside, then put in place, so a run stopped
while writing keeps the last whole one. */
event save (t = DUMP_EVERY; t += DUMP_EVERY)
{
  dump (file = "restart.part");
#if _MPI
  MPI_Barrier (MPI_COMM_WORLD);
#endif
  if (pid() == 0)
    rename ("restart.part", "restart");
}

/** Each cross-section, as `pool.c` samples its window; below the bed counts as water. */
event frames (t = T0; t += FRAME_EVERY)
{
  double dx = LENGTH/(1 << LEVEL);
  for (int s = 0; s < 3; s++) {
    double zs = SECTIONS[s], sh = shift (zs);
    double wx0 = S0 + sh;
    int nx = round ((S1 - S0)/dx), nz = round ((WZ1 - WZ0)/dx);
    coord * at = malloc (nx*sizeof (coord));
    double * v = malloc (nx*sizeof (double));
    float * row = malloc (nx*sizeof (float));
    FILE * fp = NULL;
    if (pid() == 0) {
      char path[80];
      sprintf (path, "sec-%.2f/frames/f-%.3f.bin", zs, t);
      fp = fopen (path, "wb");
    }
    for (int k = 0; k < nz; k++) {
      double yp = WZ0 + (k + 0.5)*dx;
      for (int j = 0; j < nx; j++)
	at[j] = (coord){wx0 + (j + 0.5)*dx, yp, zs};
      interpolate_array ({f}, at, nx, v, true);
      if (pid() == 0) {
	for (int j = 0; j < nx; j++)
	  row[j] = at[j].y < bed_z (at[j].x, zs) ? 1. : v[j] == nodata ? 0. : v[j];
	fwrite (row, sizeof (float), nx, fp);
      }
    }
    if (fp)
      fclose (fp);
    free (at), free (v), free (row);
  }
}

/** The surface in the band, with the water's speed at each corner. */
event facets (t = T0 - 0.5; t += FACETS_EVERY)
{
  char path[80];
#if _MPI
  sprintf (path, "facets-%.3f-%d.txt", t, pid());
#else
  sprintf (path, "facets-%.3f.txt", t);
#endif
  FILE * fp = fopen (path, "w");
  double tn = tan (ANGLE*pi/180.);
  foreach (serial)
    if (f[] > 1e-6 && f[] < 1. - 1e-6 && z < ZTURN) {
      double s = x - clamp (z, 0., ZTURN)*tn;
      if (s < S0 - 5. || s > S1 + 5.)
	continue;
      coord n = interface_normal (point, f);
      double alpha = plane_alpha (f[], n);
      coord v[12];
      int m = facets (n, alpha, v, 1.);
      double speed = sqrt (sq(u.x[]) + sq(u.y[]) + sq(u.z[]));
      for (int k = 0; k < m; k++)
	fprintf (fp, "%g %g %g %.3g\n", x + v[k].x*Delta, y + v[k].y*Delta, z + v[k].z*Delta,
		 speed);
      if (m > 0)
	fputc ('\n', fp);
    }
  fclose (fp);
}

event end (t = END_TIME)
{
  if (pid() == 0)
    fprintf (stderr, "end: t %.4f i %d, %lds\n", t, i, (long) (time (NULL) - wall0));
}
