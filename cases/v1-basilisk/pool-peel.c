/**
# A pool floor in 3D, peeling: what the peel does to the tube (docs/pool.md)

`pool.c`'s floor and wave in `v1-peel.c`'s strip: the water 8 m deep, flat for 120 m, the
ramps given on the command line, a shelf to the wall at 258 m, a solitary wave 2.4 m high with
its crest at 60 m, in a strip 16.125 m wide whose floor is shifted shoreward by z tan(ANGLE).
The depth lines then lie at ANGLE to the crest, so the wave breaks first at z = 0 and the break
runs across the strip. The sides are free-slip walls, mirrors: at z = 0 the floor is a peak,
the break peeling away from it both ways. The flat bed is the same shifted or not, so the
solitary wave starts as in `pool.c`, at t = 0, and only the ramps and the shelf's edge turn.
ANGLE 0 is the straight control: `pool.c` in 3D.

The domain is a cube 258 m on a side (as `v1-peel.c`'s `full` version): level 10 is 0.252 m,
level 12 0.063 m. No cell is larger than 1 m (level 8) below +4 m.

The vortex ratio needs 0.063 m cells (docs/pool.md), and a 3D run at 0.063 m throughout is
about 200 core-hours. Two things cut that, both given by `coarse:LEVEL:UNTIL:X0:X1`:

- until UNTIL, shortly before the face goes vertical, the cells are no finer than level LEVEL
  (0.252 m at 10) anywhere: the wave crossing the flat and the ramp does not need more;
- after UNTIL, the cells go down to the run's own level only for x in X0-X1, around the break,
  and stay at LEVEL elsewhere: a VOF surface is refined to the finest level wherever it is, and
  the surface outside the break is most of the surface.

`pool.c` takes the same argument, so that this way of saving cells can be checked in 2D against
the run refined everywhere from the start.

At UNTIL the whole state is saved to `coarse.dump`. If the case folder holds a file `restart`
(`run.sh` puts `coarse.dump` there when asked), the run starts from it instead of t = 0, so a
long fine phase can be stopped and run again without the coarse phase.

    pool-peel LEVEL ANGLE FRAMES_FROM END_TIME coarse:LEVEL:UNTIL:X0:X1 run:depth [...]
    pool-peel 12 20 10 12.4 coarse:10:10:165:195 6:0.96   # the 1 in 6 floor, depth lines at 20°

Writes `case.json`, and for each of three cross-sections, at z = 1, 8.06 and 15.1 m,
`sec-<z>/case.json` and `sec-<z>/frames/f-<t>.bin` in `pool.c`'s format (f over x 150-258 m,
z -2 to 6 m, every 0.025 s from FRAMES_FROM), so that `cases/v1-steep/measure.py
out/<run>/sec-<z>` measures each as a 2D run; `facets-<t>.txt`, the surface as triangles every
0.2 s from FRAMES_FROM; and `log`: one line every 0.05 s with the time, step, cells, water
volume per metre of width, wall-clock seconds and the most memory used so far.
*/

#include "grid/octree.h"
#include "embed.h"
#include "navier-stokes/centered.h"
#include "two-phase.h"
#include "navier-stokes/conserving.h"
#include "tension.h"
#include "reduced.h"
#include "fractions.h"
#include "adapt-box.h"
#include <time.h>

#define G_ 9.81
#define DEPTH 8.
#define LENGTH 258.
#define WIDTH 16.125 // 258/16: a cell edge of the octree
#define FILL 4. // no cell larger than 1 m below this height
#define HEIGHT 2.4
#define CREST 60.
#define FRAME_EVERY 0.025
#define WX0 150.
#define WX1 258.
#define WZ0 -2.
#define WZ1 6.

int LEVEL = 12, MINLEVEL = 8;
double ANGLE = 20.; // degrees
double END_TIME = 12.4, FRAMES_FROM = 10.;
double COARSE_UNTIL = 0.;
double uemax = 0.05;
int restarted = 0;
time_t wall0;
const double SECTIONS[] = {1., WIDTH/2., WIDTH - 1.};

/** The floor, as (x, still depth), as in `pool.c`. */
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

/** The floor shifted shoreward by z tan(ANGLE). */
double bed_z (double x, double z)
{
  return floor_z (x - z*tan (ANGLE*pi/180.));
}

void set_floor (int n, char * ramps[])
{
  double x = 15.*DEPTH, above = DEPTH;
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
  // the shifted ramps must still end well before the wall
  if (n < 1 || x + WIDTH*tan (ANGLE*pi/180.) >= LENGTH - 10.) {
    fprintf (stderr, "at least one ramp, ending more than 10 m before the wall at z = %g\n",
	     WIDTH);
    exit (1);
  }
  PX[NP] = LENGTH, PD[NP] = above, NP++;
}

/** The SGN solitary wave of `pool.c`, on the flat bed 8 m deep. */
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

u.n[embed] = dirichlet (0.);
u.t[embed] = neumann (0.);
u.r[embed] = neumann (0.);
u.n[top] = neumann (0.);
p[top] = dirichlet (0.);
pf[top] = dirichlet (0.);

int main (int argc, char * argv[])
{
  if (argc < 6) {
    fprintf (stderr, "usage: pool-peel LEVEL ANGLE FRAMES_FROM END_TIME "
	     "[coarse:LEVEL:UNTIL:X0:X1] run:depth [run:depth ...]\n");
    return 1;
  }
  LEVEL = atoi (argv[1]);
  ANGLE = atof (argv[2]);
  FRAMES_FROM = atof (argv[3]);
  END_TIME = atof (argv[4]);
  int first = 5;
  if (!strncmp (argv[first], "coarse:", 7)) {
    if (sscanf (argv[first], "coarse:%d:%lf:%lf:%lf", &BOX_COARSE, &COARSE_UNTIL, &BOX_X0,
		&BOX_X1) != 4 || BOX_COARSE < 1 || BOX_COARSE >= LEVEL || BOX_X1 <= BOX_X0) {
      fprintf (stderr, "bad '%s' (coarse:LEVEL:UNTIL:X0:X1, LEVEL below %d)\n", argv[first],
	       LEVEL);
      return 1;
    }
    first++;
  }
  MINLEVEL = min (BOX_COARSE ? BOX_COARSE : LEVEL, 8);
  set_floor (argc - first, argv + first);
  size (LENGTH);
  origin (0., - DEPTH, 0.);
  rho1 = 1000., rho2 = 1.;
  mu1 = 1e-3, mu2 = 1.48e-5;
  f.sigma = 0.07;
  G.y = - G_;
  N = 8;
  CFL = 0.5;
  DT = 0.01;
  wall0 = time (NULL);
  run();
}

void set_fields ()
{
  solid (cs, fs, y - bed_z (x, z) - 1e-3); // 1 mm up, as v1-peel.c: a bed exactly on the
					     // domain edge trips embed-tree.h in 3D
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

/** The finest level the mesh may reach now. */
int level_now ()
{
  return BOX_COARSE && t < COARSE_UNTIL ? BOX_COARSE : LEVEL;
}

void write_case (const char * path, double zs)
{
  double dx = LENGTH/(1 << LEVEL);
  double shift = zs < 0. ? 0. : zs*tan (ANGLE*pi/180.);
  FILE * fp = fopen (path, "w");
  fprintf (fp, "{\"code\": \"basilisk\", \"dims\": 3, \"level\": %d, \"dx\": %.10g, "
	   "\"angle\": %g, \"width\": %g, \"section_z\": %g, "
	   "\"window\": [%g, %g, %g, %g], \"nx\": %d, \"nz\": %d, \"profile\": [",
	   LEVEL, dx, ANGLE, WIDTH, zs, WX0, WX1, WZ0, WZ1,
	   (int) round ((WX1 - WX0)/dx), (int) round ((WZ1 - WZ0)/dx));
  // the floor under this section: the knots shifted, the flat from x = 0 and the shelf to
  // the wall
  fprintf (fp, "[0, %.10g]", PD[0]);
  for (int k = 1; k < NP - 1; k++)
    fprintf (fp, ", [%.10g, %.10g]", PX[k] + shift, PD[k]);
  fprintf (fp, ", [%.10g, %.10g]", LENGTH, PD[NP - 1]);
  fprintf (fp, "], \"end_time\": %g, \"frames_from\": %g, \"frame_every\": %g",
	   END_TIME, FRAMES_FROM, FRAME_EVERY);
  if (BOX_COARSE)
    fprintf (fp, ", \"coarse\": {\"level\": %d, \"until\": %g, \"x\": [%g, %g]}",
	     BOX_COARSE, COARSE_UNTIL, BOX_X0, BOX_X1);
  fprintf (fp, "}\n");
  fclose (fp);
}

/** The largest resident memory so far, in MB, from Linux's /proc (the run is in Docker). */
long peak_mb ()
{
  FILE * fp = fopen ("/proc/self/status", "r");
  if (!fp)
    return -1;
  char line[256];
  long kb = -1;
  while (fgets (line, sizeof line, fp))
    if (sscanf (line, "VmHWM: %ld kB", &kb) == 1)
      break;
  fclose (fp);
  return kb < 0 ? -1 : kb/1024;
}

event init (i = 0)
{
  mask (z > WIDTH ? front : none);
  if ((restarted = restore (file = "restart")))
    fprintf (stderr, "init: restarted at t %g, %ld cells, %lds\n", t, grid->tn,
	     (long) (time (NULL) - wall0));
  else {
    refine (level < MINLEVEL && y - Delta/2. < FILL);
    astats s;
    int pass = 0;
    do { // it can end up flipping a few cells back and forth, hence the cap
      set_fields();
      s = adapt_wavelet ({cs, f, u.x, u.y, u.z}, (double[]){0.01, 0.01, uemax, uemax, uemax},
			 level_now(), MINLEVEL);
      fprintf (stderr, "init: %d refined, %d coarsened, %ld cells, %lds\n",
	       s.nf, s.nc, grid->tn, (long) (time (NULL) - wall0));
    } while (s.nf > 100 && ++pass < 30);
    set_fields();
  }
  long by_level[20] = {0};
  foreach (serial)
    by_level[level]++;
  for (int l = 0; l < 20; l++)
    if (by_level[l])
      fprintf (stderr, "init: level %d (%.3g m): %ld cells\n", l, LENGTH/(1 << l), by_level[l]);
  if (getenv ("INIT_ONLY"))
    exit (0);

  write_case ("case.json", -1.);
  for (int k = 0; k < 3; k++) {
    char cmd[80], path[80];
    sprintf (cmd, "mkdir -p sec-%.2f/frames", SECTIONS[k]);
    system (cmd);
    sprintf (path, "sec-%.2f/case.json", SECTIONS[k]);
    write_case (path, SECTIONS[k]);
  }
}

/** As in `v1-peel.c`: the floating-point trap is off, and the fields are checked after each
step instead; a NaN prints the first cells that have it and stops the run (exit 5). */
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
  fprintf (stderr, "nancheck: t %.4f i %d: %ld cells with a NaN\n", t, i, bad);
  int shown = 0;
  foreach (serial)
    if (shown < 30 && (isnan (f[]) || isnan (u.x[]) || isnan (u.y[]) || isnan (u.z[])
		       || isnan (p[]) || isnan (cs[]))) {
      fprintf (stderr, "  x %.3f y %.3f z %.3f level %d cs %g f %g u %g %g %g p %g bed %.3f\n",
	       x, y, z, level, cs[], f[], u.x[], u.y[], u.z[], p[], bed_z (x, z));
      shown++;
    }
  exit (5);
}

/** The whole state at the switch, for a restart of the fine phase alone. */
event save (t = COARSE_UNTIL)
{
  if (BOX_COARSE && t > 0. && !restarted) {
    dump (file = "coarse.dump");
    fprintf (stderr, "save: coarse.dump at t %g, %ld cells, %lds\n", t, grid->tn,
	     (long) (time (NULL) - wall0));
  }
}

event adapt (i++)
{
  adapt_wavelet_box ({cs, f, u.x, u.y, u.z}, (double[]){0.01, 0.01, uemax, uemax, uemax},
		     level_now(), MINLEVEL);
}

event logfile (t += 0.05; t <= END_TIME)
{
  double vol = 0.;
  long cells = 0;
  foreach (reduction(+:vol) reduction(+:cells)) {
    vol += f[]*dv(); // dv() is cube(Delta)*cm[], and embed.h makes cm the fluid fraction cs
    cells++;
  }
  FILE * fp = fopen ("log", "a");
  fprintf (fp, "t %.4f i %d dt %.3g cells %ld water %.3f wall %ld mem %ld\n",
	   t, i, dt, cells, vol/WIDTH, (long) (time (NULL) - wall0), peak_mb());
  fclose (fp);
}

/** Each cross-section, as `pool.c` samples its window; below the bed counts as water. */
event frames (t = FRAMES_FROM; t <= END_TIME + 1e-6; t += FRAME_EVERY)
{
  double dx = LENGTH/(1 << LEVEL);
  int nx = round ((WX1 - WX0)/dx), nz = round ((WZ1 - WZ0)/dx);
  float * row = malloc (nx*sizeof (float));
  for (int s = 0; s < 3; s++) {
    double zs = SECTIONS[s];
    char path[80];
    sprintf (path, "sec-%.2f/frames/f-%.3f.bin", zs, t);
    FILE * fp = fopen (path, "wb");
    for (int k = 0; k < nz; k++) {
      double yp = WZ0 + (k + 0.5)*dx;
      for (int j = 0; j < nx; j++) {
	double xp = WX0 + (j + 0.5)*dx;
	if (yp < bed_z (xp, zs))
	  row[j] = 1.;
	else {
	  double v = interpolate (f, xp, yp, zs, linear = true);
	  row[j] = v == nodata ? 0. : v;
	}
      }
      fwrite (row, sizeof (float), nx, fp);
    }
    fclose (fp);
  }
  free (row);
}

/** The surface in 3D through the break, for pictures of the peel. */
event facets (t = FRAMES_FROM; t <= END_TIME + 1e-6; t += 0.2)
{
  char path[80];
  sprintf (path, "facets-%.3f.txt", t);
  FILE * fp = fopen (path, "w");
  output_facets (f, fp);
  fclose (fp);
}
