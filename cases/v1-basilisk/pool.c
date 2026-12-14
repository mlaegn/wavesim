/**
# A pool floor in Basilisk: the 2D check of `wavesim slice pool` (docs/pool/results.md)

`v1.c` with a pool floor instead of V1's plane slope, at V1's size and on V1's grid: water 8 m
deep, flat for 120 m (15 depths, as in every made-up slice), then straight ramps given on the
command line as for `wavesim slice pool --ramp run:depth`, each rising at 1 in `run` to `depth`
metres, and a flat shelf from the last ramp to the right wall at 258 m. A solitary wave 2.4 m high
with its crest 60 m from the left wall, the fluids, the walls and the mesh all as in `v1.c`,
which passed against waveslice at level 12 (0.063 m).

The slice's own shelf stops six depths after the last ramp; here it runs on to 258 m, so that
the cells are V1's. The lip lands long before anything comes back from either wall.

    pool LEVEL FRAMES_FROM END_TIME [coarse:LEVEL:UNTIL:X0:X1] run:depth [run:depth ...]
    pool 12 9.5 13 6:0.96    # docs/pool/results.md's 1 in 6 floor (6:0.48 under 4 m), twice the size

`coarse:10:10:165:195` keeps the cells at level 10 everywhere until 10 s, and after that
outside x 165-195 m; only there, from then on, does the mesh go down to LEVEL. It is the check
in 2D of `pool-peel.c`'s way of saving cells: does a tube refined only from shortly before the
break, and only around it, come out as the one refined everywhere from the start?

Writes, in the current folder, as `v1.c` does: `case.json` for `cases/v1-steep/measure.py`,
`frames/f-<t>.bin` (f over x 150-258 m, z -2-6 m, every 0.025 s from FRAMES_FROM),
`frames/u-<t>.bin` (u and w 0.5 and 1 s after FRAMES_FROM, for the air) and `log`.
*/

#include "embed.h"
#include "navier-stokes/centered.h"
#include "two-phase.h"
#include "navier-stokes/conserving.h"
#include "tension.h"
#include "reduced.h"
#include "adapt-box.h"

#define G_ 9.81
#define DEPTH 8.
#define HEIGHT 2.4
#define CREST 60.
#define TOP 8.125 // -8 + 3 x 258/64
#define LENGTH 258.
#define FRAME_EVERY 0.025
#define WX0 150.
#define WX1 258.
#define WZ0 -2.
#define WZ1 6.

int LEVEL = 10, MINLEVEL = 9;
double uemax = 0.05; // m/s, the velocity error that refines the mesh

double END_TIME = 13., FRAMES_FROM = 9.5;
double COARSE_UNTIL = 0.; // with BOX_COARSE: level BOX_COARSE everywhere until then

/** The floor, as (x, still depth): the flat, the ramps, the shelf to the wall. */
#define MAXP 16
double PX[MAXP], PD[MAXP];
int NP = 0;

double bed_z (double x)
{
  for (int i = 0; i < NP - 1; i++)
    if (x <= PX[i + 1])
      return - (PD[i] + (PD[i + 1] - PD[i])*(x - PX[i])/(PX[i + 1] - PX[i]));
  return - PD[NP - 1];
}

/** The ramps, "run:depth" each, refused as `wavesim slice pool` refuses them. */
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
  if (n < 1 || x >= LENGTH - 10.) {
    fprintf (stderr, "at least one ramp, ending more than 10 m before the wall\n");
    exit (1);
  }
  PX[NP] = LENGTH, PD[NP] = above, NP++;
}

/** The SGN solitary wave, as in `make_case.py`'s `solitary()`. */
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

/** Walls left and right and at the bottom (free-slip, Basilisk's default), the bed free-slip,
an open top. */
u.n[embed] = dirichlet (0.);
u.t[embed] = neumann (0.);
u.n[top] = neumann (0.);
p[top] = dirichlet (0.);
pf[top] = dirichlet (0.);

int main (int argc, char * argv[])
{
  if (argc < 5) {
    fprintf (stderr, "usage: pool LEVEL FRAMES_FROM END_TIME [coarse:LEVEL:UNTIL:X0:X1] "
	     "run:depth [run:depth ...]\n");
    return 1;
  }
  LEVEL = atoi (argv[1]);
  FRAMES_FROM = atof (argv[2]);
  END_TIME = atof (argv[3]);
  int first = 4;
  if (!strncmp (argv[first], "coarse:", 7)) {
    if (sscanf (argv[first], "coarse:%d:%lf:%lf:%lf", &BOX_COARSE, &COARSE_UNTIL, &BOX_X0,
		&BOX_X1) != 4 || BOX_COARSE < 1 || BOX_COARSE >= LEVEL || BOX_X1 <= BOX_X0) {
      fprintf (stderr, "bad '%s' (coarse:LEVEL:UNTIL:X0:X1, LEVEL below %d)\n", argv[first],
	       LEVEL);
      return 1;
    }
    first++;
  }
  MINLEVEL = min (BOX_COARSE ? BOX_COARSE : LEVEL, 9);
  set_floor (argc - first, argv + first);
  size (LENGTH);
  origin (0., - DEPTH);
  rho1 = 1000., rho2 = 1.;
  mu1 = 1e-3, mu2 = 1.48e-5;
  f.sigma = 0.07;
  G.y = - G_;
  N = 64;
  CFL = 0.5;
  DT = 0.01;
  run();
}

double surface (double x)
{
  double eta, big, ub, ubx, ubxx;
  solitary (x, &eta, &big, &ub, &ubx, &ubxx);
  return eta;
}

void set_fields ()
{
  solid (cs, fs, y - bed_z (x));
  fraction (f, surface (x) - y);
  foreach() {
    double eta, big, ub, ubx, ubxx;
    solitary (x, &eta, &big, &ub, &ubx, &ubxx);
    double zeta = clamp (y - bed_z (x), 0., big);
    u.x[] = f[]*cs[]*(ub + (sq(big)/6. - sq(zeta)/2.)*ubxx);
    u.y[] = f[]*cs[]*(- zeta*ubx);
  }
}

event init (i = 0)
{
  mask (y > TOP ? top : none); // at N = 64: cells [4.09, 8.125] stay, [8.125, 12.16] go
  refine (level < MINLEVEL);
  do
    set_fields();
  while (adapt_wavelet ({cs, f, u.x, u.y}, (double[]){0.01, 0.01, uemax, uemax},
			BOX_COARSE ? BOX_COARSE : LEVEL, MINLEVEL).nf);
  set_fields();

  double dx = LENGTH/(1 << LEVEL);
  FILE * fp = fopen ("case.json", "w");
  fprintf (fp, "{\"code\": \"basilisk\", \"level\": %d, \"dx\": %.10g, "
	   "\"window\": [%g, %g, %g, %g], \"nx\": %d, \"nz\": %d, \"profile\": [",
	   LEVEL, dx, WX0, WX1, WZ0, WZ1,
	   (int) round ((WX1 - WX0)/dx), (int) round ((WZ1 - WZ0)/dx));
  for (int k = 0; k < NP; k++)
    fprintf (fp, "%s[%.10g, %.10g]", k ? ", " : "", PX[k], PD[k]);
  fprintf (fp, "], \"end_time\": %g, \"frames_from\": %g, \"frame_every\": %g",
	   END_TIME, FRAMES_FROM, FRAME_EVERY);
  if (BOX_COARSE)
    fprintf (fp, ", \"coarse\": {\"level\": %d, \"until\": %g, \"x\": [%g, %g]}",
	     BOX_COARSE, COARSE_UNTIL, BOX_X0, BOX_X1);
  fprintf (fp, "}\n");
  fclose (fp);
  system ("mkdir -p frames");
}

/** The adaptive mesh follows the surface, the bed and the flow; with `coarse:`, down to its
level until UNTIL, then to LEVEL inside the box only. */
event adapt (i++)
{
  if (BOX_COARSE)
    adapt_wavelet_box ({cs, f, u.x, u.y}, (double[]){0.01, 0.01, uemax, uemax},
		       t < COARSE_UNTIL ? BOX_COARSE : LEVEL, MINLEVEL);
  else
    adapt_wavelet ({cs, f, u.x, u.y}, (double[]){0.01, 0.01, uemax, uemax}, LEVEL, MINLEVEL);
}

event logfile (t += 0.05; t <= END_TIME)
{
  double area = 0., top = - HUGE;
  long cells = 0;
  foreach (reduction(+:area) reduction(+:cells) reduction(max:top)) {
    area += f[]*dv();
    cells++;
    if (f[] > 0.01 && f[] < 0.99 && y > top)
      top = y;
  }
  FILE * fp = fopen ("log", i == 0 ? "w" : "a");
  fprintf (fp, "t %.4f i %d dt %.3g cells %ld water %.3f top %.3f\n",
	   t, i, dt, cells, area, top);
  fclose (fp);
}

/** Samples on a uniform grid over x0-x1, z0-z1, at cell centres of the finest level. The bed
counts as water at rest. */
void sample_box (const char * path, scalar * list, double x0, double x1, double z0, double z1)
{
  double dx = LENGTH/(1 << LEVEL);
  int nx = round ((x1 - x0)/dx), nz = round ((z1 - z0)/dx);
  FILE * fp = fopen (path, "wb");
  float * row = malloc (nx*sizeof (float));
  for (scalar s in list)
    for (int k = 0; k < nz; k++) {
      double zp = z0 + (k + 0.5)*dx;
      for (int j = 0; j < nx; j++) {
	double xp = x0 + (j + 0.5)*dx;
	if (zp < bed_z (xp))
	  row[j] = s.i == f.i ? 1. : 0.;
	else {
	  double v = interpolate (s, xp, zp, linear = true);
	  row[j] = v == nodata ? 0. : v;
	}
      }
      fwrite (row, sizeof (float), nx, fp);
    }
  free (row);
  fclose (fp);
}

void sample (const char * name, scalar * list, double t)
{
  char path[80];
  sprintf (path, "frames/%s-%.3f.bin", name, t);
  sample_box (path, list, WX0, WX1, WZ0, WZ1);
}

event frames (t = FRAMES_FROM; t <= END_TIME + 1e-6; t += FRAME_EVERY)
{
  sample ("f", {f}, t);
}

event velocities (t = FRAMES_FROM + 0.5; t <= FRAMES_FROM + 1. + 1e-6; t += 0.5)
{
  sample ("u", {u.x, u.y}, t);
}
