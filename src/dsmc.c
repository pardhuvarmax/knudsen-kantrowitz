/* dsmc.c - two-dimensional planar direct simulation Monte Carlo of a contracting inlet
 *
 * usage: dsmc mode M Kn eta alpha Lt tau_w sigma dx ppc T_end seed out
 *
 *   mode     0  inlet started from the free stream ("flowing")
 *            1  inlet started from hot stagnant gas behind a normal shock ("blocked")
 *            2  shock check: a uniform stream brought to rest by a solid wall (reflected shock)
 *            3  equilibrium box: relaxation of an anisotropic gas
 *   M        free-stream Mach number
 *   Kn       lambda / H with lambda = mu/rho sqrt(pi / (2 R T)); Kn <= 0 switches collisions off
 *   eta      throat ratio H_t / H
 *   alpha    length of the contraction / H
 *   Lt       length of the constant-area throat / H
 *   tau_w    wall temperature / free-stream total temperature
 *   sigma    accommodation coefficient (Maxwell: 1 fully diffuse, 0 specular)
 *   dx       cell size / H
 *   ppc      simulated particles per cell at free-stream density
 *   T_end    end time in units of H / sqrt(R T_inf)
 *   seed     integer seed of the random generator
 *   out      stem of the output files: out.hist (history) and out.fld (time-averaged field)
 *
 * The upstream and upper limits of the box are -0.8 and 1.25; DSMC_X0 and DSMC_Y1 change them.
 *
 * Gas: variable hard spheres (omega = 0.74), two rotational degrees of freedom (gamma = 1.4),
 * Borgnakke-Larsen exchange in one collision of five, no-time-counter pair selection with the nearest of
 * several candidate partners. Units: H = 1, free-stream density = 1, R T_inf = 1. Half domain, symmetry
 * plane at y = 0, vacuum behind the exit plane. Output formats are described in docs/data_format.md. */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static uint64_t s0, s1;
static inline uint64_t nx(void) {
  uint64_t a = s0, b = s1;
  s0 = b;
  a ^= a << 23;
  s1 = a ^ b ^ (a >> 17) ^ (b >> 26);
  return s1 + b;
}
static inline double U01(void) {
  return ((nx() >> 11) + 0.5) * (1.0 / 9007199254740992.0);
}
static double gs;
static int gh = 0;
static inline double G(void) {
  if (gh) {
    gh = 0;
    return gs;
  }
  double a, b, r;
  do {
    a = 2 * U01() - 1;
    b = 2 * U01() - 1;
    r = a * a + b * b;
  } while (r >= 1 || r == 0);
  r = sqrt(-2 * log(r) / r);
  gs = b * r;
  gh = 1;
  return a * r;
}
typedef struct {
  float x, y, u, v, w, e;
} P;
static P *p, *q;
static long n = 0, cap;
static int *cell, *cnt;
static double M, Kn, eta, al, Lt, tw, sig, dx, Uf, Le, X0, X1, Y1, Tw;
static int mode, nxg, nyg, N;
static inline double yw(double x) {
  return x < al ? 0.5 - (0.5 - 0.5 * eta) * x / al : 0.5 * eta;
}
static inline int side(double x, double y) {
  return mode < 2 && x > 0 && x < Le && y > yw(x);
}
static inline void add(double x, double y, double u, double v, double w, double e) {
  if (n >= cap) {
    fprintf(stderr, "cap\n");
    exit(1);
  }
  P *a = p + n++;
  a->x = x;
  a->y = y;
  a->u = u;
  a->v = v;
  a->w = w;
  a->e = e;
}
/* speed normal to a boundary, flux-weighted, for inward drift s*sqrt2 */
static double influx(double un) {
  double s = un / sqrt(2.);
  return (exp(-s * s) + sqrt(M_PI) * s * (1 + erf(s))) / sqrt(2 * M_PI);
}
static double vin(double un) {
  if (un > 4) {
    double v;
    do {
      v = un + G();
    } while (v <= 0 || U01() > v / (un + 6));
    return v;
  }
  double vm = 0.5 * (un + sqrt(un * un + 4)), fm = vm * exp(-.5 * (vm - un) * (vm - un));
  for (;;) {
    double v = U01() * (un + 6);
    if (v > 0 && U01() * fm < v * exp(-.5 * (v - un) * (v - un)))
      return v;
  }
}
static double hits = 0, qw = 0, fx = 0;
static int wall(double *x, double *y, P *a,
                double *t) { /* first hit with the two wall segments; returns 1 if hit */
  double best = 1e9;
  int bs = -1;
  double S[2][4] = {{0, .5, al, .5 * eta}, {al, .5 * eta, Le, .5 * eta}};
  for (int k = 0; k < 2; k++) {
    double ex = S[k][2] - S[k][0], ey = S[k][3] - S[k][1], den = a->u * ey - a->v * ex;
    if (fabs(den) < 1e-14)
      continue;
    double rx = S[k][0] - *x, ry = S[k][1] - *y, tt = (rx * ey - ry * ex) / den,
           ss = (rx * a->v - ry * a->u) / den;
    if (tt > 1e-12 && tt <= *t && ss >= 0 && ss <= 1 && tt < best) {
      best = tt;
      bs = k;
    }
  }
  if (bs < 0)
    return 0;
  double ex = S[bs][2] - S[bs][0], ey = S[bs][3] - S[bs][1], l = sqrt(ex * ex + ey * ey);
  ex /= l;
  ey /= l;
  double nxv = -ey, nyv = ex;
  double un = a->u * nxv + a->v * nyv, ut = a->u * ex + a->v * ey;
  double sg = un > 0 ? -1 : 1; /* outgoing side */
  *x += a->u * best;
  *y += a->v * best;
  *t -= best;
  double e0 = .5 * (a->u * a->u + a->v * a->v + a->w * a->w) + a->e;
  if (U01() < sig) {
    un = sg * sqrt(-2 * log(U01()) * Tw);
    ut = G() * sqrt(Tw);
    a->w = G() * sqrt(Tw);
    a->e = -log(U01()) * Tw;
  } else
    un = -un;
  a->u = un * nxv + ut * ex;
  a->v = un * nyv + ut * ey;
  *x += sg * nxv * 1e-6;
  *y += sg * nyv * 1e-6;
  hits++;
  qw += e0 - (.5 * (a->u * a->u + a->v * a->v + a->w * a->w) + a->e);
  return 1;
}
int main(int c, char **v) {
  if (c < 14) {
    fprintf(stderr, "see header\n");
    return 1;
  }
  mode = atoi(v[1]);
  M = atof(v[2]);
  Kn = atof(v[3]);
  eta = atof(v[4]);
  al = atof(v[5]);
  Lt = atof(v[6]);
  tw = atof(v[7]);
  sig = atof(v[8]);
  dx = atof(v[9]);
  double ppc = atof(v[10]), Tend = atof(v[11]);
  s0 = atoi(v[12]) * 0x9E3779B97F4A7C15ULL + 1;
  s1 = 0xD1B54A32D192ED03ULL ^ s0;
  for (int i = 0; i < 20; i++)
    nx();
  const double g = 1.4, w = .74;
  Uf = M * sqrt(g);
  Le = al + Lt;
  double T0 = 1 + .2 * M * M;
  Tw = tw * T0;
  X0 = getenv("DSMC_X0") ? atof(getenv("DSMC_X0")) : -.8;
  X1 = Le;
  Y1 = getenv("DSMC_Y1") ? atof(getenv("DSMC_Y1")) : 1.25;
  if (mode >= 2) {
    X0 = 0;
    X1 = al;
    Y1 = eta;
  }
  nxg = ceil((X1 - X0) / dx);
  nyg = ceil(Y1 / dx);
  N = nxg * nyg;
  int NC = 2 * N;
  /* cell volumes; a cell cut by the wall has one part inside the duct and one outside (8 x 8 sampling) */
  double *vol = calloc(NC, 8);
  for (int i = 0; i < nxg; i++)
    for (int j = 0; j < nyg; j++)
      for (int a = 0; a < 8; a++)
        for (int b = 0; b < 8; b++) {
          double x = X0 + (i + (a + .5) / 8) * dx, y = (j + (b + .5) / 8) * dx;
          if (x < X1 && y < Y1)
            vol[j * nxg + i + N * side(x, y)] += dx * dx / 64;
        }
  double F = dx * dx / ppc;
  cap = (long)((X1 - X0) * Y1 / F * 4.5) + 100000;
  p = malloc(cap * sizeof(P));
  q = malloc(cap * sizeof(P));
  cell = malloc(cap * 4);
  cnt = malloc((NC + 1) * 4);
  /* initial state */
  double r2 = (g + 1) * M * M / ((g - 1) * M * M + 2);
  long n0 = (X1 - X0) * Y1 / F;
  for (long i = 0; i < n0; i++) {
    double x = X0 + U01() * (X1 - X0), y = U01() * Y1;
    if (mode == 1 && x > 0 && !side(x, y)) {
      int m = (int)r2 + (U01() < r2 - (int)r2);
      for (int k = 0; k < m; k++)
        add(x, y, G() * sqrt(T0), G() * sqrt(T0), G() * sqrt(T0), -log(U01()) * T0);
    } else if (mode == 3)
      add(x, y, G() * sqrt(1.8), G() * sqrt(.3), G() * sqrt(.3),
          -log(U01()) * 1.); /* anisotropic, out of balance */
    else
      add(x, y, Uf + G(), G(), G(), -log(U01()));
  }
  /* reference mean free path and VHS cross-section */
  double lam = Kn * 2 * (7 - 2 * w) * (5 - 2 * w) / 15 / M_PI, S0 = Kn > 0 ? 1 / (sqrt(2.) * lam) : 0,
         cs = S0 * pow(4., w - .5) / tgamma(2.5 - w); /* sigma_T = cs g^-(2w-1) */
  float *scm = malloc(NC * 4);
  for (int i = 0; i < NC; i++)
    scm[i] = cs * pow(Uf + 3, 2 - 2 * w);
  double cmx = mode == 3 ? 1 : Uf + 2;
  /* time step: a fraction of the cell transit time and of the collision time behind the shock */
  double dt = .45 * dx / cmx;
  if (Kn > 0) {
    double tc = .3 * lam / 1.6;
    if (mode < 3 && dt > tc)
      dt = tc;
  }
  if (mode == 3)
    dt = .1 * lam / 1.6;
  int ns = ceil(Tend / dt), nav = ns / 2;
  double *A = calloc(NC * 7, 8);
  long navg = 0;
  double fl = 0, colls = 0;
  FILE *fh;
  char nm[300];
  sprintf(nm, "%s.hist", v[13]);
  fh = fopen(nm, "w");
  double inacc = 0, topacc = 0, thr = 0, thr2 = 0;
  int nout = ns / 80 < 1 ? 1 : ns / 80;
  double wint = 0;
  double bm = .76 / 1.76, bM = pow(bm, .76) * (1 - bm);
  for (int it = 0; it < ns; it++) {
    /* 1. move particles and reflect them from the walls */
    long nold = n;
    for (long i = 0; i < n;) {
      P *a = p + i;
      double x = a->x, y = a->y, t = dt;
      int dead = 0;
      for (int k = 0; k < 20; k++) {
        double xn = x + a->u * t, yn = y + a->v * t;
        if (mode < 2) {
          int near = (xn > 0 && x < Le) && !(x > 0 && xn < Le && (y > yw(x)) == (yn > yw(xn)));
          if (near) {
            double tt = t;
            double xo = x, yo = y; /* symmetry plane first? */
            if (!(yn < 0 && -y / a->v < 1e-12)) {
              if (wall(&x, &y, a, &tt)) {
                t = tt;
                if (y < 0) {
                  y = -y;
                  a->v = -a->v;
                }
                continue;
              }
            }
            x = xo;
            y = yo;
          }
        }
        if (yn < 0) {
          yn = -yn;
          a->v = -a->v;
        }
        if (mode >= 2) {
          if (yn > Y1) {
            yn = 2 * Y1 - yn;
            a->v = -a->v;
          }
          if (xn > X1) {
            xn = 2 * X1 - xn;
            a->u = -a->u;
          }
          if (mode == 3 && xn < 0) {
            xn = -xn;
            a->u = -a->u;
          }
        }
        x = xn;
        y = yn;
        break;
      }
      if (x >= X1 || x < X0 || y >= Y1 || y < 0) {
        if (mode < 2 && x >= X1 && y < .5 * eta) {
          fl++;
          wint++;
        }
        dead = 1;
      }
      if (dead) {
        p[i] = p[--n];
      } else {
        a->x = x;
        a->y = y;
        i++;
      }
    }
    (void)nold;
    if (mode != 3) {
      /* 2. inflow through the upstream and upper boundaries */
      inacc += influx(Uf) * Y1 * dt / F;
      int m = inacc;
      inacc -= m;
      for (int k = 0; k < m; k++) {
        double u = vin(Uf);
        double x = X0 + U01() * u * dt;
        add(x, U01() * Y1, u, G(), G(), -log(U01()));
      }
      if (mode < 2) {
        topacc += influx(0) * (X1 - X0) * dt / F;
        m = topacc;
        topacc -= m;
        for (int k = 0; k < m; k++) {
          double vv = sqrt(-2 * log(U01()));
          double y = Y1 - U01() * vv * dt, x = X0 + U01() * (X1 - X0);
          if (y > 0 && y < Y1)
            add(x, y, Uf + G(), -vv, G(), -log(U01()));
        }
      }
    }
    /* 3. sort particles into cells */
    memset(cnt, 0, (NC + 1) * 4);
    for (long i = 0; i < n; i++) {
      int ci = (p[i].x - X0) / dx, cj = p[i].y / dx;
      if (ci >= nxg)
        ci = nxg - 1;
      if (cj >= nyg)
        cj = nyg - 1;
      cell[i] = cj * nxg + ci + N * side(p[i].x, p[i].y);
      cnt[cell[i] + 1]++;
    }
    for (int i = 0; i < NC; i++)
      cnt[i + 1] += cnt[i];
    {
      int *o = malloc(NC * 4);
      memcpy(o, cnt, NC * 4);
      for (long i = 0; i < n; i++)
        q[o[cell[i]]++] = p[i];
      free(o);
      P *t = p;
      p = q;
      q = t;
    }
    if (Kn > 0)
      for (int k = 0; k < NC; k++) {
        int b = cnt[k], m = cnt[k + 1] - b;
        if (m < 2 || vol[k] <= 0)
          continue;
        /* 4. collisions */
        double ncol =
            .5 * m * (m - 1) * F * scm[k] * dt / (vol[k] < dx * dx / 20 ? dx * dx / 20 : vol[k]) + U01();
        int nc = ncol;
        if (nc > 4 * m)
          nc = 4 * m;
        for (int l = 0; l < nc; l++) {
          int i = U01() * m, j = -1;
          double bd = 1e9;
          int tr = m - 1 < 6 ? m - 1 : 6;
          for (int z = 0; z < tr; z++) {
            int jj = U01() * m;
            if (jj == i)
              continue;
            double ddx = p[b + i].x - p[b + jj].x, ddy = p[b + i].y - p[b + jj].y, d = ddx * ddx + ddy * ddy;
            if (d < bd) {
              bd = d;
              j = jj;
            }
          }
          if (j < 0)
            j = (i + 1) % m;
          P *a = p + b + i, *d = p + b + j;
          double gu = a->u - d->u, gv = a->v - d->v, gw = a->w - d->w, g2 = gu * gu + gv * gv + gw * gw;
          if (g2 < 1e-20)
            continue;
          double gr = sqrt(g2), sc = cs * pow(gr, 2 - 2 * w);
          if (sc > scm[k])
            scm[k] = sc;
          if (U01() * scm[k] > sc)
            continue;
          colls++;
          if (U01() < .2) {
            double Ec = .25 * g2 + a->e + d->e, x;
            do {
              x = U01();
            } while (U01() * bM > pow(x, .76) * (1 - x));
            double Er = (1 - x) * Ec;
            double r = U01();
            a->e = r * Er;
            d->e = (1 - r) * Er;
            gr = sqrt(4 * x * Ec);
          }
          double ct = 2 * U01() - 1, st = sqrt(1 - ct * ct), ph = 2 * M_PI * U01(), cu = .5 * (a->u + d->u),
                 cv = .5 * (a->v + d->v), cw = .5 * (a->w + d->w);
          gu = .5 * gr * ct;
          gv = .5 * gr * st * cos(ph);
          gw = .5 * gr * st * sin(ph);
          a->u = cu + gu;
          a->v = cv + gv;
          a->w = cw + gw;
          d->u = cu - gu;
          d->v = cv - gv;
          d->w = cw - gw;
        }
      }
    if (it >= nav && it % 4 == 0) {
      /* 5. sample the second half of the run */
      navg++;
      for (int k = 0; k < NC; k++)
        for (int i = cnt[k]; i < cnt[k + 1]; i++) {
          double *a = A + 7 * k;
          P *z = p + i;
          a[0]++;
          a[1] += z->u;
          a[2] += z->v;
          a[3] += z->u * z->u + z->v * z->v + z->w * z->w;
          a[4] += z->e;
          a[5] += z->u * z->u;
        }
    }
    if ((it + 1) % nout == 0) {
      /* 6. write the history: capture through the exit plane over the last interval */
      double f = wint * F / (nout * dt) / (Uf * .5);
      if (it >= nav) {
        thr += f;
        thr2++;
      }
      wint = 0;
      double a0 = 0, a1 = 0, a2 = 0, tx = 0, ty = 0, er = 0;
      if (mode == 3) {
        for (long i = 0; i < n; i++) {
          tx += p[i].u * p[i].u;
          ty += p[i].v * p[i].v + p[i].w * p[i].w;
          er += p[i].e;
        }
        a0 = tx / n;
        a1 = ty / n / 2;
        a2 = er / n;
      }
      fprintf(fh, "%g %g %ld %g %g %g %g\n", (it + 1) * dt, f, n, colls * F / ((it + 1) * dt), a0, a1, a2);
      fflush(fh);
    }
  }
  fclose(fh);
  sprintf(nm, "%s.fld", v[13]);
  fh = fopen(nm, "wb");
  int hd[3] = {nxg, nyg, 2};
  fwrite(hd, 4, 3, fh);
  double hh[4] = {X0, dx, Le, eta};
  fwrite(hh, 8, 4, fh);
  for (int k = 0; k < NC; k++) {
    double *a = A + 7 * k, m = a[0];
    float o[5] = {0, 0, 0, 0, 0};
    if (m > 0 && vol[k] > 0) {
      double u = a[1] / m, vv = a[2] / m;
      o[0] = m / navg * F / vol[k];
      o[1] = u;
      o[2] = vv;
      o[3] = (a[3] / m - u * u - vv * vv) / 3;
      o[4] = a[4] / m;
    }
    fwrite(o, 4, 5, fh);
  }
  fclose(fh);
  printf("%s mode %d M %g Kn %g eta %g al %g tw %g sig %g dx %g steps %d n %ld capture %.4f\n", v[13], mode,
         M, Kn, eta, al, tw, sig, dx, ns, n, thr / (thr2 > 0 ? thr2 : 1));
  return 0;
}
