/* Continuous-time Green's-function (projector) Monte Carlo for the quantum-spin-ice ring model
       H = -g sum_h (W_h + W_h^dag),  g = 1,
   in the flip-connected sector of the initial ice state. No importance sampling (flat guiding function).
   Each walker performs a continuous-time random walk on ice configurations (rate 1 per flippable hexagon)
   and carries the weight exp( int (n_f + ET) dt ), so the population samples e^{-tau (H - ET)} |1>.
   Mixed energy estimator (exact): E0 = -< n_f >.
   Pure estimators by forward walking: each walker carries tags set at T0 and inherited by its descendants;
   tags are averaged over the population at T0 + lagmax + tfw.
     tag S_f   = |P_T(k)|^2 / N averaged over the k-family f, at T0
     tag C_f,m = Re P_T(k, T0) . P_T(k, T0 + m dl)^* / N averaged over the family.
   Input: the same cluster file as qmc.c. Output: lines "E" and "FW" with one estimate each.
   Usage: gfmc input nwalk dtau tproj tfw nlag dlag ncycles seed outfile */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

static int N, NH, NC, NK, NKF, (*hs)[6], *nnb, **nb, *fcnt, *kfam;
static double (*pos)[3], (*kv)[3], (*khat)[3]; static int (*sg)[3];
static double *cr, *ci;            /* phases [i*NK + q] */
static uint64_t S4[4];
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static uint64_t nxt(void) { uint64_t r = rotl(S4[1] * 5, 7) * 9, t = S4[1] << 17; S4[2] ^= S4[0]; S4[3] ^= S4[1]; S4[1] ^= S4[2]; S4[0] ^= S4[3]; S4[2] ^= t; S4[3] = rotl(S4[3], 45); return r; }
static double U01(void) { return ((nxt() >> 11) + 0.5) * 0x1.0p-53; }

typedef struct {
  int8_t *s;            /* spins */
  int *fl, nf, *fpos;   /* list of flippable hexagons and their positions (-1 if not) */
  double *Pr, *Pi;      /* P(k) components [q*3 + c] */
  double *tag;          /* forward-walking tags */
  double logw;
} walker;
static int NTAG, NLAG;
static int alt(const int8_t *s, int h) { for (int k = 0; k < 6; k++) if (s[hs[h][k]] != -s[hs[h][(k + 1) % 6]]) return 0; return 1; }
static void setfl(walker *w, int h, int on) {
  if (on && w->fpos[h] < 0) { w->fpos[h] = w->nf; w->fl[w->nf++] = h; }
  else if (!on && w->fpos[h] >= 0) { int p = w->fpos[h], last = w->fl[--w->nf]; w->fl[p] = last; w->fpos[last] = p; w->fpos[h] = -1; }
}
static void init_walker(walker *w, const int8_t *s0) {
  w->s = malloc(N); memcpy(w->s, s0, N);
  w->fl = malloc(sizeof(int) * NH); w->fpos = malloc(sizeof(int) * NH); w->nf = 0;
  for (int h = 0; h < NH; h++) w->fpos[h] = -1;
  for (int h = 0; h < NH; h++) if (alt(w->s, h)) setfl(w, h, 1);
  w->Pr = calloc(NK * 3, sizeof(double)); w->Pi = calloc(NK * 3, sizeof(double));
  for (int i = 0; i < N; i++) for (int q = 0; q < NK; q++) for (int c = 0; c < 3; c++) { double v = 0.5 * w->s[i] * sg[i][c]; w->Pr[q * 3 + c] += v * cr[i * NK + q]; w->Pi[q * 3 + c] += v * ci[i * NK + q]; }
  w->tag = calloc(NTAG, sizeof(double)); w->logw = 0;
}
static void copy_walker(walker *d, const walker *s) {
  memcpy(d->s, s->s, N); memcpy(d->fl, s->fl, sizeof(int) * NH); memcpy(d->fpos, s->fpos, sizeof(int) * NH); d->nf = s->nf;
  memcpy(d->Pr, s->Pr, sizeof(double) * NK * 3); memcpy(d->Pi, s->Pi, sizeof(double) * NK * 3); memcpy(d->tag, s->tag, sizeof(double) * NTAG); d->logw = s->logw;
}
static void flip(walker *w, int h) {
  for (int k = 0; k < 6; k++) { int i = hs[h][k]; double v = -w->s[i]; w->s[i] = -w->s[i];
    for (int q = 0; q < NK; q++) { double a = v * cr[i * NK + q], b = v * ci[i * NK + q];
      for (int c = 0; c < 3; c++) { w->Pr[q * 3 + c] += a * sg[i][c]; w->Pi[q * 3 + c] += b * sg[i][c]; } } }
  setfl(w, h, alt(w->s, h));
  for (int b = 0; b < nnb[h]; b++) { int y = nb[h][b]; setfl(w, y, alt(w->s, y)); }
}
/* propagate one walker for time dt; returns log weight increment int (nf + ET) dt */
static double propagate(walker *w, double dt, double ET) {
  double t = 0, lw = 0;
  while (1) {
    double rate = w->nf; if (rate <= 0) { lw += (0 + ET) * (dt - t); break; }
    double wait = -log(U01()) / rate;
    if (t + wait >= dt) { lw += (w->nf + ET) * (dt - t); break; }
    lw += (w->nf + ET) * wait; t += wait;
    flip(w, w->fl[(int)(U01() * w->nf)]);
  }
  return lw;
}
/* transverse family-averaged quantities */
static void PT(const walker *w, int q, double *ar, double *ai) {
  double dr = 0, di = 0; for (int c = 0; c < 3; c++) { dr += w->Pr[q * 3 + c] * khat[q][c]; di += w->Pi[q * 3 + c] * khat[q][c]; }
  for (int c = 0; c < 3; c++) { ar[c] = w->Pr[q * 3 + c] - dr * khat[q][c]; ai[c] = w->Pi[q * 3 + c] - di * khat[q][c]; }
}
int main(int argc, char **argv) {
  if (argc < 11) { fprintf(stderr, "usage: gfmc input nwalk dtau tproj tfw nlag dlag ncycles seed outfile\n"); return 1; }
  FILE *f = fopen(argv[1], "r"); int W0 = atoi(argv[2]); double dtau = atof(argv[3]), tproj = atof(argv[4]), tfw = atof(argv[5]);
  NLAG = atoi(argv[6]); double dlag = atof(argv[7]); int ncyc = atoi(argv[8]); uint64_t seed = strtoull(argv[9], 0, 10);
  for (int i = 0; i < 4; i++) { seed += 0x9e3779b97f4a7c15ULL; uint64_t z = seed; z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL; S4[i] = z ^ (z >> 31); }
  if (fscanf(f, "%d %d %d %d %d", &N, &NH, &NC, &NK, &NKF) != 5) return 2;
  hs = malloc(sizeof(int[6]) * NH); pos = malloc(sizeof(double[3]) * N); sg = malloc(sizeof(int[3]) * N); kv = malloc(sizeof(double[3]) * NK); khat = malloc(sizeof(double[3]) * NK); kfam = malloc(sizeof(int) * NK);
  int8_t *s0 = malloc(N); int tmp;
  for (int h = 0; h < NH; h++) for (int k = 0; k < 6; k++) fscanf(f, "%d", &hs[h][k]);
  for (int c = 0; c < NC * 4; c++) fscanf(f, "%d", &tmp);
  for (int i = 0; i < N; i++) { int sv; fscanf(f, "%lf %lf %lf %d %d %d %d", &pos[i][0], &pos[i][1], &pos[i][2], &sg[i][0], &sg[i][1], &sg[i][2], &sv); s0[i] = sv; }
  for (int q = 0; q < NK; q++) { fscanf(f, "%lf %lf %lf %d", &kv[q][0], &kv[q][1], &kv[q][2], &kfam[q]); double kk = sqrt(kv[q][0] * kv[q][0] + kv[q][1] * kv[q][1] + kv[q][2] * kv[q][2]); for (int c = 0; c < 3; c++) khat[q][c] = kv[q][c] / kk; }
  fclose(f);
  fcnt = calloc(NKF, sizeof(int)); for (int q = 0; q < NK; q++) fcnt[kfam[q]]++;
  /* neighbour hexagons */
  int *scnt = calloc(N, sizeof(int)), (*sh)[8] = malloc(sizeof(int[8]) * N);
  for (int h = 0; h < NH; h++) for (int k = 0; k < 6; k++) { int s = hs[h][k]; if (scnt[s] < 8) sh[s][scnt[s]++] = h; }
  nnb = calloc(NH, sizeof(int)); nb = malloc(sizeof(int *) * NH);
  for (int h = 0; h < NH; h++) { nb[h] = malloc(sizeof(int) * 64);
    for (int k = 0; k < 6; k++) { int s = hs[h][k]; for (int m = 0; m < scnt[s]; m++) { int y = sh[s][m]; if (y == h) continue; int d = 0; for (int z = 0; z < nnb[h]; z++) if (nb[h][z] == y) d = 1; if (!d && nnb[h] < 64) nb[h][nnb[h]++] = y; } } }
  cr = malloc(sizeof(double) * N * NK); ci = malloc(sizeof(double) * N * NK);
  for (int i = 0; i < N; i++) for (int q = 0; q < NK; q++) { double ph = kv[q][0] * pos[i][0] + kv[q][1] * pos[i][1] + kv[q][2] * pos[i][2]; cr[i * NK + q] = cos(ph); ci[i * NK + q] = -sin(ph); }
  /* tags: [0, NKF) equal-time S; then P0 (NK*6); then C (NKF * (NLAG+1)) */
  int offP0 = NKF, offC = NKF + NK * 6; NTAG = offC + NKF * (NLAG + 1);
  int cap = 3 * W0 + 16; walker *pop = malloc(sizeof(walker) * cap), *nw = malloc(sizeof(walker) * cap);
  for (int i = 0; i < cap; i++) { init_walker(&pop[i], s0); init_walker(&nw[i], s0); }
  int nwk = W0; double ET = -(double)pop[0].nf;
  FILE *out = fopen(argv[10], "w");
  double tcyc = NLAG * dlag + tfw; int stepsLag = (int)lround(dlag / dtau), stepsCyc = (int)lround(tcyc / dtau), stepsProj = (int)lround(tproj / dtau);
  long step = 0; double Eacc = 0; long Ecnt = 0;
  for (int cyc = -1; cyc < ncyc; cyc++) {
    int nsteps = cyc < 0 ? stepsProj : stepsCyc;
    for (int st = 0; st < nsteps; st++, step++) {
      /* set tags at the start of a cycle */
      if (cyc >= 0 && st == 0) for (int a = 0; a < nwk; a++) { walker *w = &pop[a]; memset(w->tag, 0, sizeof(double) * NTAG);
        for (int q = 0; q < NK; q++) { double ar[3], ai[3]; PT(w, q, ar, ai); double v = 0;
          for (int c = 0; c < 3; c++) { v += ar[c] * ar[c] + ai[c] * ai[c]; w->tag[offP0 + q * 6 + c] = ar[c]; w->tag[offP0 + q * 6 + 3 + c] = ai[c]; }
          w->tag[kfam[q]] += v / (N * fcnt[kfam[q]]); } }
      if (cyc >= 0 && st % stepsLag == 0 && st / stepsLag <= NLAG) { int m = st / stepsLag;
        for (int a = 0; a < nwk; a++) { walker *w = &pop[a];
          for (int q = 0; q < NK; q++) { double ar[3], ai[3]; PT(w, q, ar, ai); double v = 0;
            for (int c = 0; c < 3; c++) v += w->tag[offP0 + q * 6 + c] * ar[c] + w->tag[offP0 + q * 6 + 3 + c] * ai[c];
            w->tag[offC + kfam[q] * (NLAG + 1) + m] += v / (N * fcnt[kfam[q]]); } } }
      /* propagate and branch */
      double Esum = 0, wsum = 0; int nn = 0;
      for (int a = 0; a < nwk; a++) {
        double lw = propagate(&pop[a], dtau, ET);
        double wgt = exp(lw);
        Esum += wgt * (-(double)pop[a].nf); wsum += wgt;
        int ncopy = (int)(wgt + U01());
        for (int c = 0; c < ncopy && nn < cap; c++) copy_walker(&nw[nn++], &pop[a]);
      }
      walker *tp = pop; pop = nw; nw = tp; nwk = nn;
      if (nwk == 0) { fprintf(stderr, "population died\n"); return 3; }
      double Est = Esum / wsum;
      ET = Est - 0.1 / dtau * log((double)nwk / W0);       /* population control */
      if (cyc >= 0) { Eacc += Est; Ecnt++; }
    }
    if (cyc >= 0) {   /* forward-walking average: every walker counts once (its descendants carry the weight) */
      double *avg = calloc(NTAG, sizeof(double));
      for (int a = 0; a < nwk; a++) for (int u = 0; u < NTAG; u++) avg[u] += pop[a].tag[u];
      fprintf(out, "FW %d nwalk %d E %.8f S", cyc, nwk, Eacc / Ecnt);
      for (int u = 0; u < NKF; u++) fprintf(out, " %.8f", avg[u] / nwk);
      fprintf(out, " C");
      for (int u = 0; u < NKF * (NLAG + 1); u++) fprintf(out, " %.8f", avg[offC + u] / nwk);
      fprintf(out, "\n"); fflush(out); free(avg); Eacc = 0; Ecnt = 0;
    }
  }
  fclose(out);
  return 0;
}
