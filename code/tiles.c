/*
 * Integer tile predicate for one horizontal bond (Section 4 of the paper).
 *
 * Usage:  tiles L B SIGMA KMAX ANUM ADEN NTRIALS [dump]
 *   L          side of each square (integer, physical units)
 *   B          tile side in grid units (grid unit u = 1/1024), B | 1024
 *   SIGMA      band width in grid units
 *   KMAX       number of bands (cap = KMAX*SIGMA grid units)
 *   ANUM/ADEN  appetite alpha as a fraction
 *   NTRIALS    number of rectangles to read from stdin
 *   dump       if present, print every certified radius (for testing)
 *
 * Input on stdin: for each trial, 2L^2 blocks of 34 bytes, one per unit
 * square [a,a+1)x[b,b+1) of the rectangle [0,2L]x[0,L], ordered by b, then a.
 * A block is a 32-bit word w (big-endian) followed by 24 ten-bit integers
 * x1,y1,...,x12,y12 read most significant bit first.  The number of points is
 * n = #{k in 1..12 : w < T_k}; point m (m <= n) lies in the closed grid cell
 * [1024a+x_m, 1024a+x_m+1] x [1024b+y_m, 1024b+y_m+1].
 *
 * Output: one line per trial:
 *   good long crossS crossT ncenters sum_h min_h ncapped
 * (h in grid units).  All geometric decisions use integer arithmetic.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

static const uint32_t TK[12] = {2714937127u, 1134906958u, 344891874u, 81553512u,
                                15718922u, 2552004u, 357518u, 44019u, 4832u,
                                478u, 43u, 3u};
#define UNITS 1024
#define UNMARKED 0xFFFFu

typedef long long ll;

static ll isqrt_floor(ll m) {           /* largest r with r*r <= m */
    if (m <= 0) return 0;
    ll r = 0, bit = 1LL << 40;
    while (bit > m) bit >>= 2;
    while (bit) {
        if (m >= r + bit) { m -= r + bit; r = (r >> 1) + bit; }
        else r >>= 1;
        bit >>= 2;
    }
    return r;
}
static ll isqrt_ceil(ll m) {            /* smallest r with r*r >= m */
    ll r = isqrt_floor(m);
    return (r * r == m) ? r : r + 1;
}

/* per alignment class: tile offsets sorted by entry band and by marking band */
typedef struct {
    int32_t *in_off;  int *in_start;    /* in_start[k]..in_start[k+1]-1 : k_in == k */
    int32_t *out_off; int *out_start;   /* out_start[k].. : k_out == k */
} cls_t;

static int L, B, SIG, KMAX; static ll ANUM, ADEN;
static int MT;                 /* margin in tiles */
static int PW, QW, WID, HEI;   /* tiles across the rectangle; array width/height */
static cls_t *cls;

static void gap_far(int r, int dp, ll *gap, ll *far) {
    /* center cell [r, r+1] (relative to its tile corner), tile [B dp, B dp + B] */
    ll lo = (ll)B * dp, hi = lo + B;
    ll g = 0;
    if (lo - (r + 1) > g) g = lo - (r + 1);
    if (r - hi > g) g = r - hi;
    ll f1 = hi - r, f2 = (r + 1) - lo;
    *gap = g; *far = f1 > f2 ? f1 : f2;
}

static void build_classes(void) {
    cls = calloc((size_t)B * B, sizeof(cls_t));
    int R = MT;   /* offsets range */
    int nside = 2 * R + 1;
    int *kin = malloc(sizeof(int) * nside * nside);
    int *kout = malloc(sizeof(int) * nside * nside);
    ll cap = (ll)KMAX * SIG;
    for (int rx = 0; rx < B; rx++) for (int ry = 0; ry < B; ry++) {
        cls_t *c = &cls[rx * B + ry];
        int nin = 0;
        int *cin = calloc(KMAX + 1, sizeof(int)), *cout = calloc(KMAX + 1, sizeof(int));
        for (int dq = -R; dq <= R; dq++) for (int dp = -R; dp <= R; dp++) {
            ll gx, fx, gy, fy;
            gap_far(rx, dp, &gx, &fx);
            gap_far(ry, dq, &gy, &fy);
            ll mind2 = gx * gx + gy * gy, maxd2 = fx * fx + fy * fy;
            int idx = (dq + R) * nside + (dp + R);
            kin[idx] = -1; kout[idx] = -1;
            if (mind2 >= cap * cap) continue;           /* never enters a band < KMAX */
            int ki = (int)(isqrt_floor(mind2) / SIG);
            if (ki >= KMAX) continue;
            kin[idx] = ki; cin[ki]++; nin++;
            int ko = (int)((isqrt_ceil(maxd2) + SIG - 1) / SIG);
            if (ko <= KMAX - 2) { kout[idx] = ko; cout[ko]++; }
        }
        c->in_start = malloc(sizeof(int) * (KMAX + 1));
        c->out_start = malloc(sizeof(int) * (KMAX + 1));
        int s = 0;
        for (int k = 0; k < KMAX; k++) { c->in_start[k] = s; s += cin[k]; }
        c->in_start[KMAX] = s;
        int so = 0;
        for (int k = 0; k < KMAX; k++) { c->out_start[k] = so; so += cout[k]; }
        c->out_start[KMAX] = so;
        c->in_off = malloc(sizeof(int32_t) * (s + 1));
        c->out_off = malloc(sizeof(int32_t) * (so + 1));
        int *fi = calloc(KMAX + 1, sizeof(int)), *fo = calloc(KMAX + 1, sizeof(int));
        for (int dq = -R; dq <= R; dq++) for (int dp = -R; dp <= R; dp++) {
            int idx = (dq + R) * nside + (dp + R);
            int32_t lin = (int32_t)dq * WID + dp;
            if (kin[idx] >= 0) { int k = kin[idx]; c->in_off[c->in_start[k] + fi[k]++] = lin; }
            if (kout[idx] >= 0) { int k = kout[idx]; c->out_off[c->out_start[k] + fo[k]++] = lin; }
        }
        free(cin); free(cout); free(fi); free(fo);
        (void)nin;
    }
    free(kin); free(kout);
}

/* union-find */
static int *par;
static int fnd(int x) { while (par[x] != x) { par[x] = par[par[x]]; x = par[x]; } return x; }
static void uni(int a, int b) { a = fnd(a); b = fnd(b); if (a != b) par[a] = b; }

int main(int argc, char **argv) {
    if (argc < 8) { fprintf(stderr, "usage\n"); return 2; }
    L = atoi(argv[1]); B = atoi(argv[2]); SIG = atoi(argv[3]); KMAX = atoi(argv[4]);
    ANUM = atoll(argv[5]); ADEN = atoll(argv[6]);
    int ntr = atoi(argv[7]);
    int dump = argc > 8;
    if (UNITS % B) { fprintf(stderr, "B must divide 1024\n"); return 2; }
    if (KMAX >= 65535) { fprintf(stderr, "KMAX too large\n"); return 2; }
    ll cap = (ll)KMAX * SIG;
    MT = (int)((cap + B - 1) / B) + 2;
    PW = 2 * L * (UNITS / B); QW = L * (UNITS / B);
    WID = PW + 2 * MT; HEI = QW + 2 * MT;
    build_classes();
    /* stopping threshold: count * B^2 >= alpha * 1024^2  <=>  count*B^2*ADEN >= ANUM*2^20 */
    size_t ntiles = (size_t)WID * HEI;
    uint16_t *mark = malloc(ntiles * sizeof(uint16_t));
    int nsq = 2 * L * L;
    unsigned char *buf = malloc((size_t)nsq * 34);
    int maxc = nsq * 12;
    ll *X = malloc(sizeof(ll) * maxc), *Y = malloc(sizeof(ll) * maxc);
    int *sqa = malloc(sizeof(int) * maxc);
    int *base = malloc(sizeof(int) * maxc), *cl = malloc(sizeof(int) * maxc);
    ll *cnt = malloc(sizeof(ll) * maxc);
    int *stopk = malloc(sizeof(int) * maxc), *active = malloc(sizeof(int) * maxc);
    int *act2 = malloc(sizeof(int) * maxc);
    ll *h = malloc(sizeof(ll) * maxc);
    int *head = malloc(sizeof(int) * nsq), *nxt = malloc(sizeof(int) * maxc);
    par = malloc(sizeof(int) * (maxc + 4));

    for (int t = 0; t < ntr; t++) {
        if (fread(buf, 34, nsq, stdin) != (size_t)nsq) { fprintf(stderr, "short input\n"); return 3; }
        int nc = 0;
        for (int b = 0; b < L; b++) for (int a = 0; a < 2 * L; a++) {
            int sq = b * 2 * L + a;
            unsigned char *d = buf + (size_t)sq * 34;
            uint32_t w = ((uint32_t)d[0] << 24) | ((uint32_t)d[1] << 16) | ((uint32_t)d[2] << 8) | d[3];
            int n = 0;
            for (int k = 0; k < 12; k++) if (w < TK[k]) n++;
            head[sq] = -1;
            for (int m = 0; m < n; m++) {
                int v[2];
                for (int e = 0; e < 2; e++) {
                    int bitpos = (2 * m + e) * 10, val = 0;
                    for (int z = 0; z < 10; z++) {
                        int bp = bitpos + z;
                        val = (val << 1) | ((d[4 + bp / 8] >> (7 - bp % 8)) & 1);
                    }
                    v[e] = val;
                }
                X[nc] = (ll)UNITS * a + v[0];
                Y[nc] = (ll)UNITS * b + v[1];
                sqa[nc] = sq;
                nc++;
            }
        }
        /* buckets by unit square (for the crossing graph) */
        for (int i = nc - 1; i >= 0; i--) { nxt[i] = head[sqa[i]]; head[sqa[i]] = i; }
        /* tile geometry */
        memset(mark, 0xFF, ntiles * sizeof(uint16_t));
        for (int i = 0; i < nc; i++) {
            ll p0 = X[i] / B, q0 = Y[i] / B;
            int rx = (int)(X[i] - B * p0), ry = (int)(Y[i] - B * q0);
            cl[i] = rx * B + ry;
            base[i] = (int)((q0 + MT) * WID + (p0 + MT));
            cnt[i] = 0; stopk[i] = -1; active[i] = i;
        }
        int na = nc;
        ll lhs_unit = (ll)B * B * ADEN, rhs = ANUM << 20;
        for (int k = 0; k < KMAX && na > 0; k++) {
            /* counting step: tiles entering band k, not marked at an earlier band */
            for (int ii = 0; ii < na; ii++) {
                int i = active[ii];
                cls_t *c = &cls[cl[i]];
                int s0 = c->in_start[k], s1 = c->in_start[k + 1];
                ll add = 0;
                uint16_t *mb = mark + base[i];
                for (int s = s0; s < s1; s++) if (mb[c->in_off[s]] == UNMARKED) add++;
                cnt[i] += add;
                if (cnt[i] * lhs_unit >= rhs) stopk[i] = k;
            }
            /* marking step (bands 0..KMAX-2): every center active at the start of band k */
            if (k <= KMAX - 2) {
                for (int ii = 0; ii < na; ii++) {
                    int i = active[ii];
                    cls_t *c = &cls[cl[i]];
                    int s0 = c->out_start[k], s1 = c->out_start[k + 1];
                    uint16_t *mb = mark + base[i];
                    for (int s = s0; s < s1; s++) {
                        uint16_t *pm = mb + c->out_off[s];
                        if (*pm == UNMARKED) *pm = (uint16_t)k;
                    }
                }
            }
            int nn = 0;
            for (int ii = 0; ii < na; ii++) if (stopk[active[ii]] < 0) act2[nn++] = active[ii];
            memcpy(active, act2, sizeof(int) * nn);
            na = nn;
        }
        ll sumh = 0, minh = -1; int ncap = 0;
        for (int i = 0; i < nc; i++) {
            ll kk = stopk[i] < 0 ? KMAX : stopk[i];
            if (stopk[i] < 0) ncap++;
            h[i] = kk * SIG;
            sumh += h[i];
            if (minh < 0 || h[i] < minh) minh = h[i];
            if (dump) printf("H %d %lld %lld %lld\n", t, X[i], Y[i], h[i]);
        }
        /* crossings.  mode 0: rectangle, left-right; 1: square S, top-bottom; 2: square T */
        int res[3];
        ll WX = (ll)2 * L * UNITS, WYv = (ll)L * UNITS, SX = (ll)L * UNITS;
        int reach_sq = (int)((2 * cap) / UNITS) + 2;
        for (int mode = 0; mode < 3; mode++) {
            int A = nc, Bn = nc + 1;
            for (int i = 0; i < nc + 2; i++) par[i] = i;
            for (int i = 0; i < nc; i++) {
                int ai = sqa[i] % (2 * L), bi = sqa[i] / (2 * L);
                if (mode == 1 && ai >= L) continue;
                if (mode == 2 && ai < L) continue;
                if (mode == 0) {
                    if (X[i] + 1 < h[i]) uni(i, A);              /* left side x = 0 */
                    if (WX - X[i] < h[i]) uni(i, Bn);            /* right side x = 2L */
                } else {
                    if (Y[i] + 1 < h[i]) uni(i, A);              /* bottom y = 0 */
                    if (WYv - Y[i] < h[i]) uni(i, Bn);           /* top y = L */
                }
                for (int db = -reach_sq; db <= reach_sq; db++) {
                    int bb = bi + db; if (bb < 0 || bb >= L) continue;
                    for (int da = -reach_sq; da <= reach_sq; da++) {
                        int aa = ai + da; if (aa < 0 || aa >= 2 * L) continue;
                        if (mode == 1 && aa >= L) continue;
                        if (mode == 2 && aa < L) continue;
                        for (int j = head[bb * 2 * L + aa]; j >= 0; j = nxt[j]) {
                            if (j <= i) continue;
                            ll dx = X[i] - X[j]; if (dx < 0) dx = -dx;
                            ll dy = Y[i] - Y[j]; if (dy < 0) dy = -dy;
                            ll D2 = (dx + 1) * (dx + 1) + (dy + 1) * (dy + 1);
                            ll s = h[i] + h[j];
                            if (D2 < s * s) uni(i, j);
                        }
                    }
                }
            }
            res[mode] = fnd(A) == fnd(Bn);
        }
        (void)SX;
        int good = res[0] && res[1] && res[2];
        printf("%d %d %d %d %d %lld %lld %d\n", good, res[0], res[1], res[2], nc, sumh, minh, ncap);
        fflush(stdout);
    }
    return 0;
}
