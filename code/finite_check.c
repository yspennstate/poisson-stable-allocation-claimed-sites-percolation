/*
 * Sanity check of the certified radii against a fine-pixel stable allocation.
 * Reads lines "H t X Y h" (output of `tiles ... dump`) for one trial, places each
 * center at the middle of its grid cell, and computes the stable allocation of
 * this finite configuration with appetite ANUM/ADEN by the ball-growing rule on
 * square pixels of side 1/PIX (pairs processed in increasing distance; a pixel
 * goes to the first unsated center reaching it).  Prints, for each center, the
 * certified radius h and the distance of the farthest pixel allocated to it.
 * usage: finite_check PIX RMAX ANUM ADEN < dump
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef struct { float d; int c; int p; } pr;
static int cmp(const void *a, const void *b) {
    float x = ((const pr *)a)->d, y = ((const pr *)b)->d;
    return x < y ? -1 : x > y;
}
int main(int argc, char **argv) {
    int PIX = atoi(argv[1]); double RMAX = atof(argv[2]);
    double alpha = atof(argv[3]) / atof(argv[4]);
    double cx[4096], cy[4096], h[4096]; int n = 0, t; long long X, Y, H;
    while (scanf(" H %d %lld %lld %lld", &t, &X, &Y, &H) == 4) {
        cx[n] = (X + 0.5) / 1024.0; cy[n] = (Y + 0.5) / 1024.0; h[n] = H / 1024.0; n++;
    }
    double x0 = 1e9, x1 = -1e9, y0 = 1e9, y1 = -1e9;
    for (int i = 0; i < n; i++) {
        if (cx[i] < x0) x0 = cx[i]; if (cx[i] > x1) x1 = cx[i];
        if (cy[i] < y0) y0 = cy[i]; if (cy[i] > y1) y1 = cy[i];
    }
    x0 -= RMAX; y0 -= RMAX; x1 += RMAX; y1 += RMAX;
    int W = (int)((x1 - x0) * PIX) + 1, Hh = (int)((y1 - y0) * PIX) + 1;
    size_t cap = 1 << 26, np = 0;
    pr *a = malloc(cap * sizeof(pr));
    int rp = (int)(RMAX * PIX) + 1;
    for (int i = 0; i < n; i++) {
        int pi = (int)((cx[i] - x0) * PIX), pj = (int)((cy[i] - y0) * PIX);
        for (int dj = -rp; dj <= rp; dj++) for (int di = -rp; di <= rp; di++) {
            int u = pi + di, v = pj + dj;
            if (u < 0 || v < 0 || u >= W || v >= Hh) continue;
            double px = x0 + (u + 0.5) / PIX, py = y0 + (v + 0.5) / PIX;
            double d = hypot(px - cx[i], py - cy[i]);
            if (d >= RMAX) continue;
            if (np == cap) { cap *= 2; a = realloc(a, cap * sizeof(pr)); }
            a[np].d = (float)d; a[np].c = i; a[np].p = v * W + u; np++;
        }
    }
    qsort(a, np, sizeof(pr), cmp);
    char *taken = calloc((size_t)W * Hh, 1);
    double *got = calloc(n, sizeof(double)), *far = calloc(n, sizeof(double));
    double pa = 1.0 / ((double)PIX * PIX);
    for (size_t k = 0; k < np; k++) {
        int c = a[k].c;
        if (got[c] >= alpha - 1e-12 || taken[a[k].p]) continue;
        taken[a[k].p] = 1; got[c] += pa; far[c] = a[k].d;
    }
    int bad = 0, sated = 0; double worst = -1e9;
    for (int i = 0; i < n; i++) {
        int s = got[i] >= alpha - 1e-12;
        sated += s;
        double gap = h[i] - far[i];
        if (s && gap > worst) worst = gap;
        if (s && gap > 0.01) bad++;
        printf("C %d %.4f %.4f h=%.4f R_pix=%.4f sated=%d\n", i, cx[i], cy[i], h[i], far[i], s);
    }
    printf("SUMMARY n=%d sated=%d max(h-R_pix)=%.4f violations(>0.01)=%d\n", n, sated, worst, bad);
    return 0;
}
