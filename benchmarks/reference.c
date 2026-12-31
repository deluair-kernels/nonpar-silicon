#include <math.h>
#include <stdint.h>
#include <stdlib.h>

typedef struct {
  double x, y;
  size_t i;
} Pair;

static int compare(const void *a, const void *b) {
  const Pair *p = a, *q = b;
  if (p->x != q->x)
    return (p->x > q->x) - (p->x < q->x);
  return (p->y > q->y) - (p->y < q->y);
}
static int64_t count(double *a, double *tmp, size_t n) {
  if (n < 2)
    return 0;
  size_t m = n / 2;
  int64_t total = count(a, tmp, m);
  total += count(a + m, tmp + m, n - m);
  size_t i = 0, j = m;
  for (size_t k = 0; k < n; k++) {
    if (i < m && (j == n || a[i] <= a[j]))
      tmp[k] = a[i++];
    else {
      tmp[k] = a[j++];
      total += m - i;
    }
  }
  for (size_t k = 0; k < n; k++)
    a[k] = tmp[k];
  return total;
}

static int64_t rank_values(Pair *a, double *r, size_t n, int joint) {
  int64_t ties = 0;
  for (size_t i = 0, j; i < n; i = j) {
    j = i + 1;
    while (j < n && a[j].x == a[i].x && (!joint || a[j].y == a[i].y))
      j++;
    ties += (j - i) * (j - i - 1) / 2;
    if (r)
      for (size_t k = i; k < j; k++)
        r[a[k].i] = (double)(i + j) - (double)n;
  }
  return ties;
}

double statistic(const double *x, const double *y, size_t n, int spearman) {
  Pair *a = malloc(n * sizeof(*a));
  double *u = malloc(n * sizeof(*u)), *v = malloc(n * sizeof(*v));
  if (!a || !u || !v)
    abort();
  for (size_t i = 0; i < n; i++)
    a[i] = (Pair){x[i], y[i], i};
  qsort(a, n, sizeof(*a), compare);
  int64_t tx = rank_values(a, spearman ? u : NULL, n, 0);
  int64_t score = 0, pairs = n * (n - 1) / 2;
  if (!spearman) {
    for (size_t i = 0; i < n; i++)
      u[i] = a[i].y;
    score = pairs - tx + rank_values(a, NULL, n, 1) - 2 * count(u, v, n);
  }
  for (size_t i = 0; i < n; i++)
    a[i] = (Pair){y[i], 0, i};
  qsort(a, n, sizeof(*a), compare);
  int64_t ty = rank_values(a, spearman ? v : NULL, n, 0);
  double answer;
  if (spearman) {
    double xy = 0, xx = 0, yy = 0;
    for (size_t i = 0; i < n; i++) {
      xy += u[i] * v[i];
      xx += u[i] * u[i];
      yy += v[i] * v[i];
    }
    answer = xy / sqrt(xx * yy);
  } else
    answer = (score - ty) / sqrt((double)(pairs - tx) * (pairs - ty));
  free(a);
  free(u);
  free(v);
  return answer;
}

// Independent, vectorized reference for the centered cross product.
#include <arm_neon.h>
double dot(const double *a, const double *b, size_t n) {
  float64x2_t s0 = vdupq_n_f64(0), s1 = s0, s2 = s0, s3 = s0;
  size_t i = 0;
  for (; i + 8 <= n; i += 8) {
    s0 = vfmaq_f64(s0, vld1q_f64(a+i), vld1q_f64(b+i));
    s1 = vfmaq_f64(s1, vld1q_f64(a+i+2), vld1q_f64(b+i+2));
    s2 = vfmaq_f64(s2, vld1q_f64(a+i+4), vld1q_f64(b+i+4));
    s3 = vfmaq_f64(s3, vld1q_f64(a+i+6), vld1q_f64(b+i+6));
  }
  double sum = vaddvq_f64(vaddq_f64(vaddq_f64(s0,s1),vaddq_f64(s2,s3)));
  for (; i < n; i++)
    sum += a[i]*b[i];
  return sum;
}

#ifdef BENCH_MAIN
#include <stdio.h>
#include <string.h>
#include <time.h>

// The two benchmark files contain only unquoted numeric records.
int main(int argc, char **argv) {
  if (argc != 5) return 1;
  FILE *file = fopen(argv[1], "r");
  char line[4096];
  if (!file || !fgets(line, sizeof line, file)) return 2;
  int ix = -1, iy = -1, col = 0;
  const char *sep = ",\r\n";
  for (char *s = strtok(line, sep); s; s = strtok(NULL, sep), col++) {
    if (!strcmp(s, argv[2])) ix = col;
    if (!strcmp(s, argv[3])) iy = col;
  }
  if (ix < 0 || iy < 0) return 3;
  size_t n = 0, capacity = 1024;
  double *x = malloc(capacity*sizeof(double)), *y = malloc(capacity*sizeof(double));
  while (fgets(line, sizeof line, file)) {
    if (n == capacity) {
      capacity *= 2;
      x = realloc(x, capacity*sizeof(double));
      y = realloc(y, capacity*sizeof(double));
    }
    if (!x || !y) return 4;
    col = 0;
    for (char *s = strtok(line, sep); s; s = strtok(NULL, sep), col++) {
      if (col == ix) x[n] = strtod(s, NULL);
      if (col == iy) y[n] = strtod(s, NULL);
    }
    if (col <= ix || col <= iy) return 5;
    n++;
  }
  fclose(file);
  int rho = !strcmp(argv[4],"spearman");
  uint64_t start = clock_gettime_nsec_np(CLOCK_MONOTONIC_RAW);
  double value = statistic(x, y, n, rho);
  double secs = (clock_gettime_nsec_np(CLOCK_MONOTONIC_RAW) - start)*1e-9;
  printf("MEASURE %.17g %.12g %zu\n", value, secs, n);
  free(x);
  free(y);
  return 0;
}
#endif
