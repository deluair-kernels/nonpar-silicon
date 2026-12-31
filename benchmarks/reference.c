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
