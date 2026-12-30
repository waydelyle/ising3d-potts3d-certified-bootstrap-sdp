// Floating-point comparison only. The layer state is a base-q integer.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>
using namespace std;
template <int q> void strip(int L, double J) {
  const int N = L * L;
  size_t size = 1;
  for (int i = 0; i < N; ++i)
    size *= q;
  vector<double> x(size, 1), y(size), weights(2 * N + 1);
  vector<unsigned char> pairs(size);
  for (int k = 0; k <= 2 * N; ++k)
    weights[k] = exp(J * (q == 2 ? 2 * k - 2 * N : k) / 2);
  for (size_t s = 0; s < size; ++s) {
    int a[25], n = 0;
    size_t t = s;
    for (int i = 0; i < N; ++i) {
      a[i] = t % q;
      t /= q;
    }
    for (int i = 0; i < N; ++i) {
      n += a[i] == a[(i + L) % N];
      n += a[i] == a[(i % L == L - 1) ? i + 1 - L : i + 1];
    }
    pairs[s] = n;
  }
  double same = exp(J), different = q == 2 ? exp(-J) : 1;
  for (int it = 0; it < 400; ++it) {
    for (size_t i = 0; i < size; ++i)
      y[i] = x[i] * weights[pairs[i]];
    // Apply the tensor product of the interlayer bond kernels.
    for (size_t h = 1; h < size; h *= q)
      for (size_t i = 0; i < size; i += q * h)
        for (size_t j = i; j < i + h; ++j) {
          double sum = 0;
          for (int c = 0; c < q; ++c)
            sum += y[j + c * h];
          for (int c = 0; c < q; ++c)
            y[j + c * h] = different * sum + (same - different) * y[j + c * h];
        }
    double lo = INFINITY, hi = 0, scale = 0;
    for (size_t i = 0; i < size; ++i) {
      y[i] *= weights[pairs[i]];
      double r = y[i] / x[i];
      lo = min(lo, r);
      hi = max(hi, r);
      scale = max(scale, y[i]);
    }
    if (hi / lo - 1 < 1e-9) {
      printf("q=%d L=%d J=%.7f  estimated pressure %.10f to %.10f\n", q, L, J,
             log(lo) / N, log(hi) / N);
      fflush(stdout);
      return;
    }
    for (size_t i = 0; i < size; ++i)
      x[i] = y[i] / scale;
  }
  throw "iteration did not converge";
}
int main() {
  for (int L : {3, 4, 5})
    for (double J : {.20, .2216546, .25, .30})
      strip<2>(L, J);
  for (int L : {3, 4})
    for (double J : {.20, .50, .55, 1.})
      strip<3>(L, J);
}
