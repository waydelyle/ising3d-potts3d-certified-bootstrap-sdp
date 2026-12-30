#include <algorithm>
#include <array>
#include <cstring>
// Canonicalize over signed axis permutations, translations and charge reversal.

using namespace std;
using pt = array<int, 4>;
extern "C" void canon(const unsigned char *src, int n, int q,
                      unsigned char *out) {
  pt a[32], v[32];
  int low[3] = {255, 255, 255}, hi[3] = {};
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < 4; j++)
      a[i][j] = src[4 * i + j];
    for (int j = 0; j < 3; j++) {
      low[j] = min(low[j], a[i][j]);
      hi[j] = max(hi[j], a[i][j]);
    }
  }
  array<int, 3> perm{0, 1, 2};
  memset(out, 255, 4 * n);
  do {
    for (int mask = 0; mask < 8; mask++) {
      for (int i = 0; i < n; i++) {
        for (int j = 0; j < 3; j++) {
          int k = perm[j];
          v[i][j] = (mask >> j & 1) ? hi[k] - a[i][k] : a[i][k] - low[k];
        }
        v[i][3] = a[i][3];
      }
      sort(v, v + n);
      unsigned char b[128];
      for (int i = 0; i < n; i++) {
        for (int j = 0; j < 3; j++)
          b[4 * i + j] = v[i][j];
        b[4 * i + 3] = v[0][3] == 1 ? v[i][3] : q - v[i][3];
      }
      if (memcmp(b, out, 4 * n) < 0)
        memcpy(out, b, 4 * n);
    }
  } while (next_permutation(perm.begin(), perm.end()));
}
