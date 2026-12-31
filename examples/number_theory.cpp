#include "number_theory.hpp"

int main() {
  // Solve 2x + 3y = 2.
  i64 x0, y0;
  i64 g = exgcd(2, 3, x0, y0);
  assert(g == 1);
  for (i64 k = -2; k <= 2; ++k) {
    i64 x = x0 * (2 / g) + k * (3 / g);
    i64 y = y0 * (2 / g) - k * (2 / g);
    assert(2 * x + 3 * y == 2);
    std::cout << x << ' ' << y << '\n';
  }

  assert(miller_rabin(101));
  auto pf = factor(360);
  std::sort(pf.begin(), pf.end());
  assert((pf == std::vector<std::pair<i64, int>>{{2, 3}, {3, 2}, {5, 1}}));

  auto ds = get_divisors(pf);
  std::sort(ds.begin(), ds.end());
  assert(ds.size() == 24 && ds.front() == 1 && ds.back() == 360);
  for (i64 d : ds) std::cout << d << ' ';
  std::cout << '\n';
}
