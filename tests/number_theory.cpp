#include "number_theory.hpp"

// Print the input on failure so that a failing case is easy to reproduce.
void require(bool ok, const char* test, i64 n, i64 m = 0) {
  if (ok) return;
  std::cerr << test << " failed: " << n << ' ' << m << '\n';
  std::exit(1);
}

void test_exgcd() {
  constexpr i64 M = std::numeric_limits<i64>::max();
  auto check = [](i64 a, i64 b) {
    i64 x, y;
    i64 g = exgcd(a, b, x, y);
    require(g == std::gcd(a, b), "gcd", a, b);
    require(i128(a) * x + i128(b) * y == g, "Bezout", a, b);
  };
  std::vector<i64> edge = {-M, -M + 1, -100, -2, -1, 0, 1, 2, 100, M - 1, M};
  for (i64 a : edge)
    for (i64 b : edge)
      check(a, b);
  std::mt19937_64 rng(20261231);
  std::uniform_int_distribution<i64> dist(-M, M);
  for (int i = 0; i < 1000000; ++i)
    check(dist(rng), dist(rng));

  for (i64 a = -8; a <= 8; ++a) {
    for (i64 b = -8; b <= 8; ++b) {
      if (!a && !b) continue;
      i64 x, y, g = exgcd(a, b, x, y);
      for (i64 c = -12; c <= 12; ++c) {
        if (c % g == 0) {
          for (i64 k = -10; k <= 10; ++k) {
            require(a * (x * (c / g) + k * (b / g)) +
                    b * (y * (c / g) - k * (a / g)) == c, "general solution", a, b);
          }
        }
        for (i64 u = -12; u <= 12; ++u) {
          for (i64 v = -12; v <= 12; ++v) {
            if (a * u + b * v != c) continue;
            require(c % g == 0, "solution existence", a, b);
            i64 dx = u - x * (c / g), dy = v - y * (c / g);
            i64 k = b ? dx / (b / g) : -dy / (a / g);
            require(dx == k * (b / g) && dy == -k * (a / g),
                    "solution completeness", a, b);
          }
        }
      }
    }
  }
  std::cout << "exgcd: 1000121 Bezout checks + exhaustive small solutions\n";
}

void test_miller_rabin() {
  constexpr int N = 1000000;
  std::vector<bool> sieve(N + 1, true);
  sieve[0] = sieve[1] = false;
  for (int p = 2; p * p <= N; ++p)
    if (sieve[p])
      for (int j = p * p; j <= N; j += p)
        sieve[j] = false;
  for (int i = 0; i <= N; ++i)
    require(miller_rabin(i) == sieve[i], "sieve", i);

  std::ifstream in("tests/cases/primality.txt");
  require(bool(in), "open primality.txt", 0);
  std::string line;
  int cnt = 0;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream row(line);
    i64 n;
    int expected;
    std::string extra;
    require(bool(row >> n >> expected) && (expected == 0 || expected == 1) &&
            !(row >> extra), "invalid primality case line", cnt + 1);
    require(miller_rabin(n) == bool(expected), "primality regression", n);
    ++cnt;
  }
  require(cnt > 0 && in.eof() && !in.bad(), "read primality.txt", cnt);
  std::cout << "miller_rabin: " << N + 1 << " sieve + " << cnt << " regression cases\n";
}

auto check_factor(i64 n, std::vector<std::pair<i64, int>> expected) {
  auto pf = factor(n);
  std::sort(pf.begin(), pf.end());
  std::sort(expected.begin(), expected.end());
  require(pf == expected, "factor", n);

  i128 product = 1;
  std::size_t count = 1;
  for (const auto& [p, e] : pf) {
    require(e > 0 && miller_rabin(p), "factor prime", n, p);
    count *= e + 1;
    for (int i = 0; i < e; ++i) product *= p;
  }
  require(product == n, "factor product", n);
  auto ds = get_divisors(pf);
  std::sort(ds.begin(), ds.end());
  require(ds.size() == count && ds.front() == 1 && ds.back() == n, "divisor count", n);
  require(std::adjacent_find(ds.begin(), ds.end()) == ds.end(), "duplicate divisor", n);
  for (i64 d : ds)
    require(d > 0 && n % d == 0, "invalid divisor", n, d);
  return ds;
}

void test_factor() {
  for (i64 n = 1; n <= 10000; ++n) {
    std::vector<std::pair<i64, int>> expected;
    i64 m = n;
    for (i64 p = 2; p * p <= m; ++p) {
      if (m % p) continue;
      int e = 0;
      do m /= p, ++e;
      while (m % p == 0);
      expected.emplace_back(p, e);
    }
    if (m > 1) expected.emplace_back(m, 1);
    auto ds = check_factor(n, expected);
    std::vector<i64> brute;
    for (i64 d = 1; d <= n / d; ++d) {
      if (n % d) continue;
      brute.push_back(d);
      if (d != n / d) brute.push_back(n / d);
    }
    std::sort(brute.begin(), brute.end());
    require(ds == brute, "divisors brute force", n);
  }

  std::ifstream in("tests/cases/factorization.txt");
  require(bool(in), "open factorization.txt", 0);
  std::string line;
  int cnt = 0;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream row(line);
    i64 n;
    int k;
    require(bool(row >> n >> k) && n >= 1 && k >= 0 && k <= 63,
            "invalid factorization case line", cnt + 1);
    std::vector<std::pair<i64, int>> pf(k);
    for (auto& [p, e] : pf)
      require(bool(row >> p >> e) && p >= 2 && e > 0 && e <= 62,
              "invalid factorization case", n);
    std::string extra;
    require(!(row >> extra), "extra factorization data", n);
    check_factor(n, pf);
    ++cnt;
  }
  require(cnt > 0 && in.eof() && !in.bad(), "read factorization.txt", cnt);
  std::cout << "factor/divisors: 10000 brute force + " << cnt << " regression cases\n";

  // A single Pollard-Rho call may legitimately fail and return n.
  for (int i = 0; i < 10000; ++i) {
    i64 p = pollard_rho(10403);
    require(p == 101 || p == 103 || p == 10403, "pollard_rho", 10403, p);
    i64 q = get_pf(10403);
    require(q == 101 || q == 103, "get_pf", 10403, q);
  }
  std::cout << "pollard_rho/get_pf: 10000 calls each\n";
}

int main() {
  test_exgcd();
  test_miller_rabin();
  test_factor();
}
