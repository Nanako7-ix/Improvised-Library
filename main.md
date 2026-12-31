# Thephix 简易板子

## 模板

### 杂项

#### 随机化

```cpp
struct split_mix {
  u64 operator()(u64 x) const {
    static const u64 seed = std::random_device{}();
    x += seed;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9;
    x = (x ^ (x >> 27)) * 0x94d049bb133111eb;
    return x ^ (x >> 31);
  }
};
```

### 数学

#### 杂项

```cpp
i64 div_floor(i64 a, i64 b) {
  if (b < 0) a *= -1, b *= -1;
  return a < 0 ? (a + 1) / b - 1 : a / b;
}

i64 div_ceil(i64 a, i64 b) {
  if (b < 0) a *= -1, b *= -1;
  return a > 0 ? (a - 1) / b + 1 : a / b;
}

i64 div_euclid(i64 a, i64 b) {
  i64 k = a / b;
  if (k * b > a) k += b < 0 ? 1 : -1;
  return k;
}
```

#### exgcd

要求 $a,b > -2^{63}$，且 $x,y$ 为不同的变量。返回非负的 $\gcd(a,b)$。

```cpp
i64 exgcd(i64 a, i64 b, i64& x, i64& y) {
  if (b == 0) {
    x = a < 0 ? -1 : 1, y = 0;
    return a < 0 ? -a : a;
  }
  i64 g = exgcd(b, a % b, y, x);
  y -= a / b * x;
  return g;
}
```

设 $g=\gcd(a,b)>0$，且 $ax_0+by_0=g$。当 $g\mid c$ 时，$ax+by=c$ 的整数通解为：

$$
\begin{cases}
x = x_0 \cdot \frac{c}{g} + k \cdot \frac{b}{g}\\
y = y_0 \cdot \frac{c}{g} - k \cdot \frac{a}{g}\\
\end{cases}, k \in \mathbb{Z}
$$

证明：令 $(x_1,y_1)=(x_0c/g,y_0c/g)$ 为一组特解。任意解满足
$a(x-x_1)+b(y-y_1)=0$。除以 $g$，由 $\gcd(a/g,b/g)=1$ 得
$x-x_1=kb/g,\ y-y_1=-ka/g$（$a=0$ 或 $b=0$ 时直接验证）。反之代入原方程成立。

若 $g\nmid c$，则无整数解。若 $a=b=0$，则仅当 $c=0$ 时有解，此时任意整数对都成立。
计算特解、通解时注意乘法可能超出 i64 范围。

#### miller rabin

```cpp
bool miller_rabin(i64 x) {
  if (x == 2 || x == 3 || x == 5 || x == 7) return true;
  if (x < 2 || x % 2 == 0 || x % 3 == 0 || x % 5 == 0 || x % 7 == 0) return false;
  if (x < 121) return x > 1;

  i64 d = (x - 1) >> __builtin_ctzll(x - 1);
  auto check = [x, d](int a) {
    i64 y = 1, t = d;
    for (i64 i = a, j = d; j; j >>= 1) {
      if (j & 1) y = u128(y) * i % x;
      i = u128(i) * i % x;
    }
    while (y != 1 && y != x - 1 && t != x - 1) {
      y = u128(y) * y % x;
      t <<= 1;
    }
    return y == x - 1 || t % 2 == 1;
  };

  if (x < std::numeric_limits<u32>::max()) {
    for (int a : {2, 7, 61}) {
      if (!check(a)) return false;
    }
  } else {
    for (int a : {2, 325, 9375, 28178, 450775, 9780504, 1795265022}) {
      if (!check(a)) return false;
    }
  }
  return true;
}
```

#### factorization

要求 $1\le n\le 2^{63}-1$；pollard_rho 仅用于合数，返回一个严格非平凡因子。
factor 返回无序的质因数及指数，factor(1) 为空。

```cpp
i64 pollard_rho(i64 n) {
  assert(n > 1);
  if (n % 2 == 0) return 2;
  static std::mt19937_64 rng{std::random_device{}()};
  std::uniform_int_distribution<i64> dist(1, n - 1);

  while (true) {
    i64 c = dist(rng);
    auto f = [&](i64 x) -> i64 {
      return (i128(x) * x % n + c) % n;
    };

    i64 x = 0, y = dist(rng), z = 0, g = 1;
    i64 m = 1 << (std::__lg(n) / 5);
    for (i64 r = 1; g == 1 && r <= (1 << 20); r <<= 1) {
      x = y;
      for (i64 i = 0; i < r; ++i)
        y = f(y);
      for (i64 k = 0; k < r && g == 1; k += m) {
        z = y;
        i64 q = 1;
        for (i64 i = 0; i < std::min(m, r - k); ++i) {
          y = f(y);
          q = i128(q) * std::abs(x - y) % n;
        }
        g = std::gcd(q, n);
      }
    }
    if (g == n) {
      do {
        z = f(z);
        g = std::gcd(std::abs(x - z), n);
      } while (g == 1);
    }
    if (g > 1 && g < n) return g;
  }
}

i64 get_pf(i64 n) {
  assert(n > 1);
  while (!miller_rabin(n)) {
    n = pollard_rho(n);
  }
  return n;
}

auto factor(i64 n) {
  assert(n >= 1);
  std::vector<std::pair<i64, int>> res;
  for (int p = 2; p * p <= n && p < 100; ++p) {
    if (n % p)
      continue;
    int e = 0;
    do n /= p, e++;
    while (n % p == 0);
    res.emplace_back(p, e);
  }
  while (n > 1) {
    i64 p = get_pf(n);
    int e = 0;
    do n /= p, e++;
    while (n % p == 0);
    res.emplace_back(p, e);
  }
  return res;
}
```

#### divisors

要求 pf 中底数为互不相同的正质数、指数非负，且所有质因数幂的乘积可由 Int 表示。
返回无序的正因数，空 pf 返回 {1}。

```cpp
template <typename Int>
auto get_divisors(const std::vector<std::pair<Int, int>>& pf) -> std::vector<Int> {
  std::vector<Int> res = {1};
  for (const auto& [p, e] : pf) {
    std::size_t siz = res.size();
    for (std::size_t i = 0; i < siz; ++i) {
      Int x = 1;
      for (int j = 0; j < e; ++j) {
        x *= p;
        res.push_back(res[i] * x);
      }
    }
  }
  return res;
}
```

#### Min_25 筛

```cpp
template <typename T>
struct Min25 {
  i64 n, sq;
  std::vector<T> g1, g2;

  Min25(i64 n, auto&& f, auto&& sum) : n(n), sq(std::sqrt(n)) {
    while (sq * sq > n) --sq;
    while ((sq + 1) * (sq + 1) <= n) ++sq;

    int sz1 = sq, sz2 = n / (sq + 1);
    g1.resize(sz1 + 1), g2.resize(sz2 + 1);
    for (int i = 1; i <= sz1; ++i) {
      g1[i] = sum(i) - f(1);
    }
    for (int i = 1; i <= sz2; ++i) {
      g2[i] = sum(n / i) - f(1);
    }

    for (auto p : P) {
      if (p > sq) break;
      auto upd = [&](T& a, T x) {
        a -= f(p) * (x - g1[p - 1]);
      };

      int k = 1, end = std::min<i64>(sz2, n / p / p);
      for (; k <= sz2 / p; ++k) {
        upd(g2[k], g2[k * p]);
      }
      for (; k <= end; ++k) {
        upd(g2[k], g1[n / (k * p)]);
      }
      for (int x = sz1; x / p >= p; --x) {
        upd(g1[x], g1[x / p]);
      }
    }
  }

  T operator()(i64 x) const { /* x = n/k */
    return x <= sq ? g1[x] : g2[n / x];
  }
};
```

此处提供：

$$
F(x) =
\begin{cases}
f(x) & x \in P\\
0    & x \notin P
\end{cases}
$$

的前缀和快速查询。由于 $F(x)$ 只和素数处的取值相关，如果 $f(x)$ 不满足完全积性，可以构造出 $f'(x)$ 满足 $f(p) = f'(p), p \in P$ 来计算。

多数情况下，需要配合 `dfs` 搜索，下面提供一个 `dfs` 的例子，使用积性函数 $\prod (p_k \oplus e_k)$：

```cpp
[&](this auto&& dfs, i64 n, int j) -> Z {
  Z ret = F(n) - (j ? F(P[j - 1]) : 0);
  for (int k = j; k < P.size() && P[k] <= n / P[k]; ++k) {
    for (i64 x = P[k], e = 1; x <= n / P[k]; ++e, x *= P[k]) {
      ret += (P[k] ^ e) * dfs(n / x, k + 1);
      ret += (P[k] ^ (e + 1));
    }
  }
  return ret;
}(n, 0);
```

### 数据结构

#### 循环队列

```cpp
int front = 0, back = 1;
std::vector<int> que(n + 1);
auto next = [&](int& u) {
  return u < n ? u++ : (u = 0, n);
};

que[next(back)] = val; // push
val = que[next(front)]; // pop
```

#### 对顶堆

```cpp
std::priority_queue<i64> lo;
std::priority_queue<i64, std::vector<i64>, std::greater<>> hi;

if (lo.empty() || lo.top() < val) {
  hi.push(val);
} else {
  lo.push(val);
}
```

#### 并查集

```cpp
std::vector<int> p(n + 1);
std::iota(p.begin(), p.end(), 0);

auto find = [&](auto&& find, int u) {
  if (p[u] == u) return u;
  return p[u] = find(find, p[u]);
};

/* merge v into u */
auto merge = [&](int u, int v) {
  u = find(find, u), v = find(find, v);
  if (u == v) return false;
  p[v] = u;
  return true;
};
```

#### 带权并查集

```cpp
std::vector<int> p(n + 1);
std::vector<G> d(n + 1);
std::iota(p.begin(), p.end(), 0);

auto find = [&](auto&& find, int u) {
  if (p[u] == u) return u;
  int rt = find(find, p[u]);
  d[u] = d[u] + d[p[u]];
  p[u] = rt;
  return rt;
};

/* return u -> v */
auto query = [&](int u, int v) -> std::optional<G> {
  if (find(find, u) != find(find, v)) {
    return std::nullopt;
  }
  return d[u] - d[v];
};

/* merge v into u, satisfy query(u, v) == w */
auto merge = [&](int u, int v, G w) {
  int ru = find(find, u), rv = find(find, v);
  if (ru == rv) return false;
  p[rv] = ru;
  d[rv] = -d[v] - w + d[u];
  return true;
};
```

#### 树状数组

```cpp
std::vector<i64> tr(n + 1);
auto add = [&](int p, i64 x) {
  for (; p <= n; p += p & -p) {
    tr[p] += x;
  }
};

auto sum = [&](int p) {
  i64 s = 0;
  for (; p; p -= p & -p) {
    s += tr[p];
  }
  return s;
};

auto lower_bound = [&](i64 k) {

};

auto upper_bound = [&](i64 k) {

};
```

#### 单点修改线段树

```cpp
#define ls u << 1
#define rs u << 1 | 1
struct segment_tree {
  int n;
  std::vector<Info> info;

  void pull(int u) {
    info[u] = info[ls] + info[rs];
  }

  segment_tree(int n, auto&& fn) : n(n), info(4 << std::__lg(n)) {
    auto dfs = [&](auto&& dfs, int u, int l, int r) {
      if (l == r) {
        info[u] = fn(l);
        return;
      }
      int m = (l + r) / 2;
      dfs(dfs, ls, l, m);
      dfs(dfs, rs, m + 1, r);
      pull(u);
    };
    dfs(dfs, 1, 1, n);
  }

  void modify(int p, auto&& fn) {
    auto dfs = [&](auto&& dfs, int u, int l, int r) {
      if (l == r) {
        fn(info[u]);
        return;
      }
      int m = (l + r) / 2;
      if (p <= m) dfs(dfs, ls, l, m);
      else dfs(dfs, rs, m + 1, r);
      pull(u);
    };
    dfs(dfs, 1, 1, n);
  }

  Info query(int x, int y) {
    auto dfs = [&](auto&& dfs, int u, int l, int r) {
      if (x <= l && r <= y) {
        return info[u];
      }
      int m = (l + r) / 2;
      if (y <= m) return dfs(dfs, ls, l, m);
      if (x >= m + 1) return dfs(dfs, rs, m + 1, r);
      return dfs(dfs, ls, l, m) + dfs(dfs, rs, m + 1, r);
    };
    return dfs(dfs, 1, 1, n);
  }
};
#undef ls
#undef rs
```

#### 区间修改线段树

```cpp
#define ls u << 1
#define rs u << 1 | 1
struct segment_tree {
  int n;
  std::vector<Info> info;
  std::vector<Tag> tag;

  void pull(int u) {
    info[u] = info[ls] + info[rs];
  }

  void apply(int u, const Tag& v) {
    info[u].apply(v);
    tag[u].apply(v);
  }

  void push(int u) {
    apply(ls, tag[u]);
    apply(rs, tag[u]);
    tag[u] = Tag{};
  }

  segment_tree(int n, auto&& fn) : n(n), info(4 << std::__lg(n)), tag(4 << std::__lg(n)) {
    auto dfs = [&](auto&& dfs, int u, int l, int r) {
      if (l == r) {
        info[u] = fn(l);
        return;
      }
      int m = (l + r) / 2;
      dfs(dfs, ls, l, m);
      dfs(dfs, rs, m + 1, r);
      pull(u);
    };
    dfs(dfs, 1, 1, n);
  }

  void modify(int p, auto&& fn) {
    auto dfs = [&](auto&& dfs, int u, int l, int r) {
      if (l == r) {
        fn(info[u]);
        return;
      }
      push(u);
      int m = (l + r) / 2;
      if (p <= m) dfs(dfs, ls, l, m);
      else dfs(dfs, rs, m + 1, r);
      pull(u);
    };
    dfs(dfs, 1, 1, n);
  }

  void modify(int x, int y, const Tag& v) {
    auto dfs = [&](auto&& dfs, int u, int l, int r) {
      if (x <= l && r <= y) {
        apply(u, v);
        return;
      }
      push(u);
      int m = (l + r) / 2;
      if (x <= m) dfs(dfs, ls, l, m);
      if (y >= m + 1) dfs(dfs, rs, m + 1, r);
      pull(u);
    };
    dfs(dfs, 1, 1, n);
  }

  Info query(int x, int y) {
    auto dfs = [&](auto&& dfs, int u, int l, int r) {
      if (x <= l && r <= y) {
        return info[u];
      }
      push(u);
      int m = (l + r) / 2;
      if (y <= m) return dfs(dfs, ls, l, m);
      if (x >= m + 1) return dfs(dfs, rs, m + 1, r);
      return dfs(dfs, ls, l, m) + dfs(dfs, rs, m + 1, r);
    };
    return dfs(dfs, 1, 1, n);
  }
};
#undef ls
#undef rs
```

#### 线段树上二分

使用方法：

以 `find_l` 为例，维护 `last`，如果 `check(last + info) = true`，则 `last = last + info`，`fn` 函数 `return true;` 否则直接 `return false;`。

使用 `find_r` 时需要交换 `info` 与 `last` 的位置。

- `find_l` 返回从左往右第一个 `!check(x, p)` 的位置 `p`，不存在则返回 `y + 1`
- `find_r` 返回从右往左第一个 `!check(p, y)` 的位置 `p`，不存在则返回 `x - 1`

例子：

```cpp
auto greater = [&x](const Info& info) {
  return info.max <= x;
};

auto kth = [&k](const Info& info) {
  if (info.cnt < k) {
    k -= info.cnt;
    return true;
  }
  return false;
};
```

```cpp
int find_l(int x, int y, auto&& fn) {
  auto dfs = [&](auto&& dfs, int u, int l, int r) {
    if (x <= l && r <= y && fn(info[u])) return r + 1;
    if (l == r) return l;
    push(u);
    int m = (l + r) / 2;
    if (y <= m) return dfs(dfs, ls, l, m);
    if (x >= m + 1) return dfs(dfs, rs, m + 1, r);
    int p = dfs(dfs, ls, l, m);
    if (p == m + 1) return dfs(dfs, rs, m + 1, r);
    return p;
  };
  return dfs(dfs, 1, 1, n);
}

int find_r(int x, int y, auto&& fn) {
  auto dfs = [&](auto&& dfs, int u, int l, int r) {
    if (x <= l && r <= y && fn(info[u])) return l - 1;
    if (l == r) return l;
    push(u);
    int m = (l + r) / 2;
    if (y <= m) return dfs(dfs, ls, l, m);
    if (x >= m + 1) return dfs(dfs, rs, m + 1, r);
    int p = dfs(dfs, rs, m + 1, r);
    if (p == m) return dfs(dfs, ls, l, m);
    return p;
  };
  return dfs(dfs, 1, 1, n);
}
```

#### 单侧递归线段树

```cpp

```

#### 线段树合并

#### 线段树分裂

#### 哈希表

```cpp
template <typename T>
struct HashTable {
private:
  u32 n, cap, msk, cur;
  std::vector<u64> key;
  std::vector<T> val;
  std::vector<u32> used;

  u64 hash(u64 x) {
    static const u64 seed = std::random_device{}();
    x += seed;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9;
    x = (x ^ (x >> 27)) * 0x94d049bb133111eb;
    return (x ^ (x >> 31)) & msk;
  }

  void extend() {
    std::vector<std::pair<u64, T>> dat;
    dat.reserve(n / 2 - cap);
    for (int i = 0; i < used.size(); ++i) {
      if (used[i] == cur) dat.emplace_back(key[i], val[i]);
    }
    build(2 * dat.size());
    for (auto& [a, b] : dat) (*this)[a] = b;
  }

  void build(int k) {
    n = 8;
    while (n < k * 2) n *= 2;
    cap = n / 2, msk = n - 1, cur = 1;
    key.resize(n), val.resize(n), used.assign(n, 0);
  }

public:
  HashTable(int n = 0) {
    build(n);
  }

  void clear() {
    ++cur;
    cap = (msk + 1) / 2;
  }

  int idx(u64 k) {
    int i = hash(k);
    while (used[i] == cur && key[i] != k) {
      i = (i + 1) & msk;
    }
    return i;
  }

  bool contains(u64 k) {
    return used[idx(k)] == cur;
  }

  T get(const u64& k, T x) {
    int i = idx(k);
    return (used[i] == cur ? val[i] : x);
  }

  T& operator[](u64 k) {
    int i = idx(k);
    if (used[i] == cur) return val[i];
    if (cap == 0) extend(), i = idx(k);
    used[i] = cur, key[i] = k, val[i] = T{}, --cap;
    return val[i];
  }

  void for_each(auto&& fn) { /* 想要 break 的时候 return false */
    for (int i = 0; i < n; ++i) {
      if (used[i] == cur && !fn(key[i], val[i])) break;
    }
  }
};
```

### 计算几何

#### point

```cpp
struct point {
  i64 x = 0, y = 0;

  point() {}
  point(i64 x, i64 y) : x(x), y(y) {}

  point operator-(const point& o) const {
    return {x - o.x, y - o.y};
  }

  i64 dot(const point& o) const {
    return x * o.x + y * o.y;
  }

  i64 cross(const point& o) const {
    return x * o.y - y * o.x;
  }

  friend bool operator==(const point& a, const point& b) = default;

  friend auto operator<=>(const point& a, const point& b) = default;
};
```

#### 极角排序

```cpp
bool half(const point& p) { /* 先遍历的半平面 */
  return p.y < 0 || p.y == 0 && p.x >= 0;
}

bool angle_less(point a, point b) {
  if (a.x == 0 && a.y == 0) a.x = 1; /* (0, 0) -> (1, 0) */
  if (b.x == 0 && b.y == 0) b.x = 1;
  if (half(a) != half(b)) return half(a);
  return a.cross(b) > 0;
}
```

#### Andrew

```cpp
i64 cross_oab(const point& o, const point& a, const point& b) {
  return (a - o).cross(b - o);
}

std::vector<int> andrew(int n, auto p) {
  if (n == 1) return {0};
  if (n == 2) return {0, 1};

  std::vector<int> id(n);
  std::iota(id.begin(), id.end(), 0);
  std::sort(id.begin(), id.end(), [&](int i, int j) {
    return p[i] < p[j];
  });

  int x = 0;
  std::vector<int> lo(n);
  for (int i = 0; i < n; ++i) {
    if (x && p[lo[x - 1]].x == p[id[i]].x) continue;
    while (x > 1 && cross_oab(p[lo[x - 2]], p[lo[x - 1]], p[id[i]]) <= 0) --x;
    lo[x++] = id[i];

    /* if (保留凸包上的点) */ { /* (竖直边只检查右侧) */
      while (x > 1 && cross_oab(p[lo[x - 2]], p[lo[x - 1]], p[id[i]]) < 0) --x;
      lo[x++] = id[i];
    }
  }
  lo.resize(x);

  int y = 0;
  std::vector<int> hi(n);
  for (int i = n - 1; i >= 0; --i) { /* 需要改，多看两眼 */
    if (y && p[hi[y - 1]].x == p[id[i]].x) continue;
    while (y > 1 && cross_oab(p[hi[y - 2]], p[hi[y - 1]], p[id[i]]) <= 0) --y;
    hi[y++] = id[i];

    /* if (保留凸包上的点) */ { /* (竖直边只检查左侧) */
      while (y > 1 && cross_oab(p[hi[y - 2]], p[hi[y - 1]], p[id[i]]) < 0) --y;
      hi[y++] = id[i];
    }
  }
  hi.resize(y); /* lo 变成 hi 不要少改 */

  if (x == n && y == n) return id; /* 如果保留凸包上的点，则需要特判共线 */

  if (hi[0] == lo.back()) lo.pop_back();
  if (lo[0] == hi.back()) hi.pop_back();
  hi.insert(hi.end(), lo.begin(), lo.end()); /* 合并凸包 */
  return hi;
}
```

### 多项式

```cpp
constexpr i64 mod = 998244353;

i64 power(i64 a, i64 b) {
  i64 ret = 1;
  for (; b; b >>= 1, a = a * a % mod) {
    if (b & 1) ret = ret * a % mod;
  }
  return ret;
}

const std::vector<i64>& roots(int n) {
  static int rk = 1;
  static std::vector<i64> rt{0, 1};
  if ((1 << rk) < n) {
    rt.resize(n);
    for (; (1 << rk) < n; ++rk) {
      auto e = power(3, (mod - 1) >> (rk + 1));
      for (int i = 1 << (rk - 1); i < (1 << rk); ++i) {
        rt[i << 1] = rt[i];
        rt[i << 1 | 1] = rt[i] * e % mod;
      }
    }
  }
  return rt;
}

void dit(std::vector<i64>& a) {
  int n = a.size();
  assert(std::has_single_bit<u32>(n) && (mod - 1) % n == 0);
  auto& rt = roots(n);
  for (int i = 1; i < n; i <<= 1) {
    for (int j = 0; j < n; j += 2 * i) {
      for (int k = 0; k < i; ++k) {
        i64 x = a[j + k], y = a[i + j + k] * rt[i + k] % mod;
        a[j + k] = x + y;
        if (a[j + k] >= mod) a[j + k] -= mod;
        a[i + j + k] = x - y;
        if (a[i + j + k] < 0) a[i + j + k] += mod;
      }
    }
  }
  std::reverse(a.begin() + 1, a.end());
  i64 inv = mod - (mod - 1) / n;
  for (auto& x : a) x = x * inv % mod;
}

void dif(std::vector<i64>& a) {
  int n = a.size();
  assert(std::has_single_bit<u32>(n) && (mod - 1) % n == 0);
  auto& rt = roots(n);
  for (int i = n / 2; i; i >>= 1) {
    for (int j = 0; j < n; j += 2 * i) {
      for (int k = 0; k < i; ++k) {
        i64 x = a[j + k], y = a[j + i + k];
        a[j + k] = x + y;
        if (a[j + k] >= mod) a[j + k] -= mod;
        a[j + i + k] = (x - y + mod) * rt[i + k] % mod;
      }
    }
  }
}

std::vector<i64> ntt(std::vector<i64> a, std::vector<i64> b) {
  if (a.empty() || b.empty()) return {};
  int m = a.size() + b.size() - 1;
  if (std::min(a.size(), b.size()) <= 128) {
    std::vector<i64> c(m);
    for (int i = 0; i < a.size(); ++i) {
      for (int j = 0; j < b.size(); ++j) {
        c[i + j] = (c[i + j] + a[i] * b[j]) % mod;
      }
    }
    return c;
  }
  int n = std::bit_ceil<u32>(m);
  a.resize(n, 0), b.resize(n, 0);
  dif(a), dif(b);
  for (int i = 0; i < n; ++i) {
    a[i] = a[i] * b[i] % mod;
  }
  dit(a);
  a.resize(m);
  return a;
}

std::vector<i64> trunc(std::vector<i64> a, int n) {
  a.resize(n, 0);
  return a;
}

std::vector<i64> inv(std::vector<i64> a, int n) {
  if (n == 0) return {};
  std::vector<i64> f{power(a[0], mod - 2)};
  for (int k = 1; k < n; k <<= 1) {
    auto g = trunc(a, 2 * k);
    auto h = trunc(f, 2 * k);
    dif(g), dif(h);
    for (int i = 0; i < 2 * k; ++i) {
      g[i] = g[i] * h[i] % mod;
    }
    dit(g);
    std::fill(g.begin(), g.begin() + k, 0);
    dif(g);
    for (int i = 0; i < 2 * k; ++i) {
      g[i] = g[i] * h[i] % mod;
    }
    dit(g);
    f.resize(2 * k);
    for (int i = k; i < 2 * k; ++i) {
      f[i] = g[i] ? mod - g[i] : 0;
    }
  }
  f.resize(n);
  return f;
}

auto div(std::vector<i64> a, std::vector<i64> b) {
  int n = a.size(), m = b.size(), k = n - m + 1;
  if (k <= 0) return std::pair{std::vector<i64>{}, a};

  std::vector ra(a.rbegin(), a.rend());
  std::vector rb(b.rbegin(), b.rend());

  auto q = trunc(ntt(trunc(std::move(ra), k), inv(trunc(std::move(rb), k), k)), k);
  std::reverse(q.begin(), q.end());

  auto r = trunc(ntt(trunc(q, m - 1), trunc(std::move(b), m - 1)), m - 1);
  for (int i = 0; i < m - 1; ++i) {
    r[i] = a[i] < r[i] ? a[i] + mod - r[i] : a[i] - r[i];
  }
  return std::pair{std::move(q), std::move(r)};
}

std::vector<i64> ji(std::vector<i64> a) {
  static std::vector<i64> f{0, 1};
  for (int i = f.size(); i <= a.size(); ++i) {
    f.push_back((mod - mod / i) * f[mod % i] % mod);
  }
  a.insert(a.begin(), 0);
  for (int i = 1; i < a.size(); ++i) a[i] = a[i] * f[i] % mod;
  return a;
}

std::vector<i64> dao(std::vector<i64> a) {
  if (a.empty()) return a;
  a.erase(a.begin());
  for (int i = 0; i < a.size(); ++i) {
    a[i] = a[i] * (i + 1) % mod;
  }
  return a;
}

std::vector<i64> log(std::vector<i64> a, int n) {
  if (n == 0) return {};
  a.resize(n);
  auto f = inv(a, n - 1);
  return trunc(ji(ntt(dao(std::move(a)), std::move(f))), n);
}

std::vector<i64> exp(std::vector<i64> a, int n) {
  std::vector<i64> f{1};
  for (int k = 1; k < n;) {
    k <<= 1;
    auto x = trunc(a, k), y = log(f, k);
    for (int i = 0; i < k; ++i) {
      x[i] = (x[i] - y[i] + mod) % mod;
    }
    x[0] = (x[0] + 1) % mod;
    f = trunc(ntt(std::move(f), std::move(x)), k);
  }
  f.resize(n);
  return f;
}

std::vector<i64> eval(std::vector<i64> a, std::vector<i64> x);z
```

### 字符串

#### 哈希

```cpp
struct Hash {
  using H = std::array<i64, 2>;
  H b;
  std::vector<H> pw;
  Hash(int n, H b = {131, 13331}) : pw(n + 1), b(b) {
    pw[0] = {1, 1};
    for (int i = 1; i <= n; ++i) {
      pw[i][0] = pw[i - 1][0] * b[0] % mod;
      pw[i][1] = pw[i - 1][1] * b[1] % mod;
    }
  }

  auto get(auto&& s) {
    int n = s.size();
    std::vector<H> f(n + 1);
    for (int i = 1; i <= n; ++i) {
      f[i][0] = (f[i - 1][0] * b[0] + s[i - 1]) % mod;
      f[i][1] = (f[i - 1][1] * b[1] + s[i - 1]) % mod;
    }
    return f;
  }

  H shift(H h, int k) {
    return H{h[0] * pw[k][0] % mod, h[1] * pw[k][1] % mod};
  }

  H query(const std::vector<H>& f, int l, int r) {
    if (l > r) return 0;
    H x = shift(f[l - 1], r - l + 1), y = f[r];
    return H {
      (y[0] - x[0] + mod) % mod,
      (y[1] - x[1] + mod) % mod,
    };
  }
};
```

#### kmp

`fail[x]` 为长度 $x$ 的前缀的最长真 border 长度，`s` 可为 `std::string`，`std::vector<T>`，迭代器

```cpp
auto get_fail(int n, auto&& s) {
  std::vector<int> fail(n + 1);
  for (int i = 1, j = 0; i < n; ++i) {
    while (j && s[i] != s[j]) j = fail[j];
    fail[i + 1] = j += (s[i] == s[j]);
  }
  return fail;
}
```

#### z-function

```cpp
auto zfunction(int n, auto&& s) {
  std::vector<int> z(n);
  z[0] = n;
  for (int i = 1, j = 1; i < n; ++i) {
    z[i] = std::max(0, std::min(j + z[j] - i, z[i - j]));
    while (i + z[i] < n && s[i + z[i]] == s[z[i]]) z[i]++;
    if (i + z[i] > j + z[j]) j = i;
  }
  return z;
}
```

#### manacher

```cpp
auto manacher = [&](int n, auto&& s) {
  int m = 2 * n + 1;
  std::vector<int> t(m, -1);
  for (int i = 0; i < n; ++i) {
    t[2 * i + 1] = s[i];
  }

  std::vector<int> d(m, 1);
  for (int i = 1, j = 0; i < m; ++i) {
    d[i] = i < j + d[j] ? std::min(d[2 * j - i], j + d[j] - i) : 1;
    while (i + d[i] < m && i - d[i] >= 0 && t[i - d[i]] == t[i + d[i]]) {
      ++d[i];
      if ((i + d[i]) & 1) {
        int l = (i - d[i] + 1) / 2;
        int r = (i + d[i] - 1) / 2 - 1;
        // s[l, r] 可能是新的回文串
      }
    }
    if (i + d[i] > j + d[j]) j = i;
  }
  return d;
};
```

#### suffix automaton

```cpp
struct SAM {
  static constexpr int N = 26;
  i64 cnt = 0;
  std::vector<int> fa, len;
  std::vector<std::array<int, N>> next;

  SAM(int n = 0) {
    fa.reserve(n), fa.assign(2, 0);
    len.reserve(n), len.assign(2, 0);
    next.reserve(n), next.assign(2, {});
    next[0].fill(1);
    len[0] = -1;
  }

  int create() {
    fa.emplace_back();
    len.emplace_back();
    next.emplace_back();
    return len.size() - 1;
  }

  int extend(int p, int c) {
    int u = create();
    len[u] = len[p] + 1;

    while (next[p][c] == 0) {
      next[p][c] = u;
      p = fa[p];
    }

    int q = next[p][c];
    if (len[q] == len[p] + 1) {
      fa[u] = q;
    } else {
      int r = create();
      len[r] = len[p] + 1;
      fa[r] = fa[q];
      next[r] = next[q];
      fa[q] = r;
      while (next[p][c] == q) {
        next[p][c] = r;
        p = fa[p];
      }
      fa[u] = r;
    }

    cnt += len[u] - len[fa[u]];
    return u;
  }

  int size() const {
    return len.size() - 1;
  }

  auto get_tree() const {
    int n = len.size();
    std::vector<std::vector<int>> adj(n + 1);
    for (int i = 2; i <= n; ++i) {
      adj[fa[i]].push_back(i);
    }
    return std::pair{n, std::move(adj)};
  }
};
```

#### palindrome automaton

```cpp
struct PAM {
  static constexpr int N = 26;

  std::vector<int> s, len, fail;
  std::vector<std::array<int, N>> next;

  PAM(int n = 0) {
    s.reserve(n);
    len.reserve(n + 2), len.assign(2, 0);
    fail.reserve(n + 2), fail.assign(2, 0);
    next.reserve(n + 2), next.assign(2, {});
    len[0] = -1;
  }

  int create() {
    len.emplace_back();
    fail.emplace_back();
    next.emplace_back();
    return len.size() - 1;
  }

  int append(int p, int c) {
    int n = s.size();
    s.push_back(c);

    auto get = [&](int p) {
      while (n - len[p] - 1 < 0 || c != s[n - len[p] - 1]) {
        p = fail[p];
      }
      return p;
    };

    p = get(p);
    if (next[p][c] == 0) {
      int cur = create();
      len[cur] = len[p] + 2;
      next[p][c] = cur;
      fail[cur] = len[cur] == 1 ? 1 : next[get(fail[p])][c];
    }
    return next[p][c];
  }

  int size() const {
    return len.size() - 1;
  }
};
```

#### suffix array

```cpp
auto suffix_array(int n, auto&& s) {
  std::vector<int> sa(n + 1), rk(2 * n + 1);
  std::vector<int> nsa(n + 1), nrk(2 * n + 1);
  std::vector<int> cnt(n + 1);

  std::iota(sa.begin(), sa.end(), 0);
  std::sort(sa.begin() + 1, sa.end(), [&](int i, int j) {
    return s[i - 1] < s[j - 1];
  });

  int m = 0;
  for (int i = 1; i <= n; ++i) {
    if (i == 1 || s[sa[i - 1] - 1] != s[sa[i] - 1]) cnt[++m] = i;
    rk[sa[i]] = m;
  }

  for (int k = 1; m < n; k <<= 1) {
    for (int i = n - k + 1; i <= n; ++i) {
      nsa[cnt[rk[i]]++] = i;
    }
    for (int i = 1; i <= n; ++i) {
      int x = sa[i] - k;
      if (x > 0) nsa[cnt[rk[x]]++] = x;
    }

    sa.swap(nsa), rk.swap(nrk);
    m = cnt[1] = rk[sa[1]] = 1;

    for (int i = 2; i <= n; ++i) {
      int x = sa[i - 1], y = sa[i];
      if (nrk[x] != nrk[y] || nrk[x + k] != nrk[y + k]) cnt[++m] = i;
      rk[y] = m;
    }
  }
  rk.resize(n + 1);

  std::vector<int> ht(n + 1);
  for (int i = 1, j = 0; i <= n; ++i) {
    if (rk[i] == 1) continue;
    if (j) --j;
    while (i + j <= n && sa[rk[i] - 1] + j <= n && s[i + j - 1] == s[sa[rk[i] - 1] + j - 1]) ++j;
    ht[rk[i]] = j;
  }

  return std::tuple{std::move(sa), std::move(rk), std::move(ht)};
}
```

### 树

#### 树上倍增

```cpp
std::vector<int> dep(n + 1);
std::vector fa(std::__lg(n) + 1, std::vector<int>(n + 1));

[&](auto&& dfs, int u) -> void {
  dep[u] = dep[fa[0][u]] + 1;
  for (const int& v : adj[u]) {
    if (v == fa[0][u]) continue;
    fa[0][v] = u;
    dfs(dfs, v);
  }
};
dfs(dfs, rt);

for (int i = 1; i <= std::__lg(n); ++i) {
  for (int u = 1; u <= n; ++u) {
    fa[i][u] = fa[i - 1][fa[i - 1][u]];
  }
}

auto lca = [&](int u, int v) {
  if (dep[u] < dep[v]) std::swap(u, v);
  while (dep[u] != dep[v]) {
    u = fa[std::__lg(dep[u] - dep[v])][u];
  }
  if (u == v) return u;
  for (int i = std::__lg(n); i >= 0; --i) {
    if (fa[i][u] != fa[i][v]) {
      u = fa[i][u], v = fa[i][v];
    }
  }
  return fa[0][u];
};
```

#### O(1) LCA

```cpp
std::vector<int> fa(n + 1), dep(n + 1), dfn(n + 1);
std::vector st(std::__lg(n) + 1, std::vector<int>(n + 1));

{
  int idx = 0;
  [&](this auto&& dfs, int u) -> void {
    st[0][dfn[u] = ++idx] = u;
    dep[u] = dep[fa[u]] + 1;
    for (auto v : adj[u]) {
      if (v == fa[u]) continue;
      fa[v] = u;
      dfs(v);
    }
  }(rt);
}

auto merge = [&](int u, int v) {
  return dep[u] < dep[v] ? u : v;
};

for (int i = 1; i <= std::__lg(n); ++i) {
  for (int j = 1; j + (1 << i) - 1 <= n; ++j) {
    st[i][j] = merge(st[i - 1][j], st[i - 1][j + (1 << (i - 1))]);
  }
}

auto lca = [&](int u, int v) {
  if (u == v) return u;
  int du = dfn[u], dv = dfn[v];
  if (du > dv) std::swap(du, dv);
  int k = std::__lg(dv - du);
  return fa[merge(st[k][du + 1], st[k][dv - (1 << k) + 1])];
};
```

#### 树链剖分

```cpp
struct HLD {
  int n = 0;
  std::vector<std::vector<int>> adj;
  std::vector<int> dfn, idfn, siz, fa, top, dep;
  HLD(int n) : n(n), adj(n + 1), dfn(n + 1), idfn(n + 1), siz(n + 1), fa(n + 1), top(n + 1), dep(n + 1) {}

  void add(int u, int v) {
    adj[u].push_back(v);
    adj[v].push_back(u);
  }
  void work(int rt = 1) {
    top[rt] = rt;
    [&](this auto&& dfs, int u) {
      if (fa[u] != 0) {
        adj[u].erase(std::find(adj[u].begin(), adj[u].end(), fa[u]));
      }
      siz[u] = 1;
      for (auto& v : adj[u]) {
        dep[v] = dep[fa[v] = u] + 1;
        dfs(v);
        siz[u] += siz[v];
        if (siz[v] > siz[adj[u][0]]) {
          std::swap(v, adj[u][0]);
        }
      }
    }(rt);

    int idx = 0;
    [&](this auto&& dfs, int u) {
      dfn[u] = ++idx;
      idfn[idx] = u;
      for (auto& v : adj[u]) {
        top[v] = v == adj[u][0] ? top[u] : v;
        dfs(v);
      }
    }(rt);
  }

  int lca(int u, int v) {
    while (top[u] != top[v]) {
      if (dep[top[u]] > dep[top[v]]) {
        u = fa[top[u]];
      } else {
        v = fa[top[v]];
      }
    }
    return dep[u] < dep[v] ? u : v;
  }

  int up(int u, int k) {
    assert(dep[u] >= k);
    int d = dep[u] - k;
    while (dep[top[u]] > d) {
      u = fa[top[u]];
    }
    return idfn[dfn[u] - dep[u] + d];
  }

  /* 若为查询，需要在 lambda 中手动记录答案 */
  void subtree(int u, auto&& fn) {
    fn(dfn[u], dfn[u] + siz[u] - 1);
  }

  /**
   * 若为查询，需要在 lambda 中手动记录答案
   * 累加存在顺序的复杂情况（如矩阵不满足交换律）建议手动处理
   */
  void path(int u, int v, auto&& fn) {
    while (top[u] != top[v]) {
      if (dep[top[u]] > dep[top[v]]) {
        fn(dfn[top[u]], dfn[u]);
        u = fa[top[u]];
      } else {
        fn(dfn[top[v]], dfn[v]);
        v = fa[top[v]];
      }
    }
    if (dep[u] < dep[v]) {
      fn(dfn[u], dfn[v]);
    } else {
      fn(dfn[v], dfn[u]);
    }
  }
};
```

#### 换根树上结论

需要注意 adj 中需要剔除 fa。

```cpp
for (int u = 1; u <= n; ++u) {
  adj[u].erase(std::find(adj[u].begin(), adj[u].end(), fa[u]));
}
```

```cpp
int rooted_lca(int rt, int u, int v) {
  return lca(rt, u) ^ lca(rt, v) ^ lca(u, v);
}

int rooted_fa(int rt, int u) {
  if (rt == u) return u;
  if (dfn[rt] < dfn[u] || dfn[rt] >= dfn[u] + siz[u]) {
    return fa[u];
  }
  return *std::prev(std::partition_point(adj[u].begin(), adj[u].end(), [&](int x) {
    return dfn[x] <= dfn[rt];
  }));
}

int rooted_size(int rt, int u) {
  if (u == rt) return n;
  if (dfn[rt] < dfn[u] || dfn[rt] >= dfn[u] + siz[u]) {
    return siz[u];
  }
  return n - siz[rooted_fa(rt, u)];
}
```

#### 长链剖分求 k 级祖先

```cpp
std::vector<int> son(n + 1), ht(n + 1, 1);
std::vector fa(std::__lg(n) + 1, std::vector<int>(n + 1));
[&](this auto&& dfs, int u) -> void {
  for (int v : adj[u]) {
    if (v == fa[0][u]) continue;
    fa[0][v] = u;
    dfs(v);
    if (ht[u] < ht[v] + 1) {
      ht[u] = ht[v] + 1;
      son[u] = v;
    }
  }
}(rt);

std::vector<int> top(n + 1);
std::vector<std::vector<int>> up(n + 1), down(n + 1);
for (int u = 1; u <= n; ++u) {
  if (son[fa[0][u]] != u) {
    up[u].reserve(ht[u]), down[u].reserve(ht[u]);
    for (int i = 1, x = u, y = u; i <= ht[u]; ++i) {
      top[y] = u;
      up[u].push_back(x), x = fa[0][x];
      down[u].push_back(y), y = son[y];
    }
  }
}
for (int i = 1; i <= std::__lg(n); ++i) {
  for (int j = 1; j <= n; ++j) {
    fa[i][j] = fa[i - 1][fa[i - 1][j]];
  }
}

auto query = [&](int u, int k) {
  if (k == 0) return u;
  int x = std::__lg(k);
  k -= 1 << x, u = fa[x][u];
  k -= ht[top[u]] - ht[u], u = top[u];
  if (k < 0) u = down[u][-k];
  else if (k > 0) u = up[u][k];
  return u;
};
```

#### 长链剖分优化 dp

考虑重儿子优先遍历，则区间 $[\text{dfn[u]}, \text{dfn[u]} + \text{ht[u]} - 1]$ 自然表达了答案链。如果需要特殊的转移则可以使用 `std::deque` 和 `std::move` 实现。

### 图论

#### dijkstra

```cpp
std::vector<i64> d(n + 1, inf);
std::priority_queue<std::array<i64, 2>, std::vector<std::array<i64, 2>>, std::greater<>> que;

d[s] = 0, que.push({0, s});
while (!que.empty()) {
  auto [x, u] = que.top();
  que.pop();
  if (d[u] != x) continue;
  for (auto [v, w] : adj[u]) {
    if (d[v] > x + w) {
      d[v] = x + w;
      que.push({d[v], v});
    }
  }
}
```

#### spfa

```cpp
std::vector<int> cnt(n + 1), vis(n + 1);
std::vector<i64> dis(n + 1, inf);

int front = 0, back = 1;
std::vector<int> que(n + 1);
auto next = [&](int& u) {
  return u < n ? u++ : (u = 0, n);
};

que[0] = s, vis[s] = 1, dis[s] = 0;
while (front != back) {
  int u = que[next(front)];
  vis[u] = 0;
  for (auto [v, w] : adj[u]) {
    if ((cnt[u] >= n || dis[v] > dis[u] + w) && cnt[v] < n) {
      dis[v] = dis[u] + w;
      cnt[v] = cnt[u] + 1;
      if (vis[v] == 0) {
        que[next(back)] = v, vis[v] = 1;
      }
    }
  }
}
```

#### kruskal 重构树

```cpp
int N = 2 * n - 1;
std::vector<int> p(N + 1);
std::iota(p.begin(), p.end(), 0);
auto find = [&](auto&& find, int u) {
  if (p[u] == u) return u;
  return p[u] = find(find, p[u]);
};

int idx = n;
std::vector<int> f(N + 1, -inf);
for (auto [u, v, w] : edges) {
  u = find(find, u);
  v = find(find, v);
  if (u == v) continue;
  p[u] = p[v] = ++idx;
  add(idx, u), add(idx, v);
  f[idx] = w;
}
```

#### SCC

```cpp
struct SCC {
  int n, cnt = 0;
  std::vector<int> dfn, low, bel;
  std::vector<std::vector<int>> adj;

  SCC(int n) : n(n), dfn(n + 1), low(n + 1), bel(n + 1), adj(n + 1) {}

  void add(int u, int v) {
    adj[u].push_back(v);
  }

  void work() {
    int idx = 0;
    std::vector<int> stk;
    stk.reserve(n);

    auto dfs = [&](auto&& dfs, int u) -> void {
      dfn[u] = low[u] = ++idx;
      stk.push_back(u);

      for (auto v : adj[u]) {
        if (dfn[v] == 0) {
          dfs(dfs, v);
          low[u] = std::min(low[u], low[v]);
        } else if (bel[v] == 0) {
          low[u] = std::min(low[u], dfn[v]);
        }
      }

      if (dfn[u] == low[u]) {
        int x = cnt++;
        do {
          bel[x = stk.back()] = cnt;
          stk.pop_back();
        } while (x != u);
      }
    };

    for (int i = 1; i <= n; i++) {
      if (dfn[i] == 0) dfs(dfs, i);
    }
  }

  int operator[](int x) const {
    return bel[x];
  }
};
```

#### VBCC

`cut` 表示删除该点后可以切分的连通块数量，判断割点使用 `cut[u] > 1`（不用要 `!=`，否则会将孤立点判成割点）。**一定要记得调用 `work()`**，点双记得判 `vbcc.size() <= 2`。

```cpp
struct VBCC {
  int n;
  std::vector<int> dfn, low, cut;
  std::vector<std::vector<int>> adj, vbcc;

  VBCC(int n) : n(n), dfn(n + 1), low(n + 1), cut(n + 1), adj(n + 1) {}

  void add(int u, int v) {
    adj[u].push_back(v);
    adj[v].push_back(u);
  }

  void work() {
    int idx = 0;
    std::vector<int> stk;
    stk.reserve(n);

    auto dfs = [&](auto&& dfs, int u, int fa) -> void {
      dfn[u] = low[u] = ++idx;
      stk.push_back(u);

      int cnt = 0;
      for (const auto& v : adj[u]) {
        if (dfn[v] == 0) {
          dfs(dfs, v, u);
          low[u] = std::min(low[u], low[v]);

          if (low[v] >= dfn[u]) {
            ++cnt;
            vbcc.push_back({u});
            auto& cc = vbcc.back();
            do {
              cc.push_back(stk.back());
              stk.pop_back();
            } while (cc.back() != v);
          }
        } else if (v != fa) {
          low[u] = std::min(low[u], dfn[v]);
        }
      }

      cut[u] = cnt + (fa != 0);
    };

    for (int i = 1; i <= n; ++i) {
      if (dfn[i] == 0) {
        dfs(dfs, i, 0);
        if (adj[i].empty()) vbcc.push_back({i});
        stk.pop_back();
      }
    }
  }
};
```

## 能让我有记忆的例题

### P2375 动物园

求最长不重叠 border 的长度

```cpp
auto get_trans(const std::string& s) {
  int n = s.size();
  auto fail = get_fail(s);
  std::vector<int> trans(n + 1);
  for (int i = 1, j = 0; i < n; ++i) {
    while (j && s[i] != s[j]) j = fail[j];
    j += s[i] == s[j];
    while (2 * j > i + 1) j = fail[j];
    trans[i + 1] = j;
  }
  return trans;
}
```

### 2024_ICPC_Online(2)_C 在线 z 函数

在线求 z 函数

```cpp
vector<int> a(n), k(n);
/* up[i] 表示 border 树上最近祖先节点，满足（下一个字符）是不同的 */
vector<int> fail(n + 1), up(n + 1);
/* 把 tot 考虑成所有的还未停止延长 z_function 的串的权值和 */
i64 ans = 0, tot = 0;
for (int i = 0, j = 0; i < n; ++i) {
  int s, x;
  cin >> s >> x >> k[i];
  a[i] = s = (s + ans) % n;
  if (i == 0 || s == a[0]) {
    /* 新增一个尚未停止的串 */
    tot += k[i];
  }
  if (i != 0) {
    up[i] = a[i] == a[j] ? up[j] : j;
    /* 考虑 s[1:i] 的所有 border，该 border 可能会被取消 tot 的资格 */
    for (int u = up[i]; u; u = a[u] == s ? up[u] : fail[u]) {
      /* 通过 up 快速跳过一段不需要被取消 tot 树上连续段 */
      if (a[u] == s) continue;
      tot -= k[i - u];
    }
    /* 维护新的 fail，未被取消 tot 资格的原 border 可以通过一次 a[i + 1] 延长被计算为新 border */
    while (j && a[i] != a[j]) j = fail[j];
    fail[i + 1] = j += (a[i] == a[j]);
  }
  ans += tot * x;
  cout << ans << "\n";
}
```

### 2025_HDU_AppleTree

路径上轻边数量为 log，意味着轻儿子数量为 log。对于重儿子暴力维护，轻儿子的答案寄存在父节点上。即可使用树剖做相邻修改。

本题存在树剖+线段树维护转移矩阵的解法。

### 2025_ICPC_NanChang_Invitational_L

### 2025_ICPC_ShangHai_Regional_K

单侧递归线段树本质线段树上二分 trick。
