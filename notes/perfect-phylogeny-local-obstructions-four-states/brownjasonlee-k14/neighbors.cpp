#include <algorithm>
#include <array>
#include <bitset>
#include <cstdio>
#include <cstdlib>
#include <set>
#include <vector>
using namespace std;
using C = unsigned char;
int pc(int a) { return __builtin_popcount(a); }
struct I {
  int b[3], x[2], g;
};
int n, m, t, sz, slack;
vector<I> v;
vector<C> c;
int q[16];
long long cnt[16];
// Each 4-bit field records the blockers for one gap. Codes 1,2,4
// identify weak targets. Code 8 consumes the whole field. 255 forbids the pair.
int cost(const I &i, const I &j) {
  int E[6] = {}, K[6] = {}, w = 0;
  for (int r = 0; r < 3; r++)
    for (int s = 0; s < 3; s++)
      if (i.b[r] & j.b[s])
        E[r] |= 1 << (s + 3), E[s + 3] |= 1 << r;
  for (int r = 0; r < 6; r++)
    K[r] = E[r] | (1 << r);
  for (int h = 0; h < 6; h++)
    for (int r = 0; r < 6; r++)
      if (K[r] & (1 << h))
        K[r] |= K[h];
  for (int r = 0; r < 6; r++) {
    int sum = 0;
    for (int h = 0; h < 6; h++)
      if (K[r] & (1 << h))
        sum += pc(E[h]);
    if (sum >= 2 * pc(K[r]))
      return 255;
  }
  for (int a = 0; a < 2; a++)
    for (int s = 3; s < 6; s++)
      if (i.x[a] & j.b[s - 3]) {
        for (int r = 0; r < 3; r++)
          if (!(E[s] & (1 << r))) {
            int z =
                (K[s] & (1 << r))
                    ? 8
                    : (E[s] && pc(E[r]) == 1 && !(i.b[r] & j.g) ? 1 << r : 0);
            if (z && (w & (15 << (a * 4))))
              return 255;
            w |= z << (a * 4);
          }
      }
  return w;
}
struct X {
  int ix;
  C z[12];
};
int bad[256];
struct PInfo {
  bool edge, branch;
  unsigned long long w, wr;
};
vector<array<PInfo, 256>> table;
PInfo entry(const I &i, int s) {
  int x = 0, y = 0;
  for (int j = 0; j < 3; j++)
    if ((s & i.b[j]) && (i.b[j] & ~s)) {
      x++;
      if (j < 2)
        y++;
    }
  PInfo r = {x < 2, !y, 0, 0};
  if (!r.edge)
    return r;
  for (int a = 0; a < 2; a++)
    for (int j = 0; j < 3; j++) {
      int b = i.x[a] | i.b[j];
      int f = !!(b & s) && !!(b & ~s) && !((s & i.b[j]) && (i.b[j] & ~s));
      if (f && x)
        r.w |= 1 << (3 * a + j);
      if (f && j < 2)
        r.wr |= 1 << (3 * a + j);
    }
  if ((s & i.g) && (i.g & ~s)) {
    if (x)
      r.w |= 64;
    r.wr |= 64;
  }
  return r;
}
// E is an attached binary subtree. D is a forest of whole root branches.
// es,ds are unavoidable splits. W,B are mergers obstructed in some display.
bool projection(int k) {
  array<bitset<256>, 256> es, ds;
  int E[256], D[256];
  unsigned long long W[256], B[256];
  D[0] = 1;
  B[0] = 0;
  for (int s = 1; s < m; s++) {
    bool a = true, b = true;
    unsigned long long we = 0, wb = 0;
    E[s] = D[s] = 0;
    W[s] = B[s] = 0;
    for (int h = 0; h < k; h++) {
      auto &r = table[q[h]][s];
      a &= r.edge;
      b &= r.branch;
      we |= r.w << (7 * h);
      wb |= r.wr << (7 * h);
    }
    if (a) {
      if (!(s & (s - 1)))
        E[s] = 1;
      else
        for (int j = (s - 1) & s; j > s / 2; j = (j - 1) & s)
          if (E[j] && E[s ^ j]) {
            auto row = es[j] | es[s ^ j];
            if (E[s])
              es[s] &= row;
            else
              es[s] = row;
            E[s] = 1;
            W[s] |= W[j] | W[s ^ j];
          }
      if (pc(s) >= 2)
        es[s].set(s);
      W[s] |= we;
    }
    if (!b)
      continue;
    if (E[s]) {
      ds[s] = es[s];
      D[s] = 1;
      B[s] = W[s] | wb;
    }
    for (int j = (s - 1) & s; j > s / 2; j = (j - 1) & s)
      if (D[j] && D[s ^ j]) {
        auto row = ds[j] | ds[s ^ j];
        if (D[s])
          ds[s] &= row;
        else
          ds[s] = row;
        D[s] = 1;
        B[s] |= B[j] | B[s ^ j];
      }
  }
  return ds[m - 1].none() && D[m - 1] && B[m - 1] == ((1ULL << (7 * k)) - 1);
}
// Every leaf of the recursion is checked against the claimed bounds.
// Arguments are the number of exterior labels, group size and gap excess.
void require(bool ok) {
  if (!ok) {
    fputs("unexpected configuration\n", stderr);
    abort();
  }
}
long long survivors, unrepeated;

// For equality in the global count we need to identify surplus cost on a
// shared-gap pair that cannot pay for any isolated exception.
void accept(int k) {
  int center[3] = {}, repetitions = 0;
  bool spare = false;
  ++survivors;
  for (int j = 0; j < k; j++) {
    auto &i = v[q[j]];
    center[pc(i.b[2]) - 1]++;
    for (int l = 0; l < j; l++) {
      auto &h = v[q[l]];
      if (i.g == h.g)
        ++repetitions;
      bool common = false;
      for (int A : i.b)
        for (int B : h.b)
          if (pc(A) == 2 && A == B)
            common = true;
      if (!common && pc(i.g & h.g) == 1 && (cost(i, h) || cost(h, i)))
        spare = true;
    }
  }
  if (!repetitions)
    ++unrepeated;
  if (n == 6 || (n == 7 && k == 5) || (n == 7 && k == 6) || (n == 8 && k == 6))
    require(false);
  if (n == 7 && k == 3)
    require(center[1] < 3);
  if (n == 7 && k == 4 && !repetitions)
    require(spare);
  if (n == 8 && k == 5)
    require(center[0] >= 2);
}
void dfs(int k, int once, int twice, vector<X> &cand) {
  if (k == t) {
    ++cnt[k];
    if (projection(k))
      accept(k);
    return;
  }
  if (k + (int)cand.size() < t)
    return;
  vector<X> next;
  for (int u = 0; u + t <= int(cand.size()) + k; u++) {
    auto &A = cand[u];
    int i = A.ix, o = once | v[i].g, d = twice | (v[i].g & once);
    q[k] = i;
    next.clear();
    for (int y = u + 1; y < int(cand.size()); y++) {
      auto &B = cand[y];
      int j = B.ix;
      if (2 * (k + 2) - pc(o | v[j].g) - pc(d | (o & v[j].g)) > slack)
        continue;
      C b = c[i * sz + j], a = c[j * sz + i];
      if (a == 255 || b == 255)
        continue;
      X r{};
      r.ix = j;
      bool ok = true;
      // Old rows already include i. Add only their new cost against j.
      for (int l = 0; l < k + 2; l++) {
        int x = l <= k ? A.z[l] : a;
        int z = l < k ? c[q[l] * sz + j] : l == k ? b : B.z[k];
        if ((x & z) || bad[x | z]) {
          ok = false;
          break;
        }
        r.z[l] = x | z;
      }
      if (ok)
        next.push_back(r);
    }
    dfs(k + 1, o, d, next);
  }
}

void audit(int outside, int group, int extra) {
  n = outside;
  m = 1 << n;
  t = group;
  slack = extra;
  v.clear();
  survivors = unrepeated = cnt[t] = 0;
  for (int i = 0; i < 256; i++)
    bad[i] = ((i & 15) >= 7 && (i & 15) != 8) || ((i >> 4) >= 7 && (i >> 4) != 8);
  for (int g = 1; g < m; g++)
    if (pc(g) == 2)
      for (int a = 1; a < m; a++)
        if (!(a & g) && pc(a) >= 2)
          for (int b = 1; b < m; b++)
            if (!(b & (a | g)) && (pc(b) > pc(a) || (pc(b) == pc(a) && b > a)))
              v.push_back(
                  {{a, b, 2 * m - 1 - a - b - g}, {g & -g, g - (g & -g)}, g});
  sz = v.size();
  table.resize(sz);
  for (int i = 0; i < sz; i++)
    for (int s = 1; s < m; s++)
      table[i][s] = entry(v[i], s);
  c.resize(sz * sz);
  for (int i = 0; i < sz; i++)
    for (int j = 0; j < sz; j++)
      c[i * sz + j] = cost(v[i], v[j]);
  set<pair<int, int>> seen;
  for (int i = 0; i < sz; i++) {
    if (!seen.emplace(pc(v[i].b[0]), pc(v[i].b[1])).second)
      continue;
    q[0] = i;
    vector<X> cand;
    for (int j = 0; j < sz; j++)
      if (i != j && c[i * sz + j] != 255 && c[j * sz + i] != 255)
        cand.push_back({j, {c[i * sz + j], c[j * sz + i]}});
    dfs(1, v[i].g, 0, cand);
  }

  printf("%d %d %d  %d %lld %lld %lld\n", n, t, slack, sz, cnt[t], survivors,
         unrepeated);
  fflush(stdout);
}
int main() {
  puts("outside k excess  vertices beforeDP survivors distinctGaps");
  audit(6, 3, 2);
  audit(7, 3, 2);
  audit(7, 4, 0);
  audit(7, 5, 1);
  audit(7, 6, 2);
  audit(8, 5, 0);
  audit(8, 6, 0);
}
