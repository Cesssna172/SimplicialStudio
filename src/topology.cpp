#include "topology.hpp"
#include <algorithm>
#include <boost/multiprecision/cpp_int.hpp>
#include <chrono>
#include <cmath>
#include <functional>
#include <iomanip>
#include <limits>
#include <numeric>
#include <queue>
#include <sstream>
#include <stdexcept>

namespace topo {
namespace {
using Integer = boost::multiprecision::cpp_int;
using Matrix = std::vector<std::vector<Integer>>;
constexpr double pi = 3.14159265358979323846;
void require(bool b, const char *message) {
  if (!b)
    throw std::runtime_error(message);
}
void checkCancel(const std::atomic<bool> *c) {
  if (c && c->load())
    throw std::runtime_error("Calculation cancelled");
}
Integer magnitude(const Integer &v) {
  return v < 0 ? -v : v;
}
using SparseMatrix = std::vector<std::map<int, Integer>>;
struct SparseReduction {
  int rank = 0;
  SparseMatrix columns;
};
// A unit pivot splits off a unimodular 1x1 block. The Schur complement
// therefore has exactly the remaining Smith factors, including torsion.
SparseReduction sparseUnits(SparseMatrix columns, int rowCount, int prime, const std::atomic<bool> *cancel) {
  std::vector<std::set<int>> rows(rowCount);
  struct Pivot {
    std::size_t cost;
    int row, column;
    bool operator<(const Pivot &b) const { return cost > b.cost; }
  };
  std::priority_queue<Pivot> candidates;
  auto usable = [&](const Integer &v) { return prime ? v != 0 : (v == 1 || v == -1); };
  for (std::size_t c = 0; c < columns.size(); ++c)
    for (const auto &[r, v] : columns[c]) {
      (void)v;
      rows[r].insert(static_cast<int>(c));
    }
  auto offer = [&](int r, int c, const Integer &v) {
    if (usable(v))
      candidates.push({(rows[r].size() - 1) * (columns[c].size() - 1), r, c});
  };
  for (std::size_t c = 0; c < columns.size(); ++c)
    for (const auto &[r, v] : columns[c])
      offer(r, static_cast<int>(c), v);
  auto set = [&](int r, int c, Integer value) {
    if (prime) {
      value %= prime;
      if (value < 0)
        value += prime;
    }
    if (value == 0) {
      columns[c].erase(r);
      rows[r].erase(c);
    } else {
      columns[c][r] = std::move(value);
      rows[r].insert(c);
      offer(r, c, columns[c].at(r));
    }
  };
  int rank = 0;
  while (!candidates.empty()) {
    checkCancel(cancel);
    auto pivot = candidates.top();
    candidates.pop();
    int r = pivot.row, c = pivot.column;
    auto it = columns[c].find(r);
    if (it == columns[c].end() || !usable(it->second))
      continue;
    Integer inverse = it->second;
    if (prime) {
      long long base = inverse.convert_to<long long>(), answer = 1;
      int exponent = prime - 2;
      while (exponent) {
        if (exponent & 1)
          answer = answer * base % prime;
        base = base * base % prime;
        exponent >>= 1;
      }
      inverse = answer;
    }
    auto column = columns[c];
    std::vector<std::pair<int, Integer>> row;
    for (int j : rows[r])
      if (j != c)
        row.push_back({j, columns[j].at(r)});
    for (const auto &[j, b] : row) {
      checkCancel(cancel);
      for (const auto &[i, a] : column)
        if (i != r) {
          auto entry = columns[j].find(i);
          Integer value = entry == columns[j].end() ? Integer(0) : entry->second;
          value -= a * b * inverse;
          set(i, j, std::move(value));
        }
    }
    for (const auto &[j, b] : row) {
      (void)b;
      columns[j].erase(r);
    }
    rows[r].clear();
    for (const auto &[i, a] : column) {
      (void)a;
      rows[i].erase(c);
    }
    columns[c].clear();
    ++rank;
  }
  return {rank, std::move(columns)};
}
// Exact Smith reduction. Only unimodular row and column operations are used.
std::vector<Integer> smith(Matrix a, int cols, const std::atomic<bool> *cancel) {
  const int rows = static_cast<int>(a.size());
  std::vector<Integer> diagonal;
  std::size_t work = 0;
  auto tick = [&] {
    checkCancel(cancel);
    if (++work > 4000000)
      throw std::runtime_error(
          "Smith reduction exceeded the work limit; try a finite field or simplify the complex");
  };
  for (int k = 0; k < std::min(rows, cols); ++k) {
    int pr = -1, pc = -1;
    for (int i = k; i < rows; ++i)
      for (int j = k; j < cols; ++j)
        if (a[i][j] != 0 && (pr < 0 || magnitude(a[i][j]) < magnitude(a[pr][pc]))) {
          pr = i;
          pc = j;
        }
    if (pr < 0)
      break;
    std::swap(a[k], a[pr]);
    for (auto &row : a)
      std::swap(row[k], row[pc]);
    for (;;) {
      tick();
      bool again = false;
      for (int i = k + 1; i < rows; ++i)
        if (a[i][k] != 0) {
          Integer q = a[i][k] / a[k][k];
          for (int j = k; j < cols; ++j)
            a[i][j] -= q * a[k][j];
          if (a[i][k] != 0)
            std::swap(a[i], a[k]);
          again = true;
          break;
        }
      if (again)
        continue;
      for (int j = k + 1; j < cols; ++j)
        if (a[k][j] != 0) {
          Integer q = a[k][j] / a[k][k];
          for (int i = k; i < rows; ++i)
            a[i][j] -= q * a[i][k];
          if (a[k][j] != 0)
            for (auto &row : a)
              std::swap(row[j], row[k]);
          again = true;
          break;
        }
      if (again)
        continue;
      int offending = -1;
      for (int i = k + 1; i < rows && offending < 0; ++i)
        for (int j = k + 1; j < cols; ++j)
          if (a[i][j] % a[k][k] != 0) {
            offending = i;
            break;
          }
      if (offending < 0)
        break;
      for (int j = k; j < cols; ++j)
        a[k][j] += a[offending][j];
    }
    if (a[k][k] < 0)
      a[k][k] = -a[k][k];
    diagonal.push_back(a[k][k]);
  }
  return diagonal;
}
long long power(long long a, int n, int p) {
  long long b = 1;
  while (n) {
    if (n & 1)
      b = b * a % p;
    a = a * a % p;
    n >>= 1;
  }
  return b;
}
int fieldRank(std::vector<std::vector<int>> a, int cols, int p, const std::atomic<bool> *cancel) {
  int r = 0, rows = static_cast<int>(a.size());
  for (int c = 0; c < cols && r < rows; ++c) {
    checkCancel(cancel);
    int pivot = r;
    while (pivot < rows && a[pivot][c] == 0)
      ++pivot;
    if (pivot == rows)
      continue;
    std::swap(a[r], a[pivot]);
    long long inverse = power(a[r][c], p - 2, p);
    for (int j = c; j < cols; ++j)
      a[r][j] = static_cast<int>(a[r][j] * inverse % p);
    for (int i = r + 1; i < rows; ++i)
      if (a[i][c]) {
        const long long scale = a[i][c];
        for (int j = c; j < cols; ++j)
          a[i][j] = static_cast<int>((a[i][j] - scale * a[r][j] % p + p) % p);
      }
    ++r;
  }
  return r;
}
int nextVertex(const Complex &k) {
  auto v = k.vertices();
  require(v.empty() || v.back() < 1000000000, "Vertex label overflow");
  return v.empty() ? 0 : v.back() + 1;
}
std::map<int, int> freshLabels(const Complex &a, const Complex &b) {
  int n = nextVertex(a);
  std::map<int, int> mapping;
  for (int v : b.vertices())
    mapping[v] = n++;
  return mapping;
}
Simplex remap(const Simplex &s, const std::map<int, int> &labels) {
  Simplex out;
  for (int v : s)
    out.push_back(labels.at(v));
  std::sort(out.begin(), out.end());
  out.erase(std::unique(out.begin(), out.end()), out.end());
  return out;
}
void addMapped(Complex &out, const Complex &b, const std::map<int, int> &labels) {
  for (const auto &f : b.facets())
    out.add(remap(f, labels));
  for (auto [v, p] : b.positions) {
    int w = labels.at(v);
    if (!out.positions.count(w))
      out.positions[w] = {p.x + 2.7, p.y, p.z};
  }
}
void verifySubcomplex(const Complex &k, const Complex &a) {
  require(a.valid(), "A is not a simplicial complex");
  for (const auto &s : a.cells)
    require(k.contains(s), "A must be a subcomplex of K");
}
std::vector<int> cycleOrder(const Complex &k) {
  if (k.dimension() != 1)
    return {};
  std::map<int, std::vector<int>> neighbors;
  for (int v : k.vertices())
    neighbors[v];
  for (const auto &e : k.inDimension(1)) {
    neighbors[e[0]].push_back(e[1]);
    neighbors[e[1]].push_back(e[0]);
  }
  for (const auto &entry : neighbors)
    if (entry.second.size() != 2)
      return {};
  if (neighbors.size() < 3)
    return {};
  std::vector<int> order;
  int first = neighbors.begin()->first, previous = -1, current = first;
  do {
    order.push_back(current);
    const auto &next = neighbors.at(current);
    int v = next[0] == previous ? next[1] : next[0];
    previous = current;
    current = v;
  } while (current != first && order.size() <= neighbors.size());
  return order.size() == neighbors.size() ? order : std::vector<int>{};
}
} // namespace
bool subset(const Simplex &a, const Simplex &b) {
  return std::includes(b.begin(), b.end(), a.begin(), a.end());
}
void Complex::add(Simplex s) {
  require(!s.empty(), "The empty simplex is implicit; enter at least one vertex");
  for (int v : s)
    require(v >= 0 && v <= 1000000000, "Vertex labels must be between 0 and 1000000000");
  std::sort(s.begin(), s.end());
  require(std::adjacent_find(s.begin(), s.end()) == s.end(), "A simplex cannot contain duplicate vertices");
  if (cells.count(s))
    return;
  std::vector<Simplex> pending;
  Simplex face;
  std::function<void(std::size_t)> visit = [&](std::size_t i) {
    if (i == s.size()) {
      if (!face.empty() && !cells.count(face))
        pending.push_back(face);
      return;
    }
    visit(i + 1);
    face.push_back(s[i]);
    visit(i + 1);
    face.pop_back();
  };
  visit(0);
  cells.insert(pending.begin(), pending.end());
}
int Complex::dimension() const {
  return cells.empty() ? -1 : static_cast<int>(cells.rbegin()->size()) - 1;
}
std::vector<Simplex> Complex::facets() const {
  auto maximal = cells;
  for (const auto &s : cells)
    if (s.size() > 1)
      for (std::size_t i = 0; i < s.size(); ++i) {
        auto f = s;
        f.erase(f.begin() + static_cast<std::ptrdiff_t>(i));
        maximal.erase(f);
      }
  return {maximal.begin(), maximal.end()};
}
std::vector<Simplex> Complex::inDimension(int d) const {
  std::vector<Simplex> out;
  for (const auto &s : cells)
    if (static_cast<int>(s.size()) == d + 1)
      out.push_back(s);
  return out;
}
std::vector<int> Complex::vertices() const {
  std::vector<int> v;
  for (const auto &s : cells) {
    if (s.size() != 1)
      break;
    v.push_back(s[0]);
  }
  return v;
}
std::vector<int> Complex::fVector() const {
  std::vector<int> f(dimension() + 1, 0);
  for (const auto &s : cells)
    ++f[s.size() - 1];
  return f;
}
bool Complex::contains(const Simplex &s) const {
  return cells.count(s) != 0;
}
void Complex::eraseStar(const Simplex &s) {
  for (auto it = cells.begin(); it != cells.end();)
    if (subset(s, *it))
      it = cells.erase(it);
    else
      ++it;
  for (auto it = positions.begin(); it != positions.end();)
    if (!contains({it->first}))
      it = positions.erase(it);
    else
      ++it;
}
bool Complex::valid() const {
  for (const auto &s : cells) {
    if (s.empty() || !std::is_sorted(s.begin(), s.end()) || std::adjacent_find(s.begin(), s.end()) != s.end())
      return false;
    if (s.size() > 1)
      for (std::size_t i = 0; i < s.size(); ++i) {
        auto f = s;
        f.erase(f.begin() + i);
        if (!contains(f))
          return false;
      }
  }
  return true;
}
bool isPrime(int p) {
  if (p < 2 || p > 65521)
    return false;
  for (int d = 2; d * d <= p; ++d)
    if (p % d == 0)
      return false;
  return true;
}
std::string Group::str(int prime) const {
  std::ostringstream o;
  bool any = false;
  if (freeRank) {
    o << (prime ? "F_" + std::to_string(prime) : "Z");
    if (freeRank > 1)
      o << "^" << freeRank;
    any = true;
  }
  for (const auto &t : torsion) {
    if (any)
      o << " + ";
    o << "Z/" << t;
    any = true;
  }
  if (!any)
    o << "0";
  return o.str();
}
Homology compute(const Complex &k, int prime, const Complex *relative, const std::atomic<bool> *cancel,
                 std::size_t denseEntryThreshold) {
  auto start = std::chrono::steady_clock::now();
  checkCancel(cancel);
  require(k.valid(), "K is not a simplicial complex");
  require(prime == 0 || isPrime(prime), "Coefficient must be Z (0) or a prime from 2 to 65521");
  if (relative)
    verifySubcomplex(k, *relative);
  int dimensions = k.dimension() + 1;
  Homology result;
  result.prime = prime;
  result.relative = relative != nullptr;
  std::vector<std::vector<Simplex>> basis(dimensions);
  for (const auto &s : k.cells)
    if (!relative || !relative->contains(s))
      basis[s.size() - 1].push_back(s);
  std::vector<std::vector<std::string>> torsion(dimensions + 1);
  result.boundaryRanks.resize(dimensions + 1);
  result.chainRanks.resize(dimensions);
  for (int d = 0; d < dimensions; ++d) {
    int n = static_cast<int>(basis[d].size());
    result.chainRanks[d] = n;
    result.euler += (d % 2 ? -n : n);
    if (d == 0)
      continue;
    checkCancel(cancel);
    int m = static_cast<int>(basis[d - 1].size());
    if (!m || !n)
      continue;
    std::map<Simplex, int> rowIndex;
    for (int i = 0; i < m; ++i)
      rowIndex[basis[d - 1][i]] = i;
    Matrix integerMatrix;
    std::vector<std::vector<int>> modMatrix;
    bool sparse = static_cast<std::size_t>(m) * n > denseEntryThreshold;
    SparseMatrix sparseMatrix;
    if (sparse)
      sparseMatrix.resize(n);
    else if (prime)
      modMatrix.assign(m, std::vector<int>(n));
    else
      integerMatrix.assign(m, std::vector<Integer>(n));
    for (int j = 0; j < n; ++j)
      for (std::size_t i = 0; i < basis[d][j].size(); ++i) {
        auto face = basis[d][j];
        face.erase(face.begin() + i);
        auto it = rowIndex.find(face);
        if (it == rowIndex.end())
          continue;
        int sign = i % 2 ? -1 : 1;
        if (sparse)
          sparseMatrix[j][it->second] = prime && sign < 0 ? prime - 1 : sign;
        else if (prime)
          modMatrix[it->second][j] = sign < 0 ? prime - 1 : 1;
        else
          integerMatrix[it->second][j] = sign;
      }
    if (sparse) {
      auto reduced = sparseUnits(std::move(sparseMatrix), m, prime, cancel);
      result.boundaryRanks[d] = reduced.rank;
      if (!prime) {
        std::map<int, int> remainingRows;
        int remainingColumns = 0;
        for (const auto &column : reduced.columns)
          if (!column.empty()) {
            ++remainingColumns;
            for (const auto &[r, v] : column) {
              (void)v;
              remainingRows.emplace(r, 0);
            }
          }
        int next = 0;
        for (auto &entry : remainingRows)
          entry.second = next++;
        Matrix residual(remainingRows.size(), std::vector<Integer>(remainingColumns));
        int c = 0;
        for (const auto &column : reduced.columns)
          if (!column.empty()) {
            for (const auto &[r, v] : column)
              residual[remainingRows.at(r)][c] = v;
            ++c;
          }
        auto diagonal = smith(std::move(residual), remainingColumns, cancel);
        result.boundaryRanks[d] += static_cast<int>(diagonal.size());
        for (const auto &v : diagonal)
          if (v > 1)
            torsion[d].push_back(v.convert_to<std::string>());
      }
    } else if (prime)
      result.boundaryRanks[d] = fieldRank(std::move(modMatrix), n, prime, cancel);
    else {
      auto diagonal = smith(std::move(integerMatrix), n, cancel);
      result.boundaryRanks[d] = static_cast<int>(diagonal.size());
      for (const auto &v : diagonal)
        if (v > 1)
          torsion[d].push_back(v.convert_to<std::string>());
    }
  }
  for (int d = 0; d < dimensions; ++d) {
    Group h;
    h.freeRank = result.chainRanks[d] - result.boundaryRanks[d] - result.boundaryRanks[d + 1];
    if (!prime)
      h.torsion = torsion[d + 1];
    require(h.freeRank >= 0, "Invalid boundary ranks");
    result.homology.push_back(h);
    Group co;
    co.freeRank = h.freeRank;
    // Universal coefficient theorem over Z; over a field dualization is exact.
    if (!prime && d > 0)
      co.torsion = result.homology[d - 1].torsion;
    result.cohomology.push_back(co);
  }
  result.milliseconds =
      std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
  return result;
}
std::string simplexText(const Simplex &s) {
  std::ostringstream o;
  o << "{";
  for (std::size_t i = 0; i < s.size(); ++i) {
    if (i)
      o << ", ";
    o << s[i];
  }
  return o.str() + "}";
}
std::string boundaryText(const Simplex &s) {
  if (s.size() < 2)
    return "0";
  std::ostringstream o;
  for (std::size_t i = 0; i < s.size(); ++i) {
    auto f = s;
    f.erase(f.begin() + i);
    if (i)
      o << (i % 2 ? " - " : " + ");
    o << simplexText(f);
  }
  return o.str();
}
Complex parse(const std::string &text) {
  require(text.size() < 3000000, "Input file exceeds 3 MB");
  Complex out;
  std::string cleaned, line;
  std::istringstream input(text);
  while (std::getline(input, line)) {
    if (line.rfind("# position ", 0) == 0) {
      std::istringstream pos(line.substr(11));
      int v;
      Vec3 p;
      require(bool(pos >> v >> p.x >> p.y >> p.z), "Invalid position metadata");
      require(std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z) && std::abs(p.x) < 1e6 &&
                  std::abs(p.y) < 1e6 && std::abs(p.z) < 1e6,
              "Position outside supported range");
      out.positions[v] = p;
    }
    auto hash = line.find('#');
    if (hash != std::string::npos)
      line.resize(hash);
    cleaned += line + '\n';
  }
  auto parseOne = [&](std::string part) {
    for (auto &c : part)
      if (c == ',' || c == '[' || c == ']')
        c = ' ';
    std::istringstream in(part);
    Simplex s;
    long long v;
    while (in >> v) {
      require(v >= 0 && v <= 1000000000, "Invalid vertex label");
      s.push_back(static_cast<int>(v));
    }
    require(in.eof(), "Unexpected character in simplex; use integer vertex labels");
    if (!s.empty())
      out.add(s);
    else
      require(part.find_first_not_of(" \t\r\n") == std::string::npos, "Invalid simplex");
  };
  if (cleaned.find('{') != std::string::npos) {
    std::size_t i = 0;
    while (i < cleaned.size()) {
      if (cleaned[i] == '{') {
        auto e = cleaned.find('}', i + 1);
        require(e != std::string::npos, "Missing closing brace");
        require(cleaned.find('{', i + 1) > e, "Nested braces are not supported");
        require(cleaned.substr(i + 1, e - i - 1).find_first_not_of(" \t\r\n") != std::string::npos,
                "Empty simplex is implicit");
        parseOne(cleaned.substr(i + 1, e - i - 1));
        i = e + 1;
      } else {
        require(std::string(" ,;\t\r\n").find(cleaned[i]) != std::string::npos,
                "Unexpected text outside simplex braces");
        ++i;
      }
    }
  } else {
    for (auto &c : cleaned)
      if (c == ';')
        c = '\n';
    std::istringstream rows(cleaned);
    while (std::getline(rows, line))
      parseOne(line);
  }
  for (auto it = out.positions.begin(); it != out.positions.end();)
    if (!out.contains({it->first}))
      it = out.positions.erase(it);
    else
      ++it;
  return out;
}
std::string serialize(const Complex &k) {
  std::ostringstream o;
  o << "# Simplicial Studio | maximal simplices; all nonempty faces are implicit\n";
  for (auto [v, p] : k.positions)
    o << "# position " << v << " " << std::setprecision(12) << p.x << " " << p.y << " " << p.z << "\n";
  for (const auto &f : k.facets())
    o << simplexText(f) << "\n";
  return o.str();
}
Complex preset(const std::string &kind, int parameter) {
  Complex k;
  k.name = kind;
  if (kind == "point") {
    k.add({0});
    k.positions[0] = {0, 0, 0};
  } else if (kind == "simplex" || kind == "boundary") {
    require(parameter >= 0, "Dimension must be nonnegative");
    require(parameter <= 1000000000, "Dimension exceeds the supported vertex label range");
    Simplex s(static_cast<std::size_t>(parameter) + 1);
    std::iota(s.begin(), s.end(), 0);
    if (kind == "simplex")
      k.add(s);
    else
      for (int i = 0; i <= parameter; ++i) {
        auto f = s;
        f.erase(f.begin() + i);
        if (!f.empty())
          k.add(f);
      }
    for (int i = 0; i <= parameter; ++i)
      k.positions[i] = {std::cos(2 * pi * i / (parameter + 1)), std::sin(2 * pi * i / (parameter + 1)),
                        i % 2 ? .6 : -.6};
  } else if (kind == "circle" || kind == "disk") {
    require(parameter >= 3 && parameter <= 1000, "Use between 3 and 1000 boundary vertices");
    for (int i = 0; i < parameter; ++i) {
      if (kind == "circle")
        k.add({i, (i + 1) % parameter});
      else
        k.add({i, (i + 1) % parameter, parameter});
      k.positions[i] = {1.7 * std::cos(2 * pi * i / parameter), 1.7 * std::sin(2 * pi * i / parameter), 0};
    }
    if (kind == "disk")
      k.positions[parameter] = {0, 0, 0};
  } else if (kind == "cube") {
    // Cone a compatible triangulation of the six square boundary faces.
    for (int v = 0; v < 8; ++v)
      k.positions[v] = {(v & 1) ? 1.4 : -1.4, (v & 2) ? 1.4 : -1.4, (v & 4) ? 1.4 : -1.4};
    k.positions[8] = {0, 0, 0};
    for (int axis = 0; axis < 3; ++axis) {
      int u = 1 << ((axis + 1) % 3), v = 1 << ((axis + 2) % 3);
      for (int side : {0, 1 << axis}) {
        k.add({side, side | u, side | u | v, 8});
        k.add({side, side | v, side | u | v, 8});
      }
    }
  } else if (kind == "sphere") {
    require(parameter >= 0 && parameter < 500000000,
            "Sphere dimension exceeds the supported vertex label range");
    Simplex f;
    std::function<void(int)> visit = [&](int axis) {
      if (axis == parameter + 1) {
        k.add(f);
        return;
      }
      for (int sign = 0; sign < 2; ++sign) {
        f.push_back(axis * 2 + sign);
        visit(axis + 1);
        f.pop_back();
      }
    };
    visit(0);
    for (int axis = 0; axis <= parameter; ++axis)
      for (int sign = 0; sign < 2; ++sign) {
        double t = sign ? 1.7 : -1.7;
        Vec3 p;
        if (axis == 0)
          p.x = t;
        else if (axis == 1)
          p.y = t;
        else if (axis == 2)
          p.z = t;
        else
          p = {t * std::cos(axis * 2.4), t * std::sin(axis * 2.4), t * .4};
        k.positions[axis * 2 + sign] = p;
      }
  } else if (kind == "torus" || kind == "klein") {
    require(parameter >= 4 && parameter <= 25, "Grid size must be 4..25");
    int n = parameter, m = parameter;
    auto id = [&](int i, int j) {
      if (j == m) {
        j = 0;
        if (kind == "klein")
          i = (n - i) % n;
      }
      i = (i % n + n) % n;
      return j * n + i;
    };
    for (int j = 0; j < m; ++j)
      for (int i = 0; i < n; ++i) {
        k.add({id(i, j), id(i + 1, j), id(i + 1, j + 1)});
        k.add({id(i, j), id(i, j + 1), id(i + 1, j + 1)});
        double u = 2 * pi * i / n, v = 2 * pi * j / m;
        if (kind == "torus")
          k.positions[id(i, j)] = {(1.45 + .53 * std::cos(v)) * std::cos(u),
                                   (1.45 + .53 * std::cos(v)) * std::sin(u), .53 * std::sin(v)};
        else {
          std::swap(u, v);
          k.positions[id(i, j)] = {
              (1.25 + .4 * std::cos(u / 2) * std::sin(v) - .4 * std::sin(u / 2) * std::sin(2 * v)) *
                  std::cos(u),
              (1.25 + .4 * std::cos(u / 2) * std::sin(v) - .4 * std::sin(u / 2) * std::sin(2 * v)) *
                  std::sin(u),
              .4 * std::sin(u / 2) * std::sin(v) + .4 * std::cos(u / 2) * std::sin(2 * v)};
        }
      }
  } else if (kind == "mobius") {
    require(parameter >= 4 && parameter <= 100, "Strip length must be 4..100");
    int n = parameter;
    auto id = [&](int i, int j) { return i == n ? 1 - j : i * 2 + j; };
    for (int i = 0; i < n; ++i) {
      k.add({id(i, 0), id(i, 1), id(i + 1, 1)});
      k.add({id(i, 0), id(i + 1, 0), id(i + 1, 1)});
    }
    for (int i = 0; i < n; ++i)
      for (int j = 0; j < 2; ++j) {
        double u = 2 * pi * i / n, t = (j - .5) * .8;
        k.positions[id(i, j)] = {(1.5 + t * std::cos(u / 2)) * std::cos(u),
                                 (1.5 + t * std::cos(u / 2)) * std::sin(u), t * std::sin(u / 2)};
      }
  } else if (kind == "rp2") {
    for (auto f : std::vector<Simplex>{{0, 1, 2},
                                       {0, 1, 3},
                                       {0, 2, 4},
                                       {0, 3, 5},
                                       {0, 4, 5},
                                       {1, 2, 5},
                                       {1, 3, 4},
                                       {1, 4, 5},
                                       {2, 3, 4},
                                       {2, 3, 5}})
      k.add(f);
    for (int i = 0; i < 6; ++i)
      k.positions[i] = {1.5 * std::cos(2 * pi * i / 6), 1.5 * std::sin(2 * pi * i / 6), (i % 2 ? -.7 : .7)};
  } else if (kind == "interval") {
    k.add({0, 1});
    k.positions[0] = {-1.5, 0, 0};
    k.positions[1] = {1.5, 0, 0};
  } else
    throw std::runtime_error("Unknown space: " + kind);
  return k;
}
Complex disjointUnion(const Complex &a, const Complex &b) {
  Complex k = a;
  k.name = "Disjoint union";
  auto labels = freshLabels(a, b);
  addMapped(k, b, labels);
  double maxA = 0, minB = 0;
  for (auto [v, p] : a.positions) {
    (void)v;
    maxA = std::max(maxA, p.x);
  }
  for (auto [v, p] : b.positions) {
    (void)v;
    minB = std::min(minB, p.x);
  }
  for (auto [v, p] : b.positions)
    k.positions[labels[v]] = {p.x + maxA - minB + 1, p.y, p.z};
  return k;
}
Complex wedge(const Complex &a, const Complex &b, int anchorA, int anchorB) {
  require(!a.cells.empty() && !b.cells.empty(), "Wedge requires two nonempty complexes");
  if (anchorA < 0)
    anchorA = a.vertices().front();
  if (anchorB < 0)
    anchorB = b.vertices().front();
  require(a.contains({anchorA}) && b.contains({anchorB}), "Wedge basepoint is not a vertex");
  auto labels = freshLabels(a, b);
  labels[anchorB] = anchorA;
  Complex k = a;
  k.name = "Wedge";
  addMapped(k, b, labels);
  if (a.positions.count(anchorA) && b.positions.count(anchorB)) {
    auto u = a.positions.at(anchorA), v = b.positions.at(anchorB);
    for (auto [w, p] : b.positions)
      k.positions[labels[w]] = {u.x - (p.x - v.x), u.y - (p.y - v.y), u.z - (p.z - v.z)};
  }
  return k;
}
Complex join(const Complex &a, const Complex &b) {
  require(!a.cells.empty() && !b.cells.empty(), "Join requires two nonempty complexes");
  auto labels = freshLabels(a, b);
  Complex k;
  k.name = "Join";
  k.positions = a.positions;
  for (auto [v, p] : b.positions)
    k.positions[labels[v]] = {p.x * .7, p.y * .7, p.z + 2.4};
  auto fa = a.facets(), fb = b.facets();
  for (const auto &x : fa)
    for (const auto &y : fb) {
      auto s = x, t = remap(y, labels);
      s.insert(s.end(), t.begin(), t.end());
      k.add(s);
    }
  return k;
}
Complex cone(const Complex &a) {
  if (a.cells.empty())
    return preset("point");
  Complex k = a;
  k.name = "Cone";
  int apex = nextVertex(a);
  k.positions[apex] = {0, 0, 2.4};
  for (auto f : a.facets()) {
    f.push_back(apex);
    k.add(f);
  }
  return k;
}
Complex suspension(const Complex &a) {
  require(!a.cells.empty(), "Suspension requires a nonempty complex");
  Complex points;
  points.add({0});
  points.add({1});
  points.positions[0] = {0, 0, 2};
  points.positions[1] = {0, 0, -2};
  auto k = join(a, points);
  k.name = "Suspension";
  int v = nextVertex(a);
  k.positions[v] = {0, 0, 2.2};
  k.positions[v + 1] = {0, 0, -2.2};
  return k;
}
Complex product(const Complex &a, const Complex &b) {
  require(!a.cells.empty() && !b.cells.empty(), "Product requires two nonempty complexes");
  Complex k;
  k.name = "Product";
  std::map<std::pair<int, int>, int> vertices;
  int next = 0;
  auto av = a.vertices(), bv = b.vertices();
  for (int x : av)
    for (int y : bv) {
      int v = next++;
      vertices[{x, y}] = v;
      if (a.positions.count(x) && b.positions.count(y)) {
        auto p = a.positions.at(x), q = b.positions.at(y);
        k.positions[v] = {p.x + .55 * q.x, p.y + .55 * q.y, p.z + .55 * q.z};
      }
    }
  for (const auto &x : a.facets())
    for (const auto &y : b.facets()) {
      Simplex path;
      std::function<void(std::size_t, std::size_t)> walk = [&](std::size_t i, std::size_t j) {
        path.push_back(vertices.at({x[i], y[j]}));
        if (i + 1 == x.size() && j + 1 == y.size()) {
          k.add(path);
        } else {
          if (i + 1 < x.size())
            walk(i + 1, j);
          if (j + 1 < y.size())
            walk(i, j + 1);
        }
        path.pop_back();
      };
      walk(0, 0);
    }
  // Recognize a product of polygonal circles and use its standard embedding.
  auto cycleA = cycleOrder(a), cycleB = cycleOrder(b);
  if (!cycleA.empty() && !cycleB.empty())
    for (std::size_t i = 0; i < cycleA.size(); ++i)
      for (std::size_t j = 0; j < cycleB.size(); ++j) {
        double u = 2 * pi * i / cycleA.size(), v = 2 * pi * j / cycleB.size();
        k.positions[vertices.at({cycleA[i], cycleB[j]})] = {(1.45 + .53 * std::cos(v)) * std::cos(u),
                                                            (1.45 + .53 * std::cos(v)) * std::sin(u),
                                                            .53 * std::sin(v)};
      }
  return k;
}
bool closedPseudomanifold(const Complex &k) {
  const int d = k.dimension();
  if (d < 1)
    return false;
  auto facets = k.facets();
  std::map<Simplex, std::vector<int>> ridges;
  for (std::size_t j = 0; j < facets.size(); ++j) {
    const auto &f = facets[j];
    if (static_cast<int>(f.size()) != d + 1)
      return false;
    for (std::size_t i = 0; i < f.size(); ++i) {
      auto r = f;
      r.erase(r.begin() + i);
      ridges[r].push_back(static_cast<int>(j));
    }
  }
  std::vector<std::vector<int>> graph(facets.size());
  for (const auto &entry : ridges) {
    const auto &incident = entry.second;
    if (incident.size() != 2)
      return false;
    graph[incident[0]].push_back(incident[1]);
    graph[incident[1]].push_back(incident[0]);
  }
  std::set<int> seen;
  std::queue<int> queue;
  queue.push(0);
  seen.insert(0);
  while (!queue.empty()) {
    int u = queue.front();
    queue.pop();
    for (int v : graph[u])
      if (seen.insert(v).second)
        queue.push(v);
  }
  if (seen.size() != facets.size())
    return false;
  // In dimension two, links must be circles: this excludes pinched surfaces.
  if (d == 2)
    for (int v : k.vertices()) {
      std::map<int, std::set<int>> link;
      for (const auto &f : facets)
        if (std::binary_search(f.begin(), f.end(), v)) {
          Simplex e;
          for (int w : f)
            if (w != v)
              e.push_back(w);
          link[e[0]].insert(e[1]);
          link[e[1]].insert(e[0]);
        }
      for (const auto &entry : link)
        if (entry.second.size() != 2)
          return false;
      std::set<int> ls;
      std::queue<int> lq;
      lq.push(link.begin()->first);
      ls.insert(lq.front());
      while (!lq.empty()) {
        int u = lq.front();
        lq.pop();
        for (int w : link[u])
          if (ls.insert(w).second)
            lq.push(w);
      }
      if (ls.size() != link.size())
        return false;
    }
  return true;
}
Complex connectedSum(const Complex &a, const Complex &b, Simplex facetA, Simplex facetB) {
  require(a.dimension() == b.dimension(), "Connected sum requires equal dimensions");
  require(closedPseudomanifold(a) && closedPseudomanifold(b),
          "Connected sum requires connected closed pure pseudomanifolds (and circle links for surfaces)");
  auto af = a.facets(), bf = b.facets();
  if (facetA.empty())
    facetA = af.front();
  if (facetB.empty())
    facetB = bf.front();
  require(std::find(af.begin(), af.end(), facetA) != af.end() &&
              std::find(bf.begin(), bf.end(), facetB) != bf.end(),
          "Choose a maximal simplex in each operand");
  require(facetA.size() == facetB.size(), "Facets have different dimensions");
  // Subdivide both removed facets before gluing. The new collar vertices keep
  // distinct outside simplices from accidentally becoming identified.
  auto puncture = [](const Complex &x, const Simplex &f) {
    Complex out = x;
    out.cells.erase(f);
    int inner = nextVertex(x);
    Simplex inside;
    for (std::size_t i = 0; i < f.size(); ++i) {
      inside.push_back(inner + static_cast<int>(i));
      auto p = x.positions.count(f[i]) ? x.positions.at(f[i]) : Vec3{};
      out.positions[inside.back()] = {p.x * .35, p.y * .35, p.z * .35};
    }
    // Triangulate boundary(f) x I using the same ordered staircase rule.
    for (std::size_t omitted = 0; omitted < f.size(); ++omitted) {
      Simplex face;
      for (std::size_t i = 0; i < f.size(); ++i)
        if (i != omitted)
          face.push_back(static_cast<int>(i));
      for (std::size_t split = 0; split < face.size(); ++split) {
        Simplex cell;
        for (std::size_t j = 0; j <= split; ++j)
          cell.push_back(f[face[j]]);
        for (std::size_t j = split; j < face.size(); ++j)
          cell.push_back(inside[face[j]]);
        out.add(cell);
      }
    }
    return std::make_pair(out, inside);
  };
  auto pa = puncture(a, facetA), pb = puncture(b, facetB);
  auto labels = freshLabels(pa.first, pb.first);
  for (std::size_t i = 0; i < pa.second.size(); ++i)
    labels[pb.second[i]] = pa.second[i];
  Complex k = pa.first;
  addMapped(k, pb.first, labels);
  k.name = "Connected sum";
  require(closedPseudomanifold(k), "Gluing failed the closed pseudomanifold check");
  return k;
}
Complex quotientModel(const Complex &k, const Complex &a) {
  require(!a.cells.empty(), "Select a nonempty subcomplex A before forming K/A");
  verifySubcomplex(k, a);
  Complex out = k;
  int apex = nextVertex(k);
  out.positions[apex] = {0, 0, 2.7};
  for (auto f : a.facets()) {
    f.push_back(apex);
    out.add(f);
  }
  out.name = "K/A (mapping cone model)";
  return out;
}
Complex subdivision(const Complex &k) {
  Complex out;
  out.name = "Barycentric subdivision";
  std::map<Simplex, int> label;
  int next = 0;
  for (const auto &s : k.cells) {
    label[s] = next;
    Vec3 p;
    for (int v : s)
      if (k.positions.count(v)) {
        auto q = k.positions.at(v);
        p.x += q.x / s.size();
        p.y += q.y / s.size();
        p.z += q.z / s.size();
      }
    out.positions[next++] = p;
  }
  for (auto f : k.facets()) {
    do {
      Simplex chain, prefix;
      for (int v : f) {
        prefix.push_back(v);
        std::sort(prefix.begin(), prefix.end());
        chain.push_back(label.at(prefix));
      }
      out.add(chain);
    } while (std::next_permutation(f.begin(), f.end()));
  }
  return out;
}
Complex skeleton(const Complex &k, int dimension) {
  require(dimension >= 0, "Skeleton dimension must be nonnegative");
  Complex out = k;
  out.name = "Skeleton";
  for (auto it = out.cells.begin(); it != out.cells.end();)
    if (static_cast<int>(it->size()) > dimension + 1)
      it = out.cells.erase(it);
    else
      ++it;
  return out;
}
Complex selectedSubcomplex(const Complex &k, const std::vector<Simplex> &selection) {
  Complex out;
  out.name = "A";
  for (const auto &s : selection) {
    require(k.contains(s), "Selected simplex is not in K");
    out.add(s);
  }
  return out;
}
std::vector<Collapse> simplify(Complex &k, bool oneStep, const Complex *protect,
                               const std::atomic<bool> *cancel) {
  if (protect)
    verifySubcomplex(k, *protect);
  std::vector<Collapse> log;
  std::map<Simplex, std::set<Simplex, SimplexLess>, SimplexLess> cofaces;
  std::set<Simplex, SimplexLess> candidates;
  auto faces = [](const Simplex &s) {
    std::vector<Simplex> out;
    if (s.size() > 1)
      for (std::size_t i = 0; i < s.size(); ++i) {
        auto f = s;
        f.erase(f.begin() + i);
        out.push_back(std::move(f));
      }
    return out;
  };
  for (const auto &s : k.cells)
    for (const auto &f : faces(s))
      cofaces[f].insert(s);
  auto free = [&](const Simplex &f) {
    auto it = cofaces.find(f);
    if (!k.contains(f) || it == cofaces.end() || it->second.size() != 1)
      return false;
    const auto &t = *it->second.begin();
    auto above = cofaces.find(t);
    return (above == cofaces.end() || above->second.empty()) &&
           (!protect || (!protect->contains(f) && !protect->contains(t)));
  };
  for (const auto &s : k.cells)
    if (free(s))
      candidates.insert(s);
  while (!candidates.empty()) {
    checkCancel(cancel);
    auto face = *candidates.rbegin();
    candidates.erase(face);
    if (!free(face))
      continue;
    auto coface = *cofaces.at(face).begin();
    k.cells.erase(face);
    k.cells.erase(coface);
    log.push_back({face, coface});
    std::set<Simplex, SimplexLess> affected;
    for (const auto &removed : {face, coface})
      for (const auto &f : faces(removed)) {
        cofaces[f].erase(removed);
        affected.insert(f);
        // A face can become free when its sole coface becomes maximal.
        for (const auto &ff : faces(f))
          affected.insert(ff);
      }
    cofaces.erase(face);
    cofaces.erase(coface);
    for (const auto &f : affected)
      if (free(f))
        candidates.insert(f);
    if (oneStep)
      break;
  }
  for (auto it = k.positions.begin(); it != k.positions.end();)
    if (!k.contains({it->first}))
      it = k.positions.erase(it);
    else
      ++it;
  return log;
}
} // namespace topo
