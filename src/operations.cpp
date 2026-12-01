#include "topology.hpp"
#include <algorithm>
#include <functional>
#include <iterator>
#include <numeric>
#include <stdexcept>

namespace topo {
namespace {
void require(bool ok, const char *message) {
  if (!ok)
    throw std::runtime_error(message);
}
void cancelled(const std::atomic<bool> *cancel) {
  if (cancel && cancel->load())
    throw std::runtime_error("Calculation cancelled");
}
using Links = std::set<Simplex, SimplexLess>;
Links vertexLink(const std::vector<Simplex> &incident, int vertex) {
  Links out;
  for (auto s : incident) {
    auto it = std::lower_bound(s.begin(), s.end(), vertex);
    s.erase(it);
    out.insert(std::move(s));
  }
  return out;
}
bool admissible(const Links &a, const Links &b, int u, int v) {
  Links intersection, edge;
  std::set_intersection(a.begin(), a.end(), b.begin(), b.end(),
                        std::inserter(intersection, intersection.end()), SimplexLess{});
  for (auto s : a)
    if (std::binary_search(s.begin(), s.end(), v)) {
      s.erase(std::lower_bound(s.begin(), s.end(), v));
      edge.insert(std::move(s));
    }
  (void)u;
  return intersection == edge;
}
Complex contract(const Complex &k, int u, int v) {
  Complex out;
  out.name = k.name;
  out.positions = k.positions;
  for (auto s : k.cells) {
    for (auto &w : s)
      if (w == v)
        w = u;
    std::sort(s.begin(), s.end());
    s.erase(std::unique(s.begin(), s.end()), s.end());
    out.cells.insert(std::move(s));
  }
  if (k.positions.count(u) && k.positions.count(v)) {
    auto a = k.positions.at(u), b = k.positions.at(v);
    out.positions[u] = {(a.x + b.x) / 2, (a.y + b.y) / 2, (a.z + b.z) / 2};
  }
  out.positions.erase(v);
  return out;
}
struct Refined {
  Complex k, domain;
  std::map<int, int> equivalence;
};
Simplex image(const Simplex &s, const std::map<int, int> &eq) {
  Simplex out;
  for (int v : s)
    out.push_back(eq.at(v));
  std::sort(out.begin(), out.end());
  return out;
}
bool projectQuotient(const Refined &source, Complex &out, Simplex &offending) {
  out = Complex{};
  out.name = "Glued complex";
  std::map<Simplex, std::pair<Simplex, bool>, SimplexLess> fromDomain;
  for (const auto &s : source.k.cells) {
    auto mapped = image(s, source.equivalence);
    if (std::adjacent_find(mapped.begin(), mapped.end()) != mapped.end()) {
      offending = s;
      return false;
    }
    bool inside = source.domain.contains(s);
    auto previous = fromDomain.find(mapped);
    // Two distinct outside cells must remain distinct in the topological quotient.
    if (previous != fromDomain.end() && (!inside || !previous->second.second)) {
      offending = inside ? previous->second.first : s;
      return false;
    }
    fromDomain[mapped] = {s, inside};
    out.cells.insert(std::move(mapped));
  }
  std::map<int, int> count;
  for (auto [v, p] : source.k.positions) {
    int root = source.equivalence.at(v);
    auto &q = out.positions[root];
    q.x += p.x;
    q.y += p.y;
    q.z += p.z;
    ++count[root];
  }
  for (auto &[v, p] : out.positions) {
    p.x /= count[v];
    p.y /= count[v];
    p.z /= count[v];
  }
  return true;
}
void separateOutsideCell(Refined &source, const Simplex &face) {
  require(face.size() > 1 && !source.domain.contains(face),
          "Cannot refine a glued face without an explicit correspondence");
  auto vertices = source.k.vertices();
  require(!vertices.empty() && vertices.back() < 1000000000, "Vertex label overflow");
  int center = vertices.back() + 1;
  std::vector<Simplex> incident;
  for (const auto &f : source.k.facets())
    if (subset(face, f))
      incident.push_back(f);
  Vec3 p;
  bool positioned = true;
  for (int v : face) {
    auto it = source.k.positions.find(v);
    if (it == source.k.positions.end()) {
      positioned = false;
      break;
    }
    p.x += it->second.x / face.size();
    p.y += it->second.y / face.size();
    p.z += it->second.z / face.size();
  }
  // Stellar subdivision changes only the closed star of an offending cell.
  // Its support is outside the gluing domain, so every prescribed face map
  // remains unchanged. New vertices have no identifications.
  source.k.eraseStar(face);
  for (const auto &f : incident)
    for (int v : face) {
      auto cell = f;
      cell.erase(std::lower_bound(cell.begin(), cell.end(), v));
      cell.push_back(center);
      source.k.add(std::move(cell));
    }
  if (positioned)
    source.k.positions[center] = p;
  source.equivalence[center] = center;
}
} // namespace
bool linkCondition(const Complex &k, int u, int v) {
  Simplex edge = {u, v};
  std::sort(edge.begin(), edge.end());
  if (u == v || !k.contains(edge))
    return false;
  std::vector<Simplex> a, b;
  for (const auto &s : k.cells) {
    if (std::binary_search(s.begin(), s.end(), u))
      a.push_back(s);
    if (std::binary_search(s.begin(), s.end(), v))
      b.push_back(s);
  }
  return admissible(vertexLink(a, u), vertexLink(b, v), u, v);
}
Reduction reduce(Complex &k, const Complex *protect, const std::atomic<bool> *cancel) {
  require(k.valid(), "K is not a simplicial complex");
  Reduction report;
  std::set<int> fixed;
  if (protect) {
    require(protect->valid(), "Invalid protected subcomplex");
    for (const auto &s : protect->cells)
      require(k.contains(s), "A must be a subcomplex of K");
    for (int v : protect->vertices())
      fixed.insert(v);
  }
  for (;;) {
    cancelled(cancel);
    auto collapsed = simplify(k, false, protect, cancel);
    report.collapses.insert(report.collapses.end(), collapsed.begin(), collapsed.end());
    std::map<int, std::vector<Simplex>> incident;
    for (const auto &s : k.cells)
      for (int v : s)
        incident[v].push_back(s);
    auto edges = k.inDimension(1);
    // Local candidates first; old labels are retained whenever possible.
    std::stable_sort(edges.begin(), edges.end(), [&](const auto &a, const auto &b) {
      return incident[a[0]].size() + incident[a[1]].size() < incident[b[0]].size() + incident[b[1]].size();
    });
    std::map<int, Links> cache;
    bool changed = false;
    for (const auto &e : edges) {
      cancelled(cancel);
      int u = e[0], v = e[1];
      if (fixed.count(u) || fixed.count(v))
        continue;
      if (!cache.count(u))
        cache[u] = vertexLink(incident[u], u);
      if (!cache.count(v))
        cache[v] = vertexLink(incident[v], v);
      if (!admissible(cache.at(u), cache.at(v), u, v))
        continue;
      auto out = contract(k, u, v);
      require(out.cells.size() < k.cells.size() && out.valid(), "Invalid edge contraction");
      k = std::move(out);
      report.contractions.push_back({u, v});
      changed = true;
      break;
    }
    if (!changed)
      break;
  }
  return report;
}
Gluing glue(const Complex &k, const std::vector<Simplex> &chosen, bool reverse) {
  require(k.valid(), "K is not a simplicial complex");
  require(chosen.size() >= 2, "Select at least two simplices to glue");
  std::set<Simplex, SimplexLess> unique;
  Refined current;
  current.k = k;
  std::map<int, int> parent;
  for (int v : k.vertices())
    parent[v] = v;
  std::function<int(int)> root = [&](int v) { return parent[v] == v ? v : parent[v] = root(parent[v]); };
  const auto &base = chosen.front();
  for (std::size_t j = 0; j < chosen.size(); ++j) {
    const auto &s = chosen[j];
    require(k.contains(s), "Selected simplex is not in K");
    require(s.size() == base.size(), "Gluing requires simplices of the same dimension");
    require(unique.insert(s).second, "The same simplex was selected twice");
    current.domain.add(s);
    if (j)
      for (std::size_t i = 0; i < s.size(); ++i) {
        int u = root(base[i]), v = root(s[reverse ? s.size() - 1 - i : i]);
        parent[v] = u;
      }
  }
  for (int v : k.vertices())
    current.equivalence[v] = root(v);
  // Inconsistent overlaps would fold a chosen face onto itself. Such maps need
  // explicit face-map data, rather than a vertex-order correspondence.
  for (const auto &s : chosen) {
    auto mapped = image(s, current.equivalence);
    require(std::adjacent_find(mapped.begin(), mapped.end()) == mapped.end(),
            "Incompatible overlapping simplices; reverse the correspondence or choose disjoint simplices");
  }
  Gluing result;
  Simplex offending;
  while (!projectQuotient(current, result.complex, offending)) {
    separateOutsideCell(current, offending);
    ++result.subdivisions;
  }
  return result;
}
} // namespace topo
