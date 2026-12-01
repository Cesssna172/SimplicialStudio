#include "topology.hpp"
#include <algorithm>
#include <cmath>
#include <functional>
#include <iterator>
#include <numeric>
#include <sstream>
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
  std::map<Simplex, Simplex, SimplexLess> domainClasses;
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
    if (previous != fromDomain.end() && inside && !source.domainClasses.empty())
      require(source.domainClasses.at(s) == source.domainClasses.at(previous->second.first),
              "Refined gluing has an unintended identification of domain cells");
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
int stellar(Complex &complex, const Simplex &face) {
  require(face.size() > 1 && complex.contains(face), "Choose an existing simplex of positive dimension");
  auto vertices = complex.vertices();
  require(!vertices.empty() && vertices.back() < 1000000000, "Vertex label overflow");
  int center = vertices.back() + 1;
  std::vector<Simplex> incident;
  for (const auto &f : complex.facets())
    if (subset(face, f))
      incident.push_back(f);
  Vec3 p;
  bool positioned = true;
  for (int v : face) {
    auto it = complex.positions.find(v);
    if (it == complex.positions.end()) {
      positioned = false;
      break;
    }
    p.x += it->second.x / face.size();
    p.y += it->second.y / face.size();
    p.z += it->second.z / face.size();
  }
  complex.eraseStar(face);
  for (const auto &f : incident)
    for (int v : face) {
      auto cell = f;
      cell.erase(std::lower_bound(cell.begin(), cell.end(), v));
      cell.push_back(center);
      complex.add(std::move(cell));
    }
  if (positioned)
    complex.positions[center] = p;
  return center;
}
void separateOutsideCell(Refined &source, const Simplex &face) {
  require(!source.domain.contains(face), "Outside-cell refinement must preserve the gluing domain");
  int center = stellar(source.k, face);
  source.equivalence[center] = center;
}
using FaceMap = std::map<int, int>;
using CellClasses = std::map<Simplex, Simplex, SimplexLess>;
bool mappedFace(const Simplex &face, const FaceMap &map, Simplex &target) {
  target.clear();
  for (int v : face) {
    auto it = map.find(v);
    if (it == map.end())
      return false;
    target.push_back(it->second);
  }
  std::sort(target.begin(), target.end());
  return true;
}
// Classify actual cells under the prescribed face maps. Vertex classes alone
// would lose the two distinct halves of a loop or distinct face incidences.
CellClasses cellClasses(const Complex &domain, const std::vector<FaceMap> &maps) {
  std::vector<Simplex> faces(domain.cells.begin(), domain.cells.end());
  std::map<Simplex, std::size_t, SimplexLess> index;
  std::vector<std::size_t> parent(faces.size());
  for (std::size_t i = 0; i < faces.size(); ++i) {
    index[faces[i]] = i;
    parent[i] = i;
  }
  auto root = [&](std::size_t i) {
    std::size_t r = i;
    while (parent[r] != r)
      r = parent[r];
    while (parent[i] != i) {
      auto next = parent[i];
      parent[i] = r;
      i = next;
    }
    return r;
  };
  for (const auto &map : maps)
    for (std::size_t i = 0; i < faces.size(); ++i) {
      Simplex target;
      if (!mappedFace(faces[i], map, target))
        continue;
      auto found = index.find(target);
      require(found != index.end(), "Face correspondence leaves the gluing domain");
      auto a = root(i), b = root(found->second);
      if (a != b)
        parent[std::max(a, b)] = std::min(a, b);
    }
  CellClasses out;
  for (std::size_t i = 0; i < faces.size(); ++i)
    out[faces[i]] = faces[root(i)];
  return out;
}
struct DomainRefinement {
  Complex k, domain;
  std::vector<FaceMap> maps;
  std::map<Simplex, int, SimplexLess> vertexOfFace;
  std::size_t steps = 0, triangleSplits = 0;
};
// Subdivide only the gluing subcomplex, extending each stellar move to its
// incident cofaces. Decreasing face dimension produces the derived subdivision;
// a triangle is first split into three, and its edges are then split separately.
DomainRefinement refineDomain(const Complex &k, const Complex &domain, const std::vector<FaceMap> &maps) {
  DomainRefinement out;
  out.k = k;
  for (auto it = domain.cells.rbegin(); it != domain.cells.rend(); ++it) {
    const auto &face = *it;
    if (face.size() == 1)
      out.vertexOfFace[face] = face[0];
    else {
      out.vertexOfFace[face] = stellar(out.k, face);
      ++out.steps;
      if (face.size() == 3)
        ++out.triangleSplits;
    }
  }
  auto barycentric = subdivision(domain);
  std::vector<int> labels;
  for (const auto &face : domain.cells)
    labels.push_back(out.vertexOfFace.at(face));
  for (const auto &s : barycentric.cells) {
    Simplex face;
    for (int v : s)
      face.push_back(labels.at(v));
    std::sort(face.begin(), face.end());
    require(out.k.contains(face), "Relative subdivision did not extend to the ambient complex");
    out.domain.cells.insert(std::move(face));
  }
  for (const auto &map : maps) {
    FaceMap refined;
    for (const auto &face : domain.cells) {
      Simplex target;
      if (mappedFace(face, map, target))
        refined[out.vertexOfFace.at(face)] = out.vertexOfFace.at(target);
    }
    out.maps.push_back(std::move(refined));
  }
  return out;
}
} // namespace
Complex splitTriangles(const Complex &k, const std::vector<Simplex> &chosen) {
  require(k.valid(), "K is not a simplicial complex");
  auto faces = chosen.empty() ? k.inDimension(2) : chosen;
  std::set<Simplex, SimplexLess> unique;
  for (const auto &f : faces) {
    require(f.size() == 3 && k.contains(f), "Choose existing triangles to split");
    require(unique.insert(f).second, "The same triangle was selected twice");
  }
  Complex out = k;
  for (const auto &f : faces)
    stellar(out, f);
  out.name = "Central triangle subdivision";
  return out;
}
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
Gluing glueFaces(const Complex &k, const std::vector<FacePairing> &pairs) {
  require(k.valid(), "K is not a simplicial complex");
  require(!pairs.empty(), "Enter at least one pair of faces");
  std::vector<Simplex> chosen;
  Refined current;
  current.k = k;
  std::map<int, int> parent;
  for (int v : k.vertices())
    parent[v] = v;
  std::function<int(int)> root = [&](int v) { return parent[v] == v ? v : parent[v] = root(parent[v]); };
  std::vector<FaceMap> maps;
  for (const auto &pair : pairs) {
    require(!pair.source.empty() && pair.source.size() == pair.target.size(),
            "Each pair must contain two nonempty faces of equal dimension");
    for (auto s : {pair.source, pair.target}) {
      std::sort(s.begin(), s.end());
      require(std::adjacent_find(s.begin(), s.end()) == s.end(), "Repeated vertex in a paired face");
      require(k.contains(s), "A paired face is not in K");
      current.domain.add(s);
      chosen.push_back(std::move(s));
    }
    FaceMap map;
    for (std::size_t i = 0; i < pair.source.size(); ++i) {
      map[pair.source[i]] = pair.target[i];
      int u = root(pair.source[i]), v = root(pair.target[i]);
      parent[v] = u;
    }
    maps.push_back(std::move(map));
  }
  for (int v : k.vertices())
    current.equivalence[v] = root(v);
  bool needsRefinement = false;
  for (const auto &s : chosen) {
    auto mapped = image(s, current.equivalence);
    if (std::adjacent_find(mapped.begin(), mapped.end()) != mapped.end())
      needsRefinement = true;
  }
  // Different cells can have the same vertex classes even without a collapsed
  // edge. Compare cell orbits as well before projecting a multi-pair scheme.
  current.domainClasses = cellClasses(current.domain, maps);
  std::map<Simplex, Simplex, SimplexLess> projectedClasses;
  for (const auto &s : current.domain.cells) {
    auto key = image(s, current.equivalence);
    auto [it, inserted] = projectedClasses.emplace(key, current.domainClasses.at(s));
    if (!inserted && it->second != current.domainClasses.at(s))
      needsRefinement = true;
  }
  Gluing result;
  // Honor the central 1-to-3 triangle split near the selected domain. These
  // triangles are outside the domain, so the original selected edges survive.
  for (const auto &triangle : k.inDimension(2))
    if (!current.domain.contains(triangle)) {
      bool touches = false;
      for (const auto &s : chosen)
        if (subset(s, triangle)) {
          touches = true;
          break;
        }
      if (touches) {
        separateOutsideCell(current, triangle);
        ++result.subdivisions;
        ++result.triangleSplits;
      }
    }
  if (needsRefinement) {
    auto first = refineDomain(current.k, current.domain, maps);
    auto classes = cellClasses(first.domain, first.maps);
    auto second = refineDomain(first.k, first.domain, first.maps);
    result.subdivisions += first.steps + second.steps;
    result.triangleSplits += first.triangleSplits + second.triangleSplits;
    current.k = std::move(second.k);
    current.domain = std::move(second.domain);
    current.domainClasses = cellClasses(current.domain, second.maps);
    current.equivalence.clear();
    for (int v : current.k.vertices())
      current.equivalence[v] = v;
    for (const auto &[face, representative] : classes)
      current.equivalence[second.vertexOfFace.at(face)] = second.vertexOfFace.at(representative);
    result.refinedDomain = true;
  }
  Simplex offending;
  while (!projectQuotient(current, result.complex, offending)) {
    separateOutsideCell(current, offending);
    ++result.subdivisions;
  }
  for (const auto &[v, p] : current.k.positions)
    result.sourcePositions.emplace(current.equivalence.at(v), p);
  return result;
}
Gluing glue(const Complex &k, const std::vector<Simplex> &chosen, bool reverse) {
  require(chosen.size() >= 2, "Select at least two simplices to glue");
  std::set<Simplex, SimplexLess> unique;
  std::vector<FacePairing> pairs;
  for (std::size_t j = 0; j < chosen.size(); ++j) {
    require(unique.insert(chosen[j]).second, "The same simplex was selected twice");
    if (j) {
      auto target = chosen[j];
      if (reverse)
        std::reverse(target.begin(), target.end());
      pairs.push_back({chosen.front(), std::move(target)});
    }
  }
  return glueFaces(k, pairs);
}
} // namespace topo
