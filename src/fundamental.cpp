#include "topology.hpp"
#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>

namespace topo {
namespace {
constexpr double pi = 3.14159265358979323846;
void need(bool condition, const char *message) {
  if (!condition)
    throw std::runtime_error(message);
}
Simplex orderedFace(std::string text) {
  for (char &c : text)
    if (c == '{' || c == '}' || c == '(' || c == ')' || c == '[' || c == ']' || c == ',')
      c = ' ';
  std::istringstream in(text);
  Simplex face;
  long long v;
  while (in >> v) {
    need(v >= 0 && v <= 1000000000, "Vertex labels must be between 0 and 1000000000");
    need(std::find(face.begin(), face.end(), v) == face.end(), "Repeated vertex in a paired face");
    face.push_back(static_cast<int>(v));
  }
  need(in.eof() && !face.empty(), "Use ordered vertex lists, e.g. {0,1,2} -> {5,4,3}");
  return face;
}
std::vector<std::string> tokens(const std::string &word) {
  std::istringstream in(word);
  std::vector<std::string> out;
  std::map<std::string, int> counts;
  std::string token;
  while (in >> token) {
    auto label = token.front() == '-' || token.front() == '+' ? token.substr(1) : token;
    need(!label.empty(), "A side label cannot be empty");
    ++counts[label];
    out.push_back(token);
  }
  need(!out.empty(), "Enter the boundary word");
  for (const auto &[label, count] : counts) {
    (void)label;
    need(count == 2, "Every side label must occur exactly twice in the boundary word");
  }
  return out;
}
std::vector<int> diskBoundary(const Complex &k) {
  need(k.valid() && k.dimension() == 2, "A polygon scheme requires a triangulated disk");
  std::map<Simplex, int, SimplexLess> incidence;
  std::map<int, std::map<int, std::vector<int>>> links;
  for (const auto &f : k.facets()) {
    need(f.size() == 3, "A disk must be a pure two-dimensional complex");
    for (int i = 0; i < 3; ++i) {
      int u = f[(i + 1) % 3], v = f[(i + 2) % 3];
      Simplex edge = {u, v};
      std::sort(edge.begin(), edge.end());
      need(++incidence[edge] <= 2, "Nonmanifold edge in the proposed disk");
      links[f[i]][u].push_back(v);
      links[f[i]][v].push_back(u);
    }
  }
  // A connected compact triangulated 2-manifold with one boundary and chi=1 is a disk.
  for (const auto &[vertex, graph] : links) {
    (void)vertex;
    int ends = 0;
    std::set<int> reached;
    std::vector<int> todo = {graph.begin()->first};
    while (!todo.empty()) {
      int v = todo.back();
      todo.pop_back();
      if (!reached.insert(v).second)
        continue;
      for (int w : graph.at(v))
        todo.push_back(w);
    }
    for (const auto &[v, adjacent] : graph) {
      (void)v;
      need(adjacent.size() == 1 || adjacent.size() == 2, "A disk vertex link must be an interval or circle");
      ends += adjacent.size() == 1;
    }
    need(reached.size() == graph.size() && (ends == 0 || ends == 2), "Disconnected disk vertex link");
  }
  std::map<int, std::vector<int>> graph, all;
  for (const auto &[e, count] : incidence) {
    all[e[0]].push_back(e[1]);
    all[e[1]].push_back(e[0]);
    if (count == 1) {
      graph[e[0]].push_back(e[1]);
      graph[e[1]].push_back(e[0]);
    }
  }
  need(!graph.empty(), "The selected space has no disk boundary");
  for (const auto &[v, adjacent] : graph) {
    (void)v;
    need(adjacent.size() == 2, "The disk boundary must be a cycle");
  }
  std::set<int> reached;
  std::vector<int> todo = {all.begin()->first};
  while (!todo.empty()) {
    int v = todo.back();
    todo.pop_back();
    if (reached.insert(v).second)
      for (int w : all.at(v))
        todo.push_back(w);
  }
  auto f = k.fVector();
  need(reached.size() == all.size() && f[0] - f[1] + f[2] == 1, "The selected surface is not a disk");
  std::vector<int> cycle;
  int first = graph.begin()->first, previous = -1, v = first;
  do {
    cycle.push_back(v);
    const auto &adjacent = graph.at(v);
    int next = adjacent[0] == previous ? adjacent[1] : adjacent[0];
    previous = v;
    v = next;
  } while (v != first && cycle.size() <= graph.size());
  need(v == first && cycle.size() == graph.size(), "The disk must have exactly one boundary component");
  return cycle;
}
} // namespace
std::vector<FacePairing> parsePairings(const std::string &text) {
  std::istringstream in(text);
  std::vector<FacePairing> out;
  std::string line;
  std::size_t number = 0;
  while (std::getline(in, line)) {
    ++number;
    auto hash = line.find('#');
    if (hash != std::string::npos)
      line.resize(hash);
    if (line.find_first_not_of(" \t\r") == std::string::npos)
      continue;
    try {
      auto arrow = line.find("->");
      need(arrow != std::string::npos && line.find("->", arrow + 2) == std::string::npos,
           "Use one source -> target pair per line");
      FacePairing pair{orderedFace(line.substr(0, arrow)), orderedFace(line.substr(arrow + 2))};
      need(pair.source.size() == pair.target.size(), "The two faces in a pair must have equal dimension");
      out.push_back(std::move(pair));
    } catch (const std::exception &e) {
      throw std::runtime_error("Pairing line " + std::to_string(number) + ": " + e.what());
    }
  }
  need(!out.empty(), "Enter at least one pair of faces");
  return out;
}
std::string serializePairings(const std::vector<FacePairing> &pairs) {
  std::ostringstream out;
  for (const auto &pair : pairs)
    out << simplexText(pair.source) << " -> " << simplexText(pair.target) << '\n';
  return out.str();
}
std::vector<FacePairing> polygonPairings(const Complex &disk, const std::string &word) {
  auto sides = tokens(word);
  auto boundary = diskBoundary(disk);
  need(boundary.size() % sides.size() == 0,
       "Boundary edge count must be divisible by the number of word sides; use disk 12 for torus/RP2/Klein");
  std::map<std::string, std::vector<int>> first;
  std::vector<FacePairing> pairs;
  std::size_t length = boundary.size() / sides.size();
  for (std::size_t i = 0; i < sides.size(); ++i) {
    auto label = sides[i];
    bool reverse = label.front() == '-';
    if (reverse || label.front() == '+')
      label.erase(label.begin());
    std::vector<int> path;
    for (std::size_t j = 0; j <= length; ++j)
      path.push_back(boundary[(i * length + j) % boundary.size()]);
    if (reverse)
      std::reverse(path.begin(), path.end());
    auto [it, inserted] = first.emplace(label, path);
    if (!inserted)
      for (std::size_t j = 0; j < length; ++j)
        pairs.push_back({{it->second[j], it->second[j + 1]}, {path[j], path[j + 1]}});
  }
  return pairs;
}
Gluing gluePolygon(const Complex &disk, const std::string &word) {
  auto pairs = polygonPairings(disk, word);
  auto sides = tokens(word);
  auto boundary = diskBoundary(disk);
  Complex parameterized = disk;
  parameterized.positions.clear();
  const bool square = sides.size() == 4;
  for (std::size_t i = 0; i < boundary.size(); ++i) {
    double t = static_cast<double>(i) / boundary.size();
    Vec3 p{std::cos(2 * pi * t), std::sin(2 * pi * t), 0};
    if (square) {
      double q = 4 * t;
      if (q < 1)
        p = {q, 0, 0};
      else if (q < 2)
        p = {1, q - 1, 0};
      else if (q < 3)
        p = {3 - q, 1, 0};
      else
        p = {0, 4 - q, 0};
    }
    parameterized.positions[boundary[i]] = p;
  }
  std::map<int, std::vector<int>> adjacent;
  for (const auto &e : disk.inDimension(1)) {
    adjacent[e[0]].push_back(e[1]);
    adjacent[e[1]].push_back(e[0]);
  }
  auto fixed = parameterized.positions;
  for (int v : disk.vertices())
    if (!fixed.count(v))
      parameterized.positions[v] = square ? Vec3{.5, .5, 0} : Vec3{};
  // Harmonic coordinates are only a display parameterization. All topology above
  // and below is computed from cells, independent of convergence or geometry.
  for (int iteration = 0; iteration < 4000; ++iteration) {
    double change = 0;
    for (const auto &[v, neighbors] : adjacent)
      if (!fixed.count(v)) {
        Vec3 p;
        for (int w : neighbors) {
          p.x += parameterized.positions[w].x / neighbors.size();
          p.y += parameterized.positions[w].y / neighbors.size();
        }
        auto &old = parameterized.positions[v];
        change = std::max(change, std::hypot(old.x - p.x, old.y - p.y));
        old = p;
      }
    if (change < 1e-10)
      break;
  }
  bool torus = sides == std::vector<std::string>{"a", "b", "-a", "-b"};
  bool klein = sides == std::vector<std::string>{"a", "b", "-a", "b"};
  bool rp = sides == std::vector<std::string>{"a", "a"};
  std::size_t displayRefinements = 0;
  if (torus || klein || rp)
    for (int pass = 0; pass < 2; ++pass) {
      double longest = 0;
      for (const auto &edge : parameterized.inDimension(1)) {
        auto a = parameterized.positions.at(edge[0]), b = parameterized.positions.at(edge[1]);
        longest = std::max(longest, std::hypot(a.x - b.x, a.y - b.y));
      }
      if (longest < .22)
        break;
      // Transport each edge correspondence along the same subdivision. Merely
      // subdividing the quotient's averaged coordinates would destroy the seams.
      std::map<Simplex, int, SimplexLess> label;
      int next = 0;
      for (const auto &s : parameterized.cells)
        label[s] = next++;
      std::vector<FacePairing> refined;
      for (const auto &pair : pairs) {
        auto a = pair.source, b = pair.target;
        std::sort(a.begin(), a.end());
        std::sort(b.begin(), b.end());
        int u = label.at(a), v = label.at(b);
        for (int i = 0; i < 2; ++i)
          refined.push_back({{label.at({pair.source[i]}), u}, {label.at({pair.target[i]}), v}});
      }
      parameterized = subdivision(parameterized);
      pairs = std::move(refined);
      ++displayRefinements;
    }
  auto result = glueFaces(parameterized, pairs);
  result.subdivisions += displayRefinements;
  for (const auto &[v, p] : result.sourcePositions) {
    double u = 2 * pi * p.x, t = 2 * pi * p.y;
    if (torus)
      result.complex.positions[v] = {(1.45 + .53 * std::cos(t)) * std::cos(u),
                                     (1.45 + .53 * std::cos(t)) * std::sin(u), .53 * std::sin(t)};
    else if (klein)
      result.complex.positions[v] = {
          (1.25 + .4 * std::cos(u / 2) * std::sin(t) - .4 * std::sin(u / 2) * std::sin(2 * t)) * std::cos(u),
          (1.25 + .4 * std::cos(u / 2) * std::sin(t) - .4 * std::sin(u / 2) * std::sin(2 * t)) * std::sin(u),
          .4 * std::sin(u / 2) * std::sin(t) + .4 * std::cos(u / 2) * std::sin(2 * t)};
    else if (rp) {
      double angle = std::atan2(p.y, p.x), step = 2 * pi / boundary.size();
      double sectorCenter = (std::floor(angle / step) + .5) * step;
      // The boundary is a regular polygon, not the unit circle. Normalize by
      // its radial boundary so every subdivided boundary point has z=0.
      double r = std::min(1., std::hypot(p.x, p.y) * std::cos(angle - sectorCenter) /
                                 std::cos(pi / boundary.size()));
      double x = std::sin(pi * r / 2) * std::cos(angle), y = std::sin(pi * r / 2) * std::sin(angle),
             z = std::cos(pi * r / 2);
      result.complex.positions[v] = {2 * x * y, 2 * y * z, 2 * x * z + x * x - y * y};
    }
  }
  result.complex.name = "Polygon quotient: " + word;
  return result;
}
std::vector<FacePairing> cubePairings(const Complex &cube, const std::string &kind) {
  need(cube.cells == preset("cube").cells, "Use the cube fundamental domain (vertices 0..8)");
  need(kind == "torus3" || kind == "rp3" || kind == "solidtorus", "Unknown cube gluing scheme");
  std::vector<FacePairing> pairs;
  for (int axis = 0; axis < (kind == "solidtorus" ? 1 : 3); ++axis) {
    int u = 1 << ((axis + 1) % 3), v = 1 << ((axis + 2) % 3);
    for (Simplex source : std::vector<Simplex>{{0, u, u | v}, {0, v, u | v}}) {
      Simplex target;
      for (int w : source)
        target.push_back(kind == "rp3" ? (7 ^ w) : (w | (1 << axis)));
      pairs.push_back({std::move(source), std::move(target)});
    }
  }
  return pairs;
}
Gluing glueCube(const Complex &cube, const std::string &kind) {
  auto parameterized = cube;
  // Use combinatorial coordinates even if the user moved the displayed vertices.
  parameterized.positions = preset("cube").positions;
  auto result = glueFaces(parameterized, cubePairings(cube, kind));
  for (const auto &[v, p] : result.sourcePositions) {
    double x = p.x / 1.4, y = p.y / 1.4, z = p.z / 1.4;
    if (kind == "solidtorus") {
      double angle = pi * (x + 1);
      result.complex.positions[v] = {(1.4 + .45 * y) * std::cos(angle),
                                     (1.4 + .45 * y) * std::sin(angle), .45 * z};
    } else if (kind == "torus3") {
      double u = pi * (x + 1), t = pi * (y + 1), w = pi * (z + 1);
      result.complex.positions[v] = {std::cos(u) + .4 * std::cos(t),
                                     std::sin(u) + .4 * std::cos(w), std::sin(t) + .4 * std::sin(w)};
    } else {
      double r = std::max({std::abs(x), std::abs(y), std::abs(z)}), length = std::sqrt(x*x+y*y+z*z);
      double scale = length > 1e-12 ? std::sin(pi * r / 2) / length : 0;
      x *= scale;
      y *= scale;
      z *= scale;
      double w = std::cos(pi * r / 2);
      result.complex.positions[v] = {2 * (x*y+z*w), 2 * (x*z+y*w), 2 * (x*w+y*z)};
    }
  }
  result.complex.name = "Cube quotient: " + kind;
  return result;
}
} // namespace topo
