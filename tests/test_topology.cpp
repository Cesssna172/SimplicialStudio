#include "topology.hpp"
#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <stdexcept>

int checks = 0;
void check(bool value, const std::string &message) {
  ++checks;
  if (!value)
    throw std::runtime_error(message);
}
void groups(const topo::Complex &k, const std::vector<std::string> &expected, int prime = 0,
            const topo::Complex *a = nullptr) {
  check(k.valid(), "Invalid complex " + k.name);
  auto h = topo::compute(k, prime, a);
  for (std::size_t i = 0; i < expected.size(); ++i)
    check(i < h.homology.size() && h.homology[i].str(prime) == expected[i],
          k.name + " H_" + std::to_string(i) + " expected " + expected[i] + " got " +
              (i < h.homology.size() ? h.homology[i].str(prime) : "missing"));
  long long euler = 0;
  for (std::size_t i = 0; i < h.homology.size(); ++i)
    euler += (i % 2 ? -1 : 1) * h.homology[i].freeRank;
  check(euler == h.euler, "Euler-Poincare identity");
}
void rejects(std::function<void()> action) {
  bool thrown = false;
  try {
    action();
  } catch (const std::exception &) {
    thrown = true;
  }
  check(thrown, "Expected input rejection");
}
int main() {
  try {
    using namespace topo;
    groups(preset("point"), {"Z"});
    groups(preset("interval"), {"Z", "0"});
    groups(preset("circle", 8), {"Z", "Z"});
    groups(preset("disk", 8), {"Z", "0", "0"});
    groups(preset("sphere", 0), {"Z^2"});
    groups(preset("sphere", 2), {"Z", "0", "Z"});
    groups(preset("sphere", 4), {"Z", "0", "0", "0", "Z"});
    groups(preset("torus", 5), {"Z", "Z^2", "Z"});
    auto rp = preset("rp2");
    groups(rp, {"Z", "Z/2", "0"});
    auto rh = compute(rp);
    check(rh.cohomology[1].str() == "0" && rh.cohomology[2].str() == "Z/2", "Integral UCT torsion degree");
    groups(rp, {"F_2", "F_2", "F_2"}, 2);
    groups(rp, {"F_3", "0", "0"}, 3);
    groups(preset("klein", 5), {"Z", "Z + Z/2", "0"});
    groups(preset("mobius", 8), {"Z", "Z", "0"});
    auto circle = preset("circle", 5), s2 = preset("sphere", 2), disk = preset("disk", 5);
    groups(disjointUnion(circle, s2), {"Z^2", "Z", "Z"});
    groups(wedge(circle, circle), {"Z", "Z^2"});
    groups(cone(circle), {"Z", "0", "0"});
    groups(suspension(circle), {"Z", "0", "Z"});
    groups(join(preset("sphere", 0), preset("sphere", 0)), {"Z", "Z"});
    groups(product(circle, circle), {"Z", "Z^2", "Z"});
    auto embeddedTorus = product(circle, circle);
    bool height = false;
    for (auto [v, p] : embeddedTorus.positions) {
      (void)v;
      if (std::abs(p.z) > .1)
        height = true;
    }
    check(height, "Circle product has a nondegenerate torus embedding");
    groups(product(rp, preset("circle", 3)), {"Z", "Z + Z/2", "Z/2", "0"});
    groups(connectedSum(preset("torus", 4), preset("torus", 4)), {"Z", "Z^4", "Z"});
    groups(connectedSum(preset("boundary", 3), preset("boundary", 3)), {"Z", "0", "Z"});
    groups(connectedSum(rp, rp), {"Z", "Z + Z/2", "0"});
    groups(connectedSum(circle, circle), {"Z", "Z"});
    groups(connectedSum(preset("boundary", 4), preset("boundary", 4)), {"Z", "0", "0", "Z"});
    auto a = preset("circle", 5);
    groups(disk, {"0", "0", "Z"}, 0, &a);
    groups(quotientModel(disk, a), {"Z", "0", "Z"});
    auto interval = preset("interval");
    Complex ends;
    ends.add({0});
    ends.add({1});
    groups(quotientModel(interval, ends), {"Z", "Z"});
    groups(interval, {"0", "Z"}, 0, &ends);
    groups(subdivision(rp), {"Z", "Z/2", "0"});
    auto editable = disk;
    auto log = simplify(editable);
    check(!log.empty(), "Disk collapses");
    groups(editable, {"Z"});
    check(editable.cells.size() == 1, "Disk collapses to a point");
    auto fixed = s2;
    check(simplify(fixed).empty(), "Sphere has no free faces");
    auto protectedDisk = disk;
    simplify(protectedDisk, false, &a);
    check(protectedDisk.valid(), "Protected collapse valid");
    for (const auto &f : a.cells)
      check(protectedDisk.contains(f), "Protected A survives");
    auto c = cone(rp);
    int steps = 0;
    while (true) {
      auto move = simplify(c, true);
      if (move.empty())
        break;
      check(c.valid(), "Elementary collapse closure");
      auto h = compute(c, 2);
      check(h.homology[0].freeRank == 1, "Collapse H0");
      for (std::size_t i = 1; i < h.homology.size(); ++i)
        check(h.homology[i].freeRank == 0, "Collapse preserves contractibility homology");
      if (++steps > 1000)
        throw std::runtime_error("Loop");
    }
    auto text = serialize(preset("torus", 4));
    auto imported = parse(text);
    check(imported.cells == preset("torus", 4).cells, "Serialization round trip");
    check(imported.positions.size() == 16, "Position round trip");
    groups(parse("{0,1},{1,2},{0,2}"), {"Z", "Z"});
    groups(parse("0 1\n1 2\n0 2"), {"Z", "Z"});
    groups(skeleton(s2, 1), {"Z", "Z^7"});
    auto removal = preset("simplex", 3);
    removal.eraseStar({0, 1});
    check(removal.valid() && !removal.contains({0, 1, 2}), "Deleting upward star preserves closure");
    rejects([] { parse("{0,0}"); });
    rejects([] { parse("{0,a}"); });
    rejects([] { parse("{{0,1}}"); });
    rejects([] { parse("{0,1"); });
    rejects([] { parse("0 1 junk"); });
    auto largeSimplex = preset("simplex", 15);
    check(largeSimplex.cells.size() == 65535, "Simplex face closure is not capped at 30000 cells");
    check(largeSimplex.valid(), "Large simplex keeps all faces");
    Complex manyPoints;
    for (int v = 0; v < 30001; ++v)
      manyPoints.add({v});
    check(subdivision(manyPoints).cells.size() == 30001, "Subdivision has no flag-count cap");
    check(join(manyPoints, preset("point")).cells.size() == 60003, "Join has no facet-count cap");
    check(product(manyPoints, preset("point")).cells.size() == 30001, "Product has no vertex-count cap");
    rejects([&] { compute(circle, 4); });
    rejects([&] { compute(circle, 0, &s2); });
    Complex malformed;
    malformed.cells.insert({0, 1});
    rejects([&] { compute(malformed); });
    rejects([&] { connectedSum(disk, disk); });
    rejects([&] { quotientModel(circle, Complex{}); });
    std::atomic<bool> cancel{true};
    rejects([&] { compute(s2, 0, nullptr, &cancel); });
    groups(Complex{}, {});
    // Gluing must preserve quotient cells: an interval with identified endpoints
    // is a circle, not an edge or a point.
    auto loop = glue(preset("interval"), {{0}, {1}});
    groups(loop.complex, {"Z", "Z"});
    check(loop.subdivisions > 0, "Endpoint gluing refines automatically");
    Complex twoTriangles = disjointUnion(preset("simplex", 2), preset("simplex", 2));
    groups(glue(twoTriangles, {{0, 1}, {3, 4}}).complex, {"Z", "0", "0"});
    groups(glue(twoTriangles, {{0, 1, 2}, {3, 4, 5}}).complex, {"Z", "0", "0"});
    groups(glue(preset("simplex", 2), {{0, 1}, {1, 2}}, true).complex, {"Z", "0", "0"});
    Complex threeEdges =
        disjointUnion(disjointUnion(preset("interval"), preset("interval")), preset("interval"));
    groups(glue(threeEdges, {{0}, {2}, {4}}).complex, {"Z", "0"});
    rejects([&] { glue(twoTriangles, {{0}, {3, 4}}); });
    groups(glue(preset("simplex", 2), {{0, 1}, {1, 2}}).complex, {"Z", "Z", "0"});
    rejects([] { glue(preset("interval"), {{0}}); });
    groups(glue(preset("circle", 4), {{0, 1}, {2, 3}}).complex, {"Z", "Z^2"});
    groups(glue(preset("sphere", 2), {{0}, {1}}).complex, {"Z", "Z", "Z"});
    auto identifiedTorus = glue(preset("torus", 8), {{0}, {1}});
    groups(identifiedTorus.complex, {"Z", "Z^3", "Z"});
    check(identifiedTorus.complex.cells.size() < 700,
          "Gluing uses local refinement instead of two global subdivisions");
    for (int d = 0; d <= 5; ++d) {
      auto x = preset("simplex", d);
      auto pair = disjointUnion(x, x);
      auto f = pair.facets();
      auto glued = glue(pair, f);
      check(glued.complex.dimension() == d && glued.complex.valid(), "Gluing in arbitrary dimension");
    }
    // Full link condition includes higher faces, not only common neighbors.
    check(!linkCondition(preset("boundary", 3), 0, 1), "Tetrahedron boundary cannot contract an edge");
    auto refinedSphere = subdivision(preset("sphere", 2));
    auto sphereCount = refinedSphere.cells.size();
    auto reduction = reduce(refinedSphere);
    groups(refinedSphere, {"Z", "0", "Z"});
    check(!reduction.contractions.empty() && refinedSphere.cells.size() < sphereCount,
          "Subdivided closed sphere reduces without free faces");
    auto refinedTorus = subdivision(preset("torus", 4));
    auto torusCount = refinedTorus.cells.size();
    reduce(refinedTorus);
    groups(refinedTorus, {"Z", "Z^2", "Z"});
    check(refinedTorus.cells.size() < torusCount, "Subdivided torus reduces");
    auto refinedRP = subdivision(rp);
    reduce(refinedRP);
    groups(refinedRP, {"Z", "Z/2", "0"});
    auto refinedDisk = subdivision(subdivision(preset("disk", 6)));
    reduce(refinedDisk);
    groups(refinedDisk, {"Z"});
    auto fixedReduction = preset("disk", 6);
    auto boundary = preset("circle", 6);
    reduce(fixedReduction, &boundary);
    for (const auto &s : boundary.cells)
      check(fixedReduction.contains(s), "Reduction fixes protected A pointwise");
    rejects([&] { reduce(s2, nullptr, &cancel); });
    // Compare the independent sparse and dense paths, including torsion and pairs.
    for (const auto &complex :
         std::vector<Complex>{rp, preset("klein", 5), product(rp, preset("circle", 3)), preset("sphere", 3)})
      for (int p : {0, 2, 3, 101}) {
        auto dense = compute(complex, p), sparse = compute(complex, p, nullptr, nullptr, 0);
        check(dense.boundaryRanks == sparse.boundaryRanks,
              "Sparse boundary ranks agree with dense elimination");
        for (std::size_t d = 0; d < dense.homology.size(); ++d) {
          check(dense.homology[d].str(p) == sparse.homology[d].str(p),
                "Sparse integer torsion and field homology");
          check(dense.cohomology[d].str(p) == sparse.cohomology[d].str(p),
                "Sparse cohomology torsion degree");
        }
      }
    auto sparsePair = compute(disk, 0, &a, nullptr, 0);
    check(sparsePair.homology[2].str() == "Z" && sparsePair.homology[0].str() == "0",
          "Sparse relative homology");
    auto torusSphere = product(preset("torus", 8), preset("sphere", 2));
    groups(torusSphere, {"Z", "Z^2", "Z^2", "Z^2", "Z"});
    groups(torusSphere, {"F_2", "F_2^2", "F_2^2", "F_2^2", "F_2"}, 2);
    auto triangle = splitTriangles(preset("simplex", 2));
    check(triangle.fVector() == std::vector<int>({4, 6, 3}),
          "A triangle splits into exactly three via a new center");
    for (auto edge : std::vector<Simplex>{{0, 1}, {0, 2}, {1, 2}})
      check(triangle.contains(edge), "Central split preserves boundary edges");
    groups(triangle, {"Z", "0", "0"});
    auto fan = splitTriangles(preset("disk", 12));
    check(fan.fVector() == std::vector<int>({25, 60, 36}), "Disk triangles split into triples");
    groups(fan, {"Z", "0", "0"});
    auto partial = splitTriangles(preset("disk", 12), {{0, 1, 12}});
    check(partial.inDimension(2).size() == 14 && partial.contains({0, 1}), "Split a chosen triangle only");
    for (bool reverse : {false, true}) {
      auto result = glue(preset("disk", 12), {{0, 1}, {0, 11}, {2, 3}}, reverse);
      groups(result.complex,
             reverse ? std::vector<std::string>{"Z", "Z^2", "0"} : std::vector<std::string>{"Z", "Z", "0"});
      check(result.triangleSplits >= 3, "User disk example uses central triangle splits");
      if (reverse)
        check(result.refinedDomain, "Endpoint identifications use face-wise refined gluing");
    }
    groups(glue(preset("simplex", 3), {{0, 1, 2}, {1, 2, 3}}).complex, {"Z", "Z", "0", "0"});
    groups(glue(preset("circle", 3), {{0, 1}, {0, 2}, {1, 2}}).complex, {"Z", "Z"});
    groups(glue(preset("simplex", 2), {{0, 1}, {0, 2}, {1, 2}}).complex, {"Z", "0", "0"});
    rejects([] { splitTriangles(preset("simplex", 2), {{0, 1}}); });
    // Independent pushout check for all triples of boundary edges containing 01.
    // The chosen subgraph is a forest. Its image is an interval or a loop, so
    // beta_1 = components(forest)-1 + beta_1(image); beta_2=0.
    for (int i = 1; i < 11; ++i)
      for (int j = i + 1; j < 12; ++j)
        for (bool reverse : {false, true}) {
          std::vector<Simplex> chosen = {{0, 1}, {i, (i + 1) % 12}, {j, (j + 1) % 12}};
          for (auto &edge : chosen)
            std::sort(edge.begin(), edge.end());
          std::vector<int> parent(12);
          for (int v = 0; v < 12; ++v)
            parent[v] = v;
          auto root = [&](int v) {
            while (parent[v] != v)
              v = parent[v];
            return v;
          };
          std::set<int> touched;
          for (const auto &edge : chosen)
            for (int v : edge)
              touched.insert(v);
          for (std::size_t t = 1; t < chosen.size(); ++t)
            for (int v = 0; v < 2; ++v)
              parent[root(chosen[t][reverse ? 1 - v : v])] = root(chosen[0][v]);
          int rank = static_cast<int>(touched.size()) - 4 + (root(0) == root(1) ? 1 : 0);
          groups(glue(preset("disk", 12), chosen, reverse).complex,
                 {"Z",
                  rank == 0   ? "0"
                  : rank == 1 ? "Z"
                              : "Z^" + std::to_string(rank),
                  "0"});
        }
    auto tetra = preset("simplex", 3);
    auto faces = tetra.inDimension(2);
    for (std::size_t i = 0; i < faces.size(); ++i)
      for (std::size_t j = i + 1; j < faces.size(); ++j)
        for (bool reverse : {false, true}) {
          auto quotient = glue(tetra, {faces[i], faces[j]}, reverse).complex;
          check(quotient.valid() && compute(quotient).homology[0].str() == "Z",
                "Overlapping triangular faces glue in either orientation");
        }
    auto fromDisk = [&](const std::string &word, const std::vector<std::string> &expected) {
      auto source = preset("disk", 12);
      auto pairing = polygonPairings(source, word);
      auto roundTrip = parsePairings(serializePairings(pairing));
      check(serializePairings(roundTrip) == serializePairings(pairing), "Ordered face pairing round trip");
      auto result = gluePolygon(source, word).complex;
      groups(result, expected);
      check(closedPseudomanifold(result), "Disk gluing produces a closed surface");
      // Closed vertex links, independently of homology: no pinched surfaces.
      for (int v : result.vertices()) {
        Complex link;
        for (auto s : result.cells) {
          auto it = std::find(s.begin(), s.end(), v);
          if (it != s.end() && s.size() > 1) {
            s.erase(it);
            link.add(s);
          }
        }
        check(link.dimension() == 1 && closedPseudomanifold(link), "Surface vertex link is a circle");
        check(compute(link).homology[0].str() == "Z", "Surface vertex link is connected");
      }
      return result;
    };
    fromDisk("a b -a -b", {"Z", "Z^2", "Z"});
    auto polygonRP = fromDisk("a a", {"Z", "Z/2", "0"});
    check(compute(polygonRP).cohomology[2].str() == "Z/2", "RP2 from disk integral cohomology torsion");
    fromDisk("a b -a b", {"Z", "Z + Z/2", "0"});
    fromDisk("a -a", {"Z", "0", "Z"});
    groups(gluePolygon(preset("disk", 8), "a b -a -b c d -c -d").complex, {"Z", "Z^4", "Z"});
    auto cube = preset("cube");
    groups(cube, {"Z", "0", "0", "0"});
    for (const auto &kind : {"torus3", "rp3", "solidtorus"}) {
      auto result = glueCube(cube, kind).complex;
      groups(result, std::string(kind) == "torus3" ? std::vector<std::string>{"Z", "Z^3", "Z^3", "Z"}
                     : std::string(kind) == "rp3" ? std::vector<std::string>{"Z", "Z/2", "0", "Z"}
                                                  : std::vector<std::string>{"Z", "Z", "0", "0"});
      if (std::string(kind) != "solidtorus") {
        check(closedPseudomanifold(result), "Cube gluing is a closed 3-pseudomanifold");
        for (int v : result.vertices()) {
          Complex link;
          for (auto s : result.cells) {
            auto it = std::find(s.begin(), s.end(), v);
            if (it != s.end() && s.size() > 1) {
              s.erase(it);
              link.add(s);
            }
          }
          check(closedPseudomanifold(link), "Three-manifold vertex link is a closed surface");
          auto h = compute(link);
          check(h.homology[0].str() == "Z" && h.homology[1].str() == "0" && h.homology[2].str() == "Z",
                "Three-manifold vertex link is S2");
        }
      }
    }
    // Independent pairs are not a single class of all four faces.
    groups(glueFaces(preset("disk", 4), {{{0, 1}, {3, 2}}, {{1, 2}, {0, 3}}}).complex,
           {"Z", "Z^2", "Z"});
    // All six bijections of triangular faces, including cyclic permutations.
    Simplex permutation = {1, 2, 3};
    do {
      auto result = glueFaces(tetra, {{{0, 1, 2}, permutation}}).complex;
      check(result.valid(), "Arbitrary triangular face permutation");
    } while (std::next_permutation(permutation.begin(), permutation.end()));
    rejects([] { parsePairings("{0,0} -> {1,2}"); });
    rejects([] { parsePairings("{0,1} -> {2}"); });
    rejects([] { parsePairings("{0,a} -> {1,2}"); });
    rejects([] { parsePairings("{0} -> {1} -> {2}"); });
    rejects([&] { glueFaces(cube, {{{0, 1}, {6, 8, 9}}}); });
    rejects([&] { polygonPairings(s2, "a a"); });
    rejects([&] { polygonPairings(preset("disk", 5), "a a"); });
    rejects([&] { polygonPairings(preset("disk", 12), "a b"); });
    std::cout
        << "Passed " << checks
        << " checks (integer torsion, fields, pairs, products, sums, quotients, collapses and validation).\n";
    return 0;
  } catch (const std::exception &e) {
    std::cerr << "FAILED after " << checks << " checks: " << e.what() << "\n";
    return 1;
  }
}
