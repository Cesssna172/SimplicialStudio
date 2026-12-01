#pragma once
#include <atomic>
#include <cstddef>
#include <map>
#include <set>
#include <string>
#include <vector>

namespace topo {
using Simplex = std::vector<int>;
struct SimplexLess {
  bool operator()(const Simplex &a, const Simplex &b) const {
    return a.size() == b.size() ? a < b : a.size() < b.size();
  }
};
struct Vec3 {
  double x = 0, y = 0, z = 0;
};
// Storage crossover, not a limit: larger matrices use sparse reduction.
constexpr std::size_t denseMatrixThreshold = 1500000;
struct Complex {
  std::set<Simplex, SimplexLess> cells;
  std::map<int, Vec3> positions;
  std::string name = "Complex";
  void add(Simplex simplex);
  int dimension() const;
  std::vector<Simplex> facets() const;
  std::vector<Simplex> inDimension(int d) const;
  std::vector<int> vertices() const;
  std::vector<int> fVector() const;
  bool contains(const Simplex &s) const;
  void eraseStar(const Simplex &s);
  bool valid() const;
};
struct Group {
  int freeRank = 0;
  std::vector<std::string> torsion;
  std::string str(int prime = 0) const;
};
struct Homology {
  std::vector<Group> homology, cohomology;
  std::vector<int> boundaryRanks, chainRanks;
  long long euler = 0;
  int prime = 0;
  bool relative = false;
  double milliseconds = 0;
};
// prime=0 means Z. Other coefficients must be a prime <= 65521.
Homology compute(const Complex &k, int prime = 0, const Complex *relative = nullptr,
                 const std::atomic<bool> *cancel = nullptr,
                 std::size_t denseEntryThreshold = denseMatrixThreshold);
bool isPrime(int p);
bool subset(const Simplex &a, const Simplex &b);
std::string simplexText(const Simplex &s);
std::string boundaryText(const Simplex &s);
Complex parse(const std::string &text);
std::string serialize(const Complex &k);
Complex preset(const std::string &kind, int parameter = 2);
Complex disjointUnion(const Complex &a, const Complex &b);
Complex wedge(const Complex &a, const Complex &b, int anchorA = -1, int anchorB = -1);
Complex join(const Complex &a, const Complex &b);
Complex cone(const Complex &a);
Complex suspension(const Complex &a);
Complex product(const Complex &a, const Complex &b);
Complex connectedSum(const Complex &a, const Complex &b, Simplex facetA = {}, Simplex facetB = {});
// Mapping cone of A -> K, homotopy equivalent to |K|/|A| for nonempty A.
Complex quotientModel(const Complex &k, const Complex &a);
Complex subdivision(const Complex &k);
Complex skeleton(const Complex &k, int dimension);
Complex selectedSubcomplex(const Complex &k, const std::vector<Simplex> &selection);
struct Collapse {
  Simplex face, coface;
};
std::vector<Collapse> simplify(Complex &k, bool oneStep = false, const Complex *protect = nullptr,
                               const std::atomic<bool> *cancel = nullptr);
struct EdgeContraction {
  int kept, removed;
};
struct Reduction {
  std::vector<Collapse> collapses;
  std::vector<EdgeContraction> contractions;
};
// Full link condition, including the empty simplex. Never contract a protected vertex.
bool linkCondition(const Complex &k, int u, int v);
Reduction reduce(Complex &k, const Complex *protect = nullptr, const std::atomic<bool> *cancel = nullptr);
struct Gluing {
  Complex complex;
  std::size_t subdivisions = 0;
};
// All chosen simplices have the same dimension. Correspondence is by sorted vertex
// order (reversed for targets when reverse=true). Incompatible overlaps are rejected.
// Automatically refines when direct identification would lose quotient cells.
Gluing glue(const Complex &k, const std::vector<Simplex> &chosen, bool reverse = false);
bool closedPseudomanifold(const Complex &k);
} // namespace topo
