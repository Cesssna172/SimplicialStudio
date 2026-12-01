#include "topology.hpp"
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>

std::string read(const std::string &path) {
  std::ifstream file(path, std::ios::binary);
  if (!file)
    throw std::runtime_error("Cannot open: " + path);
  std::ostringstream s;
  s << file.rdbuf();
  return s.str();
}
int main(int argc, char **argv) {
  try {
    std::string space = "torus", input, relative, operation, other = "circle", selection, output, otherInput,
                pairingFile, word, cubeScheme;
    int parameter = 6, otherParameter = 8, prime = 0;
    bool json = false, reverse = false;
    for (int i = 1; i < argc; ++i) {
      std::string arg = argv[i];
      auto value = [&]() {
        if (i + 1 >= argc)
          throw std::runtime_error("Missing value for " + arg);
        return std::string(argv[++i]);
      };
      if (arg == "--space")
        space = value();
      else if (arg == "--parameter")
        parameter = std::stoi(value());
      else if (arg == "--input")
        input = value();
      else if (arg == "--relative")
        relative = value();
      else if (arg == "--pairings")
        pairingFile = value();
      else if (arg == "--word")
        word = value();
      else if (arg == "--cube-scheme")
        cubeScheme = value();
      else if (arg == "--coeff") {
        auto v = value();
        prime = v == "Z" ? 0 : std::stoi(v);
      } else if (arg == "--op")
        operation = value();
      else if (arg == "--with")
        other = value();
      else if (arg == "--with-input")
        otherInput = value();
      else if (arg == "--reverse")
        reverse = true;
      else if (arg == "--other-parameter")
        otherParameter = std::stoi(value());
      else if (arg == "--select")
        selection = value();
      else if (arg == "--output")
        output = value();
      else if (arg == "--json")
        json = true;
      else if (arg == "--help") {
        std::cout << "SimplicialStudio CLI\n"
                     "--space point|interval|circle|disk|cube|simplex|boundary|sphere|torus|rp2|mobius|klein\n"
                     "--parameter N --coeff Z|PRIME --input FILE --relative FILE --json\n"
                     "--op "
                     "cone|suspension|subdivision|triangles3|simplify|collapse|skeleton|product|join|wedge|"
                     "union|sum|"
                     "quotient|glue|polygon|cube-glue|pairings\n"
                     "--pairings FILE (ordered source -> target faces, one pair per line)\n"
                     "--word 'a b -a -b' --cube-scheme torus3|rp3|solidtorus\n"
                     "--with SPACE --with-input FILE --other-parameter N --select '{0,1},{1,2}' --reverse "
                     "--output FILE\n"
                     "For skeleton, --other-parameter is the skeleton dimension.\n"
                     "For quotient, --select generates A; output is a mapping cone model of K/A.\n";
        return 0;
      } else
        throw std::runtime_error("Unknown option: " + arg);
    }
    auto k = input.empty() ? topo::preset(space, parameter) : topo::parse(read(input));
    topo::Complex a;
    if (!selection.empty()) {
      auto specified = topo::parse(selection);
      std::vector<topo::Simplex> s(specified.cells.begin(), specified.cells.end());
      a = topo::selectedSubcomplex(k, s);
    }
    if (operation == "cone")
      k = topo::cone(k);
    else if (operation == "suspension")
      k = topo::suspension(k);
    else if (operation == "subdivision")
      k = topo::subdivision(k);
    else if (operation == "triangles3")
      k = topo::splitTriangles(k, a.facets());
    else if (operation == "simplify")
      topo::reduce(k);
    else if (operation == "collapse")
      topo::simplify(k);
    else if (operation == "glue")
      k = topo::glue(k, a.facets(), reverse).complex;
    else if (operation == "pairings")
      k = topo::glueFaces(k, topo::parsePairings(read(pairingFile))).complex;
    else if (operation == "polygon")
      k = topo::gluePolygon(k, word).complex;
    else if (operation == "cube-glue")
      k = topo::glueCube(k, cubeScheme).complex;
    else if (operation == "skeleton")
      k = topo::skeleton(k, otherParameter);
    else if (operation == "quotient")
      k = topo::quotientModel(k, a);
    else if (!operation.empty()) {
      auto b = otherInput.empty() ? topo::preset(other, otherParameter) : topo::parse(read(otherInput));
      if (operation == "product")
        k = topo::product(k, b);
      else if (operation == "join")
        k = topo::join(k, b);
      else if (operation == "wedge")
        k = topo::wedge(k, b);
      else if (operation == "union")
        k = topo::disjointUnion(k, b);
      else if (operation == "sum")
        k = topo::connectedSum(k, b);
      else
        throw std::runtime_error("Unknown operation: " + operation);
    }
    if (!relative.empty())
      a = topo::parse(read(relative));
    auto h = topo::compute(k, prime, relative.empty() ? nullptr : &a);
    if (!output.empty()) {
      std::ofstream f(output);
      if (!f)
        throw std::runtime_error("Cannot write output");
      f << topo::serialize(k);
    }
    if (json) {
      std::cout << "{\"dimension\":" << k.dimension() << ",\"simplices\":" << k.cells.size()
                << ",\"prime\":" << prime << ",\"relative\":" << (h.relative ? "true" : "false")
                << ",\"euler\":" << h.euler << ",\"groups\":[";
      for (std::size_t d = 0; d < h.homology.size(); ++d) {
        if (d)
          std::cout << ",";
        std::cout << "{\"degree\":" << d << ",\"betti\":" << h.homology[d].freeRank << ",\"homology\":\""
                  << h.homology[d].str(prime) << "\",\"cohomology\":\"" << h.cohomology[d].str(prime)
                  << "\"}";
      }
      std::cout << "]}\n";
    } else {
      std::cout << "dim K = " << k.dimension() << ", simplices = " << k.cells.size() << ", chi = " << h.euler
                << "\n";
      std::cout << (h.relative ? "Relative groups of (K,A)" : "Absolute groups") << " over "
                << (prime ? "F_" + std::to_string(prime) : "Z") << "\n";
      for (std::size_t d = 0; d < h.homology.size(); ++d)
        std::cout << "H_" << d << " = " << h.homology[d].str(prime) << "; H^" << d << " = "
                  << h.cohomology[d].str(prime) << "\n";
      std::cout << "All higher groups are zero. Computation: " << h.milliseconds << " ms\n";
    }
    return 0;
  } catch (const std::exception &e) {
    std::cerr << "Error: " << e.what() << "\n";
    return 1;
  }
}
