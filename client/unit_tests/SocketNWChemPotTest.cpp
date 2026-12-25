#include "catch2/catch_amalgamated.hpp"
#include "eon/MatrixHelpers.hpp"
#include "eon/Matter.h"
#include "eonc_test_aliases.hpp"
#include <memory>
#include <string>

using namespace std::placeholders;
using namespace Catch::Matchers;

namespace tests {

class SocketNWChemPotTest {
public:
  SocketNWChemPotTest()
      : params{},
        matter{nullptr},
        pot_socket{nullptr},
        threshold{1e-5} {
    ParametersLoadAccess::potential_options(params).potential =
        PotType::SocketNWChem;
    ParametersLoadAccess::socket_nwchem_options(params).unix_socket_mode = true;
    ParametersLoadAccess::socket_nwchem_options(params).unix_socket_path =
        "eon_nwchem";

    pot_socket = eonc::helpers::sharePotential(eonc::helpers::makePotential(
        params.potential_options().potential, params));
    matter = std::make_shared<Matter>(pot_socket, params);

    const std::string confile("pos.con");
    const bool file_read_ok = eonc::io::io_ok(matter->con2matter(confile));
    REQUIRE(file_read_ok);
    REQUIRE(matter->numberOfAtoms() == 9);
  }

  ~SocketNWChemPotTest() = default;

protected:
  Parameters params;
  std::shared_ptr<Matter> matter;
  std::shared_ptr<Potential> pot_socket;
  double threshold;
};

TEST_CASE_METHOD(SocketNWChemPotTest, "SocketNWChemPot against reference data",
                 "[PotTest][SocketNWChem]") {
  // From NWChem 7.2.3 run by itself on this geometry: the SCF energy in
  // Hartree, and the unrounded gradient of its run-time database converted
  // with the CODATA 2018 factors of SocketNWChemPot. ASE converts with CODATA
  // 2014, which is 5.8e-5 eV off here, and the gradient that NWChem prints has
  // six decimals, which is coarser than the threshold.
  const double expected_energy = -260.148151424 * 27.211386245988;
  AtomMatrix expected_forces(9, 3);
  expected_forces << -3.352826613, 2.628248765, -0.001695580, 1.023351909,
      0.720467830, -0.000062304, 1.497568806, -3.495632382, 0.001234944,
      -0.980349379, -0.112858275, 0.001145322, 1.120262497, -0.464042033,
      -0.001219418, 0.630050718, -0.098896360, -0.548170046, 0.629762397,
      -0.098154905, 0.547353744, -0.284124394, 0.460063668, -0.510669548,
      -0.283695942, 0.460803692, 0.512082885;

  double calculated_energy = 0.0;
  AtomMatrix calculated_forces = MatrixXd::Zero(matter->numberOfAtoms(), 3);

  pot_socket->force(matter->numberOfAtoms(), matter->getPositions().data(),
                    matter->getAtomicNrs().data(), calculated_forces.data(),
                    &calculated_energy, nullptr, matter->getCell().data());

  REQUIRE_THAT(calculated_energy, WithinAbs(expected_energy, threshold));

  auto matEq =
      std::bind(eonc::helpers::eigenEquality<AtomMatrix>, _1, _2, threshold);
  REQUIRE(matEq(calculated_forces, expected_forces));
}

} // namespace tests
