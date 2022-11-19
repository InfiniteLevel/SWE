#include "Blocks/WavePropagationBlock1D.hpp"
#include "Blocks/DimensionalSplittingBlock.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

RealType tolerance = 0.00000001;

TEST_CASE("2D Solver with 1 row acts like 1D solver") {
  RealType a = GENERATE(1, 2);
  RealType b = GENERATE(2, 3, 4);
  RealType c = GENERATE(5,1,6,7);
  RealType d = GENERATE(1,2,3,4);

  auto* h(new RealType[6]);
  h[0] = a;
  h[1] = a;
  h[2] = b;
  h[3] = c;
  h[4] = d;
  h[5] = d;

  auto* hu(new RealType[4]);
  hu[0] = c;
  hu[1] = c;
  hu[2] = -d;
  hu[3] = a;
  hu[4] = -b;
  hu[5] = -b;


  Blocks::DimensionalSplitting dimSplit{4, 1, 1, 1};
  for (int row=0; row<3; row++) {
    dimSplit.setWaterHeightRow(h, row);
    dimSplit.setMomentumRow(hu, new RealType[6]{0.0}, row);
    dimSplit.setBathymetryRow(new RealType[6]{0.0}, row);
  }
  dimSplit.computeNumericalFluxes();
  dimSplit.updateUnknowns(dimSplit.getMaxTimeStep());


  Blocks::WavePropagationBlock1D block1D{h, hu, 4, 1};
  block1D.setOutflowBoundaryConditions();
  block1D.computeNumericalFluxes();
  block1D.updateUnknowns(dimSplit.getMaxTimeStep());

  for (int i=1;i<5;i++) {
    RealType h_1D = h[i];
    RealType h_2D = dimSplit.getWaterHeight()[i][1];

    REQUIRE_THAT(h_1D, Catch::Matchers::WithinAbs(h_2D, tolerance));
  }
  delete[] h;
  delete[] hu;
}
