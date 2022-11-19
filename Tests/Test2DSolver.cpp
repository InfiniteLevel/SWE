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

  RealType h[6] = {a, a, b, c, d, d};
  RealType hu[6] = {c, c, -d, a, -b, -b};


  Blocks::DimensionalSplitting dimSplit{4, 1, 1, 1};
  for (int row=0; row<3; row++) {
    dimSplit.setWaterHeightRow(h, row);
    dimSplit.setMomentumRow(hu, new RealType[6]{0.0}, row);
    dimSplit.setBathymetryRow(new RealType[6]{0.0}, row);
  }
  dimSplit.computeNumericalFluxes();
  dimSplit.updateUnknowns(dimSplit.getMaxTimeStep());


  Blocks::WavePropagationBlock1D block1D{h, hu, 4, 1};
  block1D.computeNumericalFluxes();
  block1D.updateUnknowns(dimSplit.getMaxTimeStep());

  for (int i=1;i<5;i++) {
    RealType h_1D = h[i];
    RealType h_2D = dimSplit.getWaterHeight()[i][1];

    REQUIRE_THAT(h_1D, Catch::Matchers::WithinAbs(h_2D, tolerance));

    RealType hu_1D = hu[i];
    RealType hu_2D = dimSplit.getDischargeHu()[i][1];

    REQUIRE_THAT(hu_1D, Catch::Matchers::WithinAbs(hu_2D, tolerance));
  }
}

TEST_CASE("2D Solver with 1 column acts like 1D solver") {
  RealType a = GENERATE(1, 2);
  RealType b = GENERATE(2, 3, 4);
  RealType c = GENERATE(5,1,6,7);
  RealType d = GENERATE(1,2,3,4);

  RealType h[6] = {a, a, b, c, d, d};
  RealType hu[6] = {c, c, -d, a, -b, -b};


  Blocks::DimensionalSplitting dimSplit{1, 4, 1, 1};
  for (int i=0; i<6; i++) {
    dimSplit.setWaterHeightRow(new RealType[3]{h[i], h[i], h[i]}, i);
    dimSplit.setMomentumRow(new RealType[3]{0.0}, new RealType[3]{hu[i], hu[i], hu[i]}, i);
    dimSplit.setBathymetryRow(new RealType[3]{0.0}, i);
  }
  dimSplit.computeNumericalFluxes();
  dimSplit.updateUnknowns(dimSplit.getMaxTimeStep());


  Blocks::WavePropagationBlock1D block1D{h, hu, 4, 1};
  block1D.computeNumericalFluxes();
  block1D.updateUnknowns(dimSplit.getMaxTimeStep());

  for (int i=1;i<5;i++) {
    RealType h_1D = h[i];
    RealType h_2D = dimSplit.getWaterHeight()[1][i];

    REQUIRE_THAT(h_1D, Catch::Matchers::WithinAbs(h_2D, tolerance));

    RealType hu_1D = hu[i];
    RealType hu_2D = dimSplit.getDischargeHv()[1][i];

    REQUIRE_THAT(hu_1D, Catch::Matchers::WithinAbs(hu_2D, tolerance));
  }
}
