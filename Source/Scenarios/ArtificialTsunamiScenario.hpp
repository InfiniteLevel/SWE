#pragma once

#include "Scenario.hpp"

namespace Scenarios {

  /**
   * Scenario "Artificial Tsunami":
   * Tsunami in a pool
   */
  class ArtificialTsunamiScenario: public Scenario {
  public:
    ~ArtificialTsunamiScenario() override = default;

    RealType getWaterHeight(RealType x, RealType y) const override;
    RealType getDisplacement(RealType x, RealType y) const;
    RealType getOriginalBathymetry(RealType x, RealType y) const;
    RealType getBathymetry(RealType x, RealType y) const override;

    double getEndSimulationTime() const override;

    BoundaryType getBoundaryType(BoundaryEdge edge) const override;
    RealType     getBoundaryPos(BoundaryEdge edge) const override;
  };

} // namespace Scenarios