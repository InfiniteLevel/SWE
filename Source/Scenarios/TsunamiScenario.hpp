#pragma once

#include "Scenario.hpp"
#include <string>
#include <Tools/Float2D.hpp>

namespace Scenarios {

  /**
   * General Tsunami Scenario able to read bathymetry and displacement values from a .nc file
   */
  class TsunamiScenario: public Scenario {
  public:
    TsunamiScenario(std::string filename, double simulationEndTime, BoundaryType boundaryType);
    ~TsunamiScenario() override = default;
    
    RealType getWaterHeight(RealType x, RealType y) const override;
    RealType getDisplacement(RealType x, RealType y) const;
    RealType getOriginalBathymetry(RealType x, RealType y) const;
    RealType getBathymetry(RealType x, RealType y) const override;

    double getEndSimulationTime() const override;

    BoundaryType getBoundaryType(BoundaryEdge edge) const override;
    RealType     getBoundaryPos(BoundaryEdge edge) const override;
  private:
    std::string filename_;
    double simulationEndTime_;
    BoundaryType boundaryType_;
    RealType 
  };

} // namespace Scenarios