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
    
    /**
     * @brief Get the water height
     * 
     * @param x x-Coordinate 
     * @param y y-Coordinate
     * @return RealType water height
     */
    RealType getWaterHeight(RealType x, RealType y) const override;

    /**
     * @brief Get the displacement
     * 
     * @param x x-Coordinate
     * @param y y-Coordinate
     * @return RealType displacement
     */
    RealType getDisplacement(RealType x, RealType y) const;

    /**
     * @brief Get the original bathymetry
     * 
     * @param x x-Coordinate
     * @param y y-Coordinate
     * @return RealType bathymetry before displacement of earthquake
     */
    RealType getOriginalBathymetry(RealType x, RealType y) const;

    /**
     * @brief Get the bathymetry after earthquake
     * 
     * @param x x-Coordinate
     * @param y y-Coordinate
     * @return RealType new bathymetry with displacement already taken into account
     */
    RealType getBathymetry(RealType x, RealType y) const override;

    /**
     * @brief Get the end simulation-time
     * 
     * @return double end simulation-time
     */
    double getEndSimulationTime() const override;

    /**
     * @brief Get the boundary type
     * 
     * @param edge 
     * @return BoundaryType according boundary type
     */
    BoundaryType getBoundaryType(BoundaryEdge edge) const override;

    /**
     * @brief Get the boundary pos
     * 
     * @param edge 
     * @return RealType coordinate (for a left/right edge) or ordinate (for a top/bottom edge) of the edge
     */
    RealType getBoundaryPos(BoundaryEdge edge) const override;
  };

} // namespace Scenarios