#pragma once

#include "Scenario.hpp"
#include <string>
#include <Tools/Float2D.hpp>
#include <netcdf>
#include <iostream>
#include <Tools/netCDFIO.hpp>

namespace Scenarios {

  /**
   * General Tsunami Scenario able to read bathymetry and displacement values from a .nc file
   */
  class TsunamiScenario: public Scenario {
  public:
    TsunamiScenario(std::string &filename, std::string &filenameDisplacement, double simulationEndTime, BoundaryType boundaryTypeLeft, BoundaryType boundaryTypeTop, BoundaryType boundaryTypeRight, BoundaryType boundaryTypeBottom);
    ~TsunamiScenario() override = default;
    
    /**
     * @brief Get the water height
     * 
     * @param x x-Coordinate 
     * @param y y-Coordinate
     * @return RealType water height
     */
    RealType getWaterHeight(RealType x, RealType y) const override;

    /**
     * @brief Get the Displacement object
     * 
     * @param x x-Coordinate
     * @param y y-Coordinate
     * @return RealType displacement
     */
    RealType getDisplacement(RealType x, RealType y) const;

    /**
     * @brief Get the Original Bathymetry object
     * 
     * @param x x-Coordinate
     * @param y y-Coordinate
     * @return RealType bathymetry before displacement of earthquake
     */
    RealType getOriginalBathymetry(RealType x, RealType y) const;

    /**
     * @brief Get the Bathymetry object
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
     * @brief Get the Boundary Type object
     * 
     * @param edge 
     * @return BoundaryType according boundary type
     */
    BoundaryType getBoundaryType(BoundaryEdge edge) const override;

    /**
     * @brief Get the Boundary Pos object
     * 
     * @param edge 
     * @return RealType coordinate (for a left/right edge) or ordinate (for a top/bottom edge) of the edge
     */
    RealType     getBoundaryPos(BoundaryEdge edge) const override;
  private:
    std::string filenameBathymetry_;
    std::string filenameDisplacement_;
    double simulationEndTime_;
    int nxBathymetry_;
    int nyBathymetry_;
    int nxDisplacement_;
    int nyDisplacement_;
    Tools::Float2D<RealType> b_;
    Tools::Float2D<RealType> d_; //displacement
    RealType boundaries_[4];
    RealType boundariesDisplacement_[4];
    RealType dxBathymetry_;
    RealType dyBathymetry_;
    RealType dxDisplacement_;
    RealType dyDisplacement_;
    BoundaryType boundaryTypeLeft_;
    BoundaryType boundaryTypeTop_;
    BoundaryType boundaryTypeRight_;
    BoundaryType boundaryTypeBottom_;

    /**
     * Reads the content of both the bathymetry and displacement file and stores the values in b_
     * and d_ respectively
     */
    void initializeValuesFromFile();
  };

} // namespace Scenarios