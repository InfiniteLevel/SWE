#pragma once

#include "Scenario.hpp"
#include <string>
#include <Tools/Float2D.hpp>
#include <netcdf>
#include <iostream>


namespace Scenarios {

  /**
   * General Tsunami Scenario able to read bathymetry and displacement values from a .nc file
   */
  class TsunamiScenario: public Scenario {
  public:
    TsunamiScenario(std::string &filename, std::string &filenameDisplacement, double simulationEndTime, BoundaryType boundaryTypeLeft, BoundaryType boundaryTypeTop, BoundaryType boundaryTypeRight, BoundaryType boundaryTypeBottom);
    ~TsunamiScenario() override = default;
    
    RealType getWaterHeight(RealType x, RealType y) const override;
    RealType getDisplacement(RealType x, RealType y) const;
    RealType getOriginalBathymetry(RealType x, RealType y) const;
    RealType getBathymetry(RealType x, RealType y) const override;

    double getEndSimulationTime() const override;

    BoundaryType getBoundaryType(BoundaryEdge edge) const override;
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
    RealType boundaries[4];
    RealType boundariesDisplacement[4];
    RealType dxBathymetry_;
    RealType dyBathymetry_;
    RealType dxDisplacement_;
    RealType dyDisplacement_;
    BoundaryType boundaryTypeLeft_;
    BoundaryType boundaryTypeTop_;
    BoundaryType boundaryTypeRight_;
    BoundaryType boundaryTypeBottom_;

    /**
     * Opens a file and extracts the dimensions of an attribute
     */
    static int      getAttributeSize(const std::string& filename, const std::string& attribute);
    /**
     * Opens a file and fetches the value of the first element of a specified attribute
     */
    static RealType getFirstValue(const std::string& filename, const std::string& attribute);
    /**
     * Opens a file and fetches the value of the last element of a specified attribute
     */
    RealType        getLastValue(const std::string& filename, const std::string& attribute);
    /**
     * Reads the content of both the bathymetry and displacement file and stores the values in b_
     * and d_ respectively
     */
    void readFiles();
  };

} // namespace Scenarios