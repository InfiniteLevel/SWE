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
  class CheckpointScenario: public Scenario {
  public:
    CheckpointScenario(std::string &filename);
    ~CheckpointScenario() override = default;
    
    RealType getWaterHeight(RealType x, RealType y) const override;
    RealType getBathymetry(RealType x, RealType y) const override;
    RealType getHu(RealType x, RealType y) const;
    RealType getHv(RealType x, RealType y) const;

    Tools::Float2D<RealType> getWaterMomentumX() const;
    Tools::Float2D<RealType> getWaterMomentumY() const;

    double getEndSimulationTime() const override;

    BoundaryType getBoundaryType(BoundaryEdge edge) const override;
    RealType     getBoundaryPos(BoundaryEdge edge) const override;

    double getSimulationEndTime();

    int getTotalCheckpoints();

    int getCurrentCheckpoints();

    double getCurrentTime();

    int getCurrentTimestep();

    RealType getCellSizeX();

    RealType getCellSizeY();

    int getNumberOfCellsX();

    int getNumberOfCellsY();
  private:
    std::string filename_;
    double simulationEndTime_;
    int nx_;
    int ny_;
    int nTime_;
    int totalCheckpoints_;
    //int currentCheckpoints_;
    double currentTime_;
    Tools::Float2D<RealType> b_;
    Tools::Float2D<RealType> h_;
    Tools::Float2D<RealType> hu_;
    Tools::Float2D<RealType> hv_;
    RealType boundaries_[4];
    RealType dx_;
    RealType dy_;
    BoundaryType boundaryTypeLeft_;
    BoundaryType boundaryTypeTop_;
    BoundaryType boundaryTypeRight_;
    BoundaryType boundaryTypeBottom_;

    BoundaryType stringToBoundaryType(std::string& str);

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
     * Reads the content of the checkpoint file and stores the values in the according places
     */
    void readFile();

    /**
    * @brief @brief read global attribute simulationEndTime and return its value as double
    * 
    * @return double simulationEndTime
    */
    double calculateSimulationEndTime();

    int calculateTotalCheckpoints();

    //int calculateCurrentCheckpoints();

    BoundaryType getLeftBoundary();

    BoundaryType getTopBoundary();

    BoundaryType getRightBoundary();

    BoundaryType getBottomBoundary();

    int calculateNX();

    int calculateNY();
  };

} // namespace Scenarios