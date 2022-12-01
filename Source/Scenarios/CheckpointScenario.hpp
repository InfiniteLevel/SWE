#pragma once

#include "Scenario.hpp"
#include <string>
#include <Tools/Float2D.hpp>
#include <netcdf>
#include <iostream>
#include "BoundaryType.hpp"
#include <Tools/netCDFIO.hpp>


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


    double getEndSimulationTime() const override;

    BoundaryType getBoundaryType(BoundaryEdge edge) const override;
    RealType     getBoundaryPos(BoundaryEdge edge) const override;


    int getTotalCheckpoints() const;

    double getCurrentTime() const;

    int getCurrentTimestep() const;

    RealType getCellSizeX() const;

    RealType getCellSizeY() const;

    int getNumberOfCellsX() const;

    int getNumberOfCellsY() const;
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

    /**
     * Gets the lower bound of an attribute. The first value is not considered to be the lower bound; it is rather assumed
     * the first value is equal to lower bound - 0.5 delta, since that's how instances of Block classes calculate them.
     */
    static RealType getLowerBound(const std::string& filename, const std::string& attribute);
    /**
     * Gets the upper bound of an attribute. The last value is not considered to be the upper bound; it is rather assumed
     * the last value is equal to upper bound - 0.5 delta, since that's how instances of Block classes calculate them.
     */
    RealType        getUpperBound(const std::string& filename, const std::string& attribute);

    /**
     * Reads the content of the checkpoint file and stores the values in the according places
     */
    void initializeValuesFromFile();

    /**
    * @brief @brief read global attribute simulation-endtime from filepath and return its value as double
    * 
    * @return double simulationEndTime
    */
    double fetchSimulationEndTime();

    /**
    * @brief @brief read global attribute total-checkpoints from filepath and return its value as double
    *
    * @return double simulationEndTime
     */
    int fetchTotalCheckpoints();

    //int calculateCurrentCheckpoints();


    static RealType calculateDelta(std::string filename, std::string attributeName);
  };

} // namespace Scenarios