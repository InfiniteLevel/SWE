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
    
    /**
     * @brief Get the water height
     * 
     * @param x x-Coordinate 
     * @param y y-Coordinate
     * @return RealType water height
     */
    RealType getWaterHeight(RealType x, RealType y) const override;

    /**
     * @brief Get the bathymetry
     * 
     * @param x x-Coordinate
     * @param y y-Coordinate
     * @return RealType bathymetry
     */
    RealType getBathymetry(RealType x, RealType y) const override;

    /**
     * @brief Get the momentum in x-direction
     * 
     * @param x x-Coordinate
     * @param y y-Coordinate
     * @return RealType momentum
     */
    RealType getHu(RealType x, RealType y) const;

    /**
     * @brief Get the momentum in y-direction
     * 
     * @param x x-Coordinate
     * @param y y-Coordinate
     * @return RealType momentum
     */
    RealType getHv(RealType x, RealType y) const;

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

    /**
     * @brief Get the total number of checkpoints for this scenario
     * 
     * @return int total number of checkpoints
     */
    int getTotalCheckpoints() const;

    /**
     * @brief Get the current simulation time for this scenario
     * 
     * @return double current simulation time
     */
    double getCurrentTime() const;

    /**
     * @brief Get the current timestep
     * 
     * @return int number of timesteps that are already calculated and contained in the checkpoint file
     */
    int getCurrentTimestep() const;

    /**
     * @brief Get the cell size in x direction
     * 
     * @return RealType cell size in x direction
     */
    RealType getCellSizeX() const;

    /**
     * @brief Get the cell size in y direction
     * 
     * @return RealType cell size in y direction
     */
    RealType getCellSizeY() const;

    /**
     * @brief Get the number of cells in x direction
     * 
     * @return RealType number of cells in x direction
     */
    int getNumberOfCellsX() const;

    /**
     * @brief Get the number of cells in y direction
     * 
     * @return RealType number of cells in y direction
     */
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
     * @brief Gets the lower bound of an attribute. The first value is not considered to be the lower bound; it is rather assumed
     * the first value is equal to lower bound - 0.5 delta, since that's how instances of Block classes calculate them.
     */
    static RealType getLowerBound(const std::string& filename, const std::string& attribute);
    /**
     * @brief Gets the upper bound of an attribute. The last value is not considered to be the upper bound; it is rather assumed
     * the last value is equal to upper bound - 0.5 delta, since that's how instances of Block classes calculate them.
     */
    RealType        getUpperBound(const std::string& filename, const std::string& attribute);

    /**
     * @brief Reads the content of the checkpoint file and stores the values in the according places
     */
    void initializeValuesFromFile();

    /**
    * @brief read global attribute simulation-endtime from filepath and return its value as double
    * 
    * @return double simulationEndTime
    */
    double fetchSimulationEndTime();

    /**
    * @brief read global attribute total-checkpoints from filepath and return its value as double
    *
    * @return double simulationEndTime
     */
    int fetchTotalCheckpoints();

    //int calculateCurrentCheckpoints();


    static RealType calculateDelta(std::string filename, std::string attributeName);
  };

} // namespace Scenarios