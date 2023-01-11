#pragma once

#include "Block.hpp"

#include "Solvers/FWaveSolver1D.hpp"
#include "Tools/Float2D.hpp"
#include "Scenarios/CheckpointScenario.hpp"
#include "Scenarios/Scenario.hpp"
#include "Solvers/Vec3.hpp"

namespace Blocks {
    class SurfaceGradientBlock: public Block{
        private:
            Solvers::FWaveSolver1D<RealType> solver_;

    //! net-updates for the heights of the cells on the left sides of the vertical edges.
    Tools::Float2D<RealType> hNetUpdatesLeft_;
    //! net-updates for the heights of the cells on the right sides of the vertical edges.
    Tools::Float2D<RealType> hNetUpdatesRight_;

    //! net-updates for the x-momentums of the cells on the left sides of the vertical edges.
    Tools::Float2D<RealType> huNetUpdatesLeft_;
    //! net-updates for the x-momentums of the cells on the right sides of the vertical edges.
    Tools::Float2D<RealType> huNetUpdatesRight_;

    //! net-updates for the heights of the cells below the horizontal edges.
    Tools::Float2D<RealType> hNetUpdatesBelow_;
    //! net-updates for the heights of the cells above the horizontal edges.
    Tools::Float2D<RealType> hNetUpdatesAbove_;

    //! net-updates for the :computeNumericalFly-momentums of the cells below the horizontal edges.
    Tools::Float2D<RealType> hvNetUpdatesBelow_;
    //! net-updates for the y-momentums of the cells above the horizontal edges.
    Tools::Float2D<RealType> hvNetUpdatesAbove_;
    //! bathymetry of the cell, measured from below
    Tools::Float2D<RealType> zB_;
    //! predictor step geopotential
    Tools::Float2D<RealType> gh_;
    //! predictor step x-velocity*geopotential
    Tools::Float2D<RealType> ghu_;
    //! predictor step y-velocity*geopotential
    Tools::Float2D<RealType> ghv_;

    /**
     * @brief Computes gradient of a cell.
     * 
     * @param v_i The value of the cell with index i
     * @param v_ip1 The value of the cell with index i+1 (right/above neighbor)
     * @param v_im1 The value of the cell with index i-1 (left/below neighbor)
     * @param distance The distance between two cell centers (dx_ or dy_)
     * @return RealType 
     */
    RealType computeGradient(RealType v_i, RealType v_ip1, RealType v_im1, RealType distance);

    void computePredictorStep(RealType dt);

    RealType minmodLimiter(RealType a, RealType b);
    


  public:
    /**
     * @brief Construct a new Blocks::DimensionalSplitting::DimensionalSplitting - Block
     *
     * @param nx number of cells in x-direction of the computational domain
     * @param ny number of cells in y-direction of the computational domain
     * @param dx Mesh-size of the cartesian grid in x-direction
     * @param dy Mesh-size of the cartesian grid in y-direction
     */ 
    SurfaceGradientBlock(int nx, int ny, RealType dx, RealType dy);


    /**
     * @brief Check if this function is actually being called (overriding)
     * 
     * @param offsetX 
     * @param offsetY 
     * @param scenario 
     * @param useMultipleBlocks
     *
     */
    void initialiseScenario(RealType offsetX, RealType offsetY, Scenarios::Scenario& scenario, const bool useMultipleBlocks = false);

    /**
     * @brief Computes new numerical fluxes in x-direction
     *
     */
    void computeNumericalFluxes();

    /**
     * @brief Computes new numerical fluxes in y-direction
     *
     */
    void computeNumericalFluxesY();

    /**
     * @brief Updates all Cells: first x-Fluxes are applied, afterwards y-Fluxes are computed by 
     * computeNumericalFluxesY() and applied.
     * \note Important: Call computeNumericalFluxes() before calling this function!
     * @param dt Size of the time step
     */
    void updateUnknowns(RealType dt);

            /**
             * @brief Sets the water height in one row. Also includes the ghost cells at the borders!
             * @param h Array containing all water heights from cell 0 to n+1
             * @param row Row
             */
            void setWaterHeightRow(const RealType* h, int row);
            /**
             * @brief Sets the momentum in one row. Also includes the ghost cells at the borders!
             * @param hu Array containing all x-momentums from cell 0 to n+1
             * @param hv Array containing all y-momentums from cell 0 to n+1
             * @param row Row
             */
            void setMomentumRow(const RealType* hu, const RealType* hv, int row);
            /**
             * @brief Sets the bathymetry in one row. Also includes the ghost cells at the borders!
             * @param h Array containing all bathymetry values from cell 0 to n+1
             * @param row Row
             */
            void setBathymetryRow(const RealType* b, int row);
            /**
             * @brief Sets the water height in one column. Also includes the ghost cells at the borders!
             * @param h Array containing all water heights from cell 0 to n+1
             * @param row Row
             */
            void setWaterHeightColumn(const RealType* h, int col);
            /**
             * @brief Sets the momentum in one column. Also includes the ghost cells at the borders!
             * @param hu Array containing all x-momentums from cell 0 to n+1
             * @param hv Array containing all y-momentums from cell 0 to n+1
             * @param row Row
             */
            void setMomentumColumn(const RealType* hu, const RealType* hv, int col);
            /**
             * @brief Sets the bathymetry in one column. Also includes the ghost cells at the borders!
             * @param h Array containing all bathymetry values from cell 0 to n+1
             * @param row Row
             */
            void setBathymetryColumn(const RealType* b, int col);
            /**
             * @brief A method that initialises offsetX_, offsetY_, h_, hu_, hv_, b_ and all 4 boundarytypes from the underlying scenario
             * 
             * @param offsetX Offset in x-Direction of Block-origin
             * @param offsetY Offset in y-Direction of Block-origin
             * @param scenario Underlying scenario of blocks
             * @param useMultipleBlocks flag for multiple blocks
             */
            void initialiseScenarioFromCheckpoint(RealType offsetX, RealType offsetY, Scenarios::CheckpointScenario& scenario, const bool useMultipleBlocks);

            /**
             * @brief Checks whether location (x, y) has a deviation in water height from the sea level. If location (x, y) is
             * a dry cell, i.e. water height is not greater than 0 at that point, this function will instead look for
             * nearby wet cells. It iteratively increases the distance and looks for wet cells along the x-axis, the y-axis
             * and the diagonals, starting from the original location (x, y).
             * @param x x-coordinate of location
             * @param y y-coordinate of location
             * @param minimumWaveHeight minimum deviation in water height from the sea level in meters that will successfully be registered as a wave. Default is 1 meter
             */
            bool checkForWave(RealType x, RealType y, RealType minimumWaveHeight=1);
    };
} // namespace Blocks